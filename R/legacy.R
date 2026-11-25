#' Import a model-data file of the earlier workflow as an occurrence table
#'
#' The earlier workflow kept one table of records per genus (columns `taxon`,
#' `latitude`, `longitude`, `type`, `databaseSource`, `index`, ...) and chose
#' each taxon's model points inside its driver. This reads such a file and
#' writes it as an occurrence table of this repo, with the driver's point
#' rules applied as fates, so that a run can start from the same records and
#' the same model points (`occurrence.read_version` in the run config).
#'
#' Nothing here is specific to a genus: the file, the records to drop and the
#' point rules are named in the project's `legacy` section.
#'
#' ```yaml
#' legacy:
#'   model_data: <input_id>          # the model-data file
#'   drop_records:                   # removed before any count
#'     - {taxon: ..., longitude: ..., reason: ...}
#'   points:
#'     one_per_coordinate: true      # one point per coordinate pair, within G and within H
#'     longitude_below: 0            # points must lie west of this
#'     latitude_below: 70            # and south of this
#'     admin_units: <input_id>       # polygons with `name` and `adm0_a3`
#'     admin_ranges: <input_id>      # table: taxon, and the units it is accepted in
#'     admin_range_countries: [USA, MEX, CAN]   # where a listed range is enforced
#' ```
#'
#' How a record is counted follows the earlier workflow: every record of a
#' taxon counts toward its totals (and so SRSex) unless it is dropped; only
#' the points that pass the rules are model points.
#'
#' @param project Project list with a `legacy` section.
#' @param version Name of the occurrence table written.
#' @param overwrite Replace an existing table of that name.
#' @return Path of the occurrence table.
import_legacy_model_data <- function(project, version, overwrite = FALSE) {
  legacy <- project$legacy
  if (is.null(legacy$model_data)) stop("The project has no legacy$model_data.", call. = FALSE)
  raw <- as.data.frame(readr::read_csv(input_path(legacy$model_data),
                                       col_types = readr::cols(.default = "c"), na = c("", "NA")))
  needed <- c("taxon", "latitude", "longitude", "type", "databaseSource", "index")
  if (length(setdiff(needed, names(raw)))) {
    stop("Model-data file lacks: ", paste(setdiff(needed, names(raw)), collapse = ", "), call. = FALSE)
  }
  raw <- raw[!is.na(raw$taxon), ]
  if (anyDuplicated(raw$index)) stop("Model-data `index` is not unique.", call. = FALSE)

  rules <- legacy$points
  units <- if (!is.null(rules$admin_units)) read_vector(rules$admin_units)
  ranges <- if (!is.null(rules$admin_ranges)) {
    as.data.frame(readr::read_csv(input_path(rules$admin_ranges), show_col_types = FALSE))
  }
  fate <- legacy_fates(raw, legacy$drop_records, rules, units, ranges)

  column <- function(name) if (name %in% names(raw)) raw[[name]] else rep(NA_character_, nrow(raw))
  number <- function(name) suppressWarnings(as.numeric(column(name)))
  occurrence <- data.frame(
    record_id = paste0("legacy:", raw$index),
    source = raw$databaseSource,
    source_record_id = raw$index,
    input_id = legacy$model_data,
    type = raw$type,
    basis_of_record = column("sampleCategory"),
    occurrence_status = NA_character_,
    biological_status = column("biologicalStatus"),
    verbatim_name = column("originalTaxon"),
    parsed_name = raw$taxon,
    authorship = NA_character_,
    name_qualifier = NA_character_,
    source_interpreted_name = raw$taxon,
    concept_id = concept_slug(raw$taxon),
    match_type = "exact",
    match_score = 1,
    latitude = number("latitude"),
    longitude = number("longitude"),
    coord_uncertainty_m = number("coordinateUncertainty"),
    country_iso3 = column("iso3"),
    coord_country_iso3 = fate$unit_country,
    state_province = column("state"),
    county = column("county"),
    locality = column("localityInformation"),
    year = suppressWarnings(as.integer(column("yearRecorded"))),
    institute_code = column("institutionCode"),
    accession_number = column("sourceUniqueID"),
    source_issues = NA_character_,
    duplicate_group = NA_character_,
    review_status = NA_character_,
    flags = ifelse(fate$fate == "kept", NA_character_, fate$fate),
    fate = fate$fate
  )
  validate_schema(occurrence, schema_occurrence, "occurrence table")
  index <- legacy_index(unique(raw$taxon), legacy$model_data)
  counts <- as.data.frame(table(source = occurrence$source, type = occurrence$type,
                                fate = occurrence$fate), stringsAsFactors = FALSE)
  write_occurrence_table(
    occurrence,
    reports = list(taxonomy_index = index,
                   record_counts = record_counts(occurrence, index),
                   fate_summary = counts[counts$Freq > 0, ]),
    project = project, version = version,
    provenance = list(imported_by = "import_legacy_model_data", legacy = legacy,
                      input_ids = unlist(c(rules$admin_units, rules$admin_ranges))),
    overwrite = overwrite
  )
}

#' @describeIn import_legacy_model_data One fate per record, by the earlier
#'   driver's rules in its order: records to drop; missing, zero or
#'   out-of-range coordinates; one point per coordinate pair within each
#'   taxon and type (the first in file order is kept); the bounds; a known
#'   administrative unit; and, for a taxon with a listed range, a unit on its
#'   list (enforced in `admin_range_countries` only).
#' @return Data frame: `fate`, and `unit_country`, the country of the unit
#'   the coordinates fall in.
legacy_fates <- function(raw, drop_records, rules, units = NULL, ranges = NULL) {
  n <- nrow(raw)
  lat <- suppressWarnings(as.numeric(raw$latitude))
  lon <- suppressWarnings(as.numeric(raw$longitude))
  fate <- rep("kept", n)
  set <- function(condition, code) {
    fate[fate == "kept" & (condition %in% TRUE)] <<- code
  }
  for (d in drop_records) {
    set(raw$taxon == d$taxon & abs(lon - d$longitude) < 1e-9, "curator_removed")
  }
  set(is.na(lat) | is.na(lon), "no_coordinates")
  set(lat == 0 & lon == 0, "coord_zero")
  set(lat > 90 | lat < -90 | lon > 180 | lon < -180, "coord_invalid")
  if (isTRUE(rules$one_per_coordinate)) {
    open <- fate == "kept"
    key <- paste(raw$taxon, raw$type, lon, lat)
    set(open & duplicated(ifelse(open, key, seq_len(n))), "legacy_same_coordinates")
  }

  unit_country <- rep(NA_character_, n)
  unit_name <- rep(NA_character_, n)
  open <- which(fate == "kept")
  if (!is.null(units) && length(open)) {
    hit <- terra::extract(units[, c("name", "adm0_a3")],
                          terra::vect(cbind(lon[open], lat[open]), crs = "EPSG:4326"))
    hit <- hit[!duplicated(hit[[1]]), ]
    unit_name[open] <- hit$name
    unit_country[open] <- hit$adm0_a3
  }
  # the coordinates decide the country and unit; the source's own are used
  # only where the coordinates fall in no unit
  country <- ifelse(is.na(unit_country), raw$iso3, unit_country)
  unit <- ifelse(is.na(unit_name), raw$state, unit_name)
  if (!is.null(units)) set(is.na(country) | is.na(unit), "legacy_no_admin_unit")
  if (!is.null(rules$longitude_below)) set(lon >= rules$longitude_below, "legacy_outside_bounds")
  if (!is.null(rules$latitude_below)) set(lat >= rules$latitude_below, "legacy_outside_bounds")
  if (!is.null(ranges)) {
    listed <- legacy_ranges(ranges)
    in_range <- mapply(function(taxon, unit) unit %in% listed[[taxon]], raw$taxon, unit)
    set(raw$taxon %in% names(listed) & country %in% unlist(rules$admin_range_countries) & !in_range,
        "legacy_outside_listed_range")
  }
  data.frame(fate = fate, unit_country = unit_country)
}

# Listed ranges as a list: taxon -> units. The table has the taxon in its
# first column and a comma-separated list of units in its second; a taxon
# whose list is empty (three characters or fewer, as the earlier workflow
# read it) has no listed range.
legacy_ranges <- function(ranges) {
  ranges <- ranges[!is.na(ranges[[2]]) & nchar(ranges[[2]]) > 3, ]
  units <- lapply(strsplit(ranges[[2]], ", ", fixed = TRUE), function(x) gsub(",", "", x, fixed = TRUE))
  stats::setNames(units, ranges[[1]])
}

#' @describeIn import_legacy_model_data The index of a legacy table: every
#'   taxon of the file is an accepted, modelled concept; a variety or
#'   subspecies has its species as parent when the species is also a taxon.
legacy_index <- function(taxa, reference_version) {
  taxa <- sort(taxa)
  species <- sub("^(\\S+ (x )?\\S+) (var\\.|subsp\\.) .*$", "\\1", taxa)
  parent <- ifelse(species != taxa & species %in% taxa, concept_slug(species), NA_character_)
  index <- data.frame(
    name = taxa, authorship = NA_character_, concept_id = concept_slug(taxa),
    concept_name = taxa, relationship = "accepted", parent_concept_id = parent,
    rank = NA_character_, hybrid = grepl(" x ", taxa, fixed = TRUE), model = TRUE,
    origin = "file", reference_version = reference_version,
    reference_taxon_id = NA_character_, reference_status = NA_character_,
    reason = NA_character_, decider = NA_character_, decision_date = NA_character_
  )
  validate_taxonomy_index(index)
}
