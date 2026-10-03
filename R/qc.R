#' Flag record-level exclusions carried by the source
#'
#' Absence records, fossils, and material the source does not mark as wild.
#' What counts as wild is a project choice (`record_rules` in `project.yml`):
#' - GRIN: an improvement status not in `grin_wild_status` is `not_wild`
#'   (blank included);
#' - Genesys: a SAMPSTAT of `genesys_not_wild_from_sampstat` or above is
#'   `not_wild`, except 999 ("other"); a missing SAMPSTAT is kept.
#' GBIF states no comparable status.
#' @param rules `project$record_rules`.
#' @return `records` with `flags` extended. No row is removed.
flag_record_status <- function(records, rules = default_record_rules) {
  records <- add_flag(records, toupper(records$occurrence_status) == "ABSENT", "absent_record")
  records <- add_flag(records, records$basis_of_record == "FOSSIL_SPECIMEN", "fossil")
  sampstat <- suppressWarnings(as.numeric(records$biological_status))
  not_wild <- (records$source == "grin" &
                 !records$biological_status %in% unlist(rules$grin_wild_status)) |
    (records$source == "genesys" & !is.na(sampstat) &
       sampstat >= rules$genesys_not_wild_from_sampstat & sampstat != 999)
  add_flag(records, not_wild, "not_wild")
}

#' Record rules used when a project does not state them (the published
#' Vitis method). `read_project()` requires a project to state them all.
default_record_rules <- list(
  gbif_living_specimen_type = "G",
  grin_wild_status = "WILD",
  genesys_not_wild_from_sampstat = 300,
  duplicate_priority = c("grin", "genesys", "gbif"),
  duplicate_status_from = "primary"
)

# CoordinateCleaner test name -> its result column and our fate code.
coordinate_tests <- data.frame(
  test = c("equal", "zeros", "seas", "countries", "capitals", "centroids",
           "institutions", "gbif", "outliers"),
  column = c(".equ", ".zer", ".sea", ".con", ".cap", ".cen", ".inst", ".gbf", ".otl"),
  code = c("coord_equal", "coord_zero", "coord_in_sea", "coord_country_mismatch",
           "coord_capital", "coord_centroid", "coord_institution", "coord_gbif_hq",
           "coord_outlier")
)

#' Flag coordinate problems
#'
#' Coordinate tests are those of the `CoordinateCleaner` package, run with
#' its default settings; each failed test becomes a flag (see `fate_codes`).
#' They describe the record, independent of any study extent. Specifics:
#' - sea and country tests use the supplied country polygons as reference;
#' - the country test applies only where the source states a country;
#' - the outlier test runs within each concept, so it is skipped for records
#'   with no concept, and its result depends on the other records present. It
#'   is advisory: it flags range-edge records as readily as errors.
#'
#' Stated coordinate uncertainty is recorded as an advisory flag naming the
#' highest band exceeded; records stating none get no flag.
#'
#' @param records Records with latitude, longitude and `concept_id`.
#' @param countries `terra` vector of country polygons.
#' @param iso3_field Attribute holding the ISO3 code.
#' @param tests `CoordinateCleaner` tests to run.
#' @param uncertainty_bands_km Band limits for the uncertainty flags.
#' @return `records` with `coord_country_iso3` filled and `flags` extended.
flag_coordinates <- function(records, countries, iso3_field = "ISO_A3_EH",
                             tests = coordinate_tests$test,
                             uncertainty_bands_km = c(1, 5, 10, 25)) {
  unknown <- setdiff(tests, coordinate_tests$test)
  if (length(unknown)) stop("Unknown coordinate tests: ", paste(unknown, collapse = ", "), call. = FALSE)
  missing <- is.na(records$latitude) | is.na(records$longitude)
  records <- add_flag(records, missing, "no_coordinates")
  band <- findInterval(records$coord_uncertainty_m / 1000, uncertainty_bands_km, left.open = TRUE)
  for (i in seq_along(uncertainty_bands_km)) {
    records <- add_flag(records, !missing & band == i,
                        paste0("coord_uncertainty_over_", uncertainty_bands_km[i], "km"))
  }
  records$coord_country_iso3 <- NA_character_
  if (all(missing)) return(records)

  xy <- data.frame(
    row = which(!missing),
    longitude = records$longitude[!missing],
    latitude = records$latitude[!missing],
    species = ifelse(is.na(records$concept_id[!missing]), ".none", records$concept_id[!missing]),
    country = records$country_iso3[!missing]
  )
  valid <- CoordinateCleaner::cc_val(xy, lon = "longitude", lat = "latitude",
                                     value = "flagged", verbose = FALSE)
  records <- add_flag(records, seq_len(nrow(records)) %in% xy$row[!valid], "coord_invalid")
  xy <- xy[valid, ]
  if (!nrow(xy)) return(records)

  points <- terra::vect(xy, geom = c("longitude", "latitude"), crs = "EPSG:4326")
  hit <- terra::extract(countries[, iso3_field], points)
  records$coord_country_iso3[xy$row] <- hit[[iso3_field]][match(seq_len(nrow(xy)), hit[[1]])]

  if (length(tests)) {
    # the package builds its 0,0 reference point without a CRS; terra warns
    cc <- withCallingHandlers(
      CoordinateCleaner::clean_coordinates(
        xy, lon = "longitude", lat = "latitude", species = "species", countries = "country",
        tests = tests, seas_ref = countries, country_ref = countries,
        country_refcol = iso3_field, value = "spatialvalid", verbose = FALSE
      ),
      warning = function(w) {
        if (grepl("guessed crs", conditionMessage(w))) invokeRestart("muffleWarning")
      }
    )
    for (i in which(coordinate_tests$test %in% tests)) {
      failed <- !cc[[coordinate_tests$column[i]]]
      if (coordinate_tests$test[i] == "countries") failed <- failed & !is.na(xy$country)
      if (coordinate_tests$test[i] == "outliers") failed <- failed & xy$species != ".none"
      records <- add_flag(records, seq_len(nrow(records)) %in% xy$row[failed],
                          coordinate_tests$code[i])
    }
  }
  records
}

#' Flag genebank accessions reported by more than one source
#'
#' GRIN and Genesys both report US National Plant Germplasm System
#' accessions. A Genesys record from a US institute with the same accession
#' number as a GRIN record is the same accession. All members get a shared
#' `duplicate_group`; every member except the one that stands for the
#' accession is flagged `duplicate`. GBIF records are not compared: their
#' catalogue numbers are not reliable accession identifiers.
#'
#' Which member stands for the accession (`rules$duplicate_status_from`):
#' - `primary`: the first in `rules$duplicate_priority`, whatever its own
#'   flags; if that source says not wild, the accession counts nowhere.
#' - `any`: the first in priority order that is not excluded by its own
#'   source's statement (not wild, fossil, absent); so one source's "wild" or
#'   "unknown" outweighs another's "not wild".
#' @param rules `project$record_rules`.
flag_duplicates <- function(records, rules = default_record_rules) {
  records$duplicate_group <- NA_character_
  key <- toupper(gsub("\\s+", "", records$accession_number))
  eligible <- !is.na(key) &
    (records$source == "grin" |
       (records$source == "genesys" & startsWith(records$institute_code, "USA") %in% TRUE))
  shared <- intersect(key[eligible & records$source == "grin"],
                      key[eligible & records$source == "genesys"])
  member <- eligible & key %in% shared
  records$duplicate_group[member] <- paste0("accession:", key[member])
  rank <- match(records$source, unlist(rules$duplicate_priority))
  if (identical(rules$duplicate_status_from, "any")) {
    excluded <- grepl("not_wild|fossil|absent_record", ifelse(is.na(records$flags), "", records$flags))
    rank <- rank + 100 * excluded
  }
  best <- stats::ave(rank, records$duplicate_group, FUN = min)
  first <- !duplicated(paste(records$duplicate_group, rank))
  add_flag(records, member & !(rank == best & first), "duplicate")
}

#' The fate a set of flags implies
#'
#' `curator_removed` wins; otherwise `curator_restored` overrides every
#' excluding flag except `no_coordinates` and `coord_invalid`;
#' otherwise the first excluding flag in the precedence order of
#' `fate_codes$preprocessing`; otherwise `kept`. Advisory flags never count.
#' @param flags Character vector of ";"-separated codes.
fate_from_flags <- function(flags) {
  order <- names(fate_codes$preprocessing)
  flags <- as.character(flags)
  flags[is.na(flags)] <- ""
  split <- strsplit(flags, ";", fixed = TRUE)
  unknown <- setdiff(unlist(split), c(order, names(fate_codes$advisory)))
  if (length(unknown)) stop("Unknown fate codes: ", paste(unknown, collapse = ", "), call. = FALSE)
  vapply(split, function(f) {
    if ("curator_removed" %in% f) return("curator_removed")
    # a restore overrides judgements, not missing or impossible coordinates
    if ("curator_restored" %in% f) f <- intersect(f, c("no_coordinates", "coord_invalid"))
    f <- f[f %in% order]
    if (!length(f)) "kept" else order[min(match(f, order))]
  }, character(1))
}

#' Resolve flags to a single fate
#'
#' See `fate_from_flags()`.
#' @return The occurrence table, validated against `schema_occurrence`.
assign_fate <- function(records) {
  records$fate <- fate_from_flags(records$flags)
  occurrence <- records[names(schema_occurrence)]
  rownames(occurrence) <- NULL
  validate_schema(occurrence, schema_occurrence, "occurrence table")
  occurrence
}

#' Record counts by source, type and fate
fate_summary <- function(occurrence) {
  out <- as.data.frame(table(source = occurrence$source, type = occurrence$type,
                             fate = occurrence$fate), stringsAsFactors = FALSE)
  out <- out[out$Freq > 0, ]
  names(out)[names(out) == "Freq"] <- "n_records"
  out$fate <- factor(out$fate, levels = c("kept", names(fate_codes$preprocessing)))
  out <- out[order(out$source, out$type, out$fate), ]
  out$fate <- as.character(out$fate)
  rownames(out) <- NULL
  out
}

#' Counts of every flag, advisory included, by source and fate
#'
#' A record with several flags is counted once under each.
flag_summary <- function(occurrence) {
  flags <- strsplit(ifelse(is.na(occurrence$flags), "", occurrence$flags), ";", fixed = TRUE)
  n <- lengths(flags)
  long <- data.frame(flag = unlist(flags), source = rep(occurrence$source, n),
                     fate = rep(occurrence$fate, n))
  if (!nrow(long)) return(data.frame(flag = character(0), advisory = logical(0),
                                     source = character(0), fate = character(0),
                                     n_records = integer(0)))
  out <- as.data.frame(table(flag = long$flag, source = long$source, fate = long$fate),
                       stringsAsFactors = FALSE)
  out <- out[out$Freq > 0, ]
  names(out)[names(out) == "Freq"] <- "n_records"
  out$advisory <- out$flag %in% names(fate_codes$advisory)
  codes <- c(names(fate_codes$preprocessing), names(fate_codes$advisory))
  out <- out[order(match(out$flag, codes), out$source, out$fate),
             c("flag", "advisory", "source", "fate", "n_records")]
  rownames(out) <- NULL
  out
}

#' Write the occurrence table as a dated, versioned artefact
#'
#' Written to `occurrence/<project>/<version>/` in the data root: the table,
#' the unmatched-names and concepts-without-records reports, counts by fate,
#' the overrides applied, and a provenance file (inputs with checksums,
#' taxonomy snapshot, code commit). The folder is written whole or not at all.
#'
#' @param occurrence From `assign_fate()`.
#' @param reports Named list of data frames, each written as `<name>.csv`.
#' @param project Project list.
#' @param version Folder name; default today's date.
#' @param provenance List added to `provenance.yml`.
#' @param overwrite Replace an existing version.
#' @return Path of the occurrence table.
write_occurrence_table <- function(occurrence, reports, project,
                                   version = format(Sys.Date(), "%Y%m%d"),
                                   provenance = list(), overwrite = FALSE) {
  dir <- file.path(data_root(), "occurrence", project$name, version)
  if (dir.exists(dir) && !overwrite) {
    stop("Occurrence version exists: ", dir,
         ". Use a new version, or occurrence$overwrite.", call. = FALSE)
  }
  staging <- paste0(dir, ".writing")
  unlink(staging, recursive = TRUE)
  dir.create(staging, recursive = TRUE)
  readr::write_csv(occurrence, file.path(staging, "occurrence.csv"), na = "")
  for (name in names(reports)) {
    readr::write_csv(reports[[name]], file.path(staging, paste0(name, ".csv")), na = "")
  }
  manifest <- read_manifest()
  inputs <- manifest[manifest$input_id %in% c(unique(occurrence$input_id),
                                              unlist(provenance$input_ids)), ]
  provenance$input_ids <- NULL
  yaml::write_yaml(c(
    list(
      project = project$name, version = version,
      created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
      code = code_state(),
      packages = package_versions(),
      n_records = nrow(occurrence),
      inputs = lapply(seq_len(nrow(inputs)), function(i) {
        row <- as.list(inputs[i, c("input_id", "sha256", "version", "doi")])
        row[!is.na(row)]
      })
    ),
    provenance
  ), file.path(staging, "provenance.yml"))
  unlink(dir, recursive = TRUE)
  file.rename(staging, dir)
  file.path(dir, "occurrence.csv")
}

#' Path of an occurrence table already written for a project
occurrence_path <- function(project, version) {
  file <- file.path(data_root(), "occurrence", project$name, version, "occurrence.csv")
  if (!file.exists(file)) stop("No occurrence table ", version, " for project ", project$name, call. = FALSE)
  file
}

#' Read an occurrence table written by `write_occurrence_table()`
read_occurrence_table <- function(file) {
  types <- vapply(schema_occurrence, function(t) switch(t, character = "c", numeric = "d",
                                                        integer = "i", logical = "l"), character(1))
  occurrence <- as.data.frame(readr::read_csv(file, col_types = do.call(readr::cols, as.list(types)),
                                              na = ""))
  validate_schema(occurrence, schema_occurrence, "occurrence table")
}

#' Read the taxonomy index written beside an occurrence table
read_occurrence_index <- function(file) {
  index <- utils::read.csv(file.path(dirname(file), "taxonomy_index.csv"), colClasses = "character",
                           na.strings = "", encoding = "UTF-8")
  index$hybrid <- as.logical(index$hybrid)
  index$model <- as.logical(index$model)
  validate_taxonomy_index(index)
}

#' Checksum of a file, or "absent": lets the pipeline track a file that may
#' not exist yet
file_state <- function(file) {
  if (file.exists(file)) unname(tools::md5sum(file)) else "absent"
}
