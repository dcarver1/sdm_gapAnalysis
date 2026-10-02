#' Source adapters
#'
#' Each adapter reads one manifested file and returns the source columns of
#' `schema_occurrence` (everything a source can state about a record).
#' Adapters do not filter rows, match names or judge coordinates: they only
#' rename, parse and type. Adding a source means adding one adapter.
#'
#' Record type: G is material currently conserved ex situ; H is everything
#' else, including accessions a genebank no longer holds.
#'
#' @param input_id Manifest id of the source file.
#' @return Data frame of source columns.
#' @name ingest
NULL

source_columns <- c(
  "source", "source_record_id", "input_id", "type", "basis_of_record",
  "occurrence_status", "biological_status", "verbatim_name",
  "source_interpreted_name", "latitude", "longitude", "coord_uncertainty_m",
  "country_iso3", "state_province", "county", "locality", "year",
  "institute_code", "accession_number", "source_issues"
)

blank_to_na <- function(x) {
  x <- trimws(as.character(x))
  x[!nzchar(x)] <- NA_character_
  x
}

#' @describeIn ingest GBIF Darwin Core Archive. `verbatim_name` is
#'   `verbatimScientificName` (the backbone's `scientificName` only where the
#'   publisher gave none); the backbone's interpretation goes to
#'   `source_interpreted_name`. Absence and fossil records are kept and
#'   flagged later.
#' @param living_specimen_type Type given to `LIVING_SPECIMEN` records.
ingest_gbif <- function(input_id, living_specimen_type = "G") {
  zip <- input_path(input_id)
  d <- data.table::fread(
    cmd = paste("unzip -p", shQuote(zip), "occurrence.txt"),
    sep = "\t", quote = "", colClasses = "character", na.strings = "",
    encoding = "UTF-8", data.table = FALSE
  )
  iso3 <- countrycode::countrycode(d$countryCode, "iso2c", "iso3c", warn = FALSE)
  data.frame(
    source = "gbif",
    source_record_id = d$gbifID,
    input_id = input_id,
    type = ifelse(d$basisOfRecord %in% "LIVING_SPECIMEN", living_specimen_type, "H"),
    basis_of_record = d$basisOfRecord,
    occurrence_status = d$occurrenceStatus,
    biological_status = d$establishmentMeans,
    verbatim_name = ifelse(is.na(d$verbatimScientificName), d$scientificName,
                           d$verbatimScientificName),
    source_interpreted_name = d$scientificName,
    latitude = suppressWarnings(as.numeric(d$decimalLatitude)),
    longitude = suppressWarnings(as.numeric(d$decimalLongitude)),
    coord_uncertainty_m = suppressWarnings(as.numeric(d$coordinateUncertaintyInMeters)),
    country_iso3 = iso3,
    state_province = d$stateProvince,
    county = d$county,
    locality = d$locality,
    year = suppressWarnings(as.integer(d$year)),
    institute_code = d$institutionCode,
    accession_number = d$catalogNumber,
    source_issues = d$issue
  )
}

#' @describeIn ingest Genesys passport data (MCPD fields). Type G unless the
#'   accession is marked historic. `biological_status` is the MCPD SAMPSTAT
#'   code.
ingest_genesys <- function(input_id) {
  d <- utils::read.csv(input_path(input_id), colClasses = "character",
                       na.strings = "", encoding = "UTF-8")
  name <- trimws(gsub("\\s+", " ", paste(
    d$GENUS, ifelse(is.na(d$SPECIES), "", d$SPECIES),
    ifelse(is.na(d$SPAUTHOR), "", d$SPAUTHOR),
    ifelse(is.na(d$SUBTAXA), "", d$SUBTAXA),
    ifelse(is.na(d$SUBTAUTHOR), "", d$SUBTAUTHOR)
  )))
  data.frame(
    source = "genesys",
    source_record_id = d$UUID,
    input_id = input_id,
    type = ifelse(tolower(d$HISTORIC) %in% "true", "H", "G"),
    basis_of_record = "GENEBANK_ACCESSION",
    occurrence_status = NA_character_,
    biological_status = d$SAMPSTAT,
    verbatim_name = name,
    source_interpreted_name = d$GRIN_NAME,
    latitude = suppressWarnings(as.numeric(d$DECLATITUDE)),
    longitude = suppressWarnings(as.numeric(d$DECLONGITUDE)),
    coord_uncertainty_m = suppressWarnings(as.numeric(d$COORDUNCERT)),
    country_iso3 = d$ORIGCTY,
    state_province = NA_character_,
    county = NA_character_,
    locality = d$COLLSITE,
    year = suppressWarnings(as.integer(substr(d$COLLDATE, 1, 4))),
    institute_code = d$INSTCODE,
    accession_number = d$ACCENUMB,
    source_issues = NA_character_
  )
}

#' @describeIn ingest GRIN passport export supplied by the user, with the
#'   columns of the GRIN-Global query (accession_number, status_code,
#'   improvement_status_code, taxon, site_short_name, latitude, longitude,
#'   collector_verbatim_locality). Type G unless the accession is inactive.
ingest_grin <- function(input_id) {
  d <- utils::read.csv(input_path(input_id), colClasses = "character",
                       na.strings = "", encoding = "UTF-8")
  data.frame(
    source = "grin",
    source_record_id = d$accession_number,
    input_id = input_id,
    type = ifelse(d$status_code %in% "INACTIVE", "H", "G"),
    basis_of_record = "GENEBANK_ACCESSION",
    occurrence_status = NA_character_,
    biological_status = d$improvement_status_code,
    verbatim_name = d$taxon,
    source_interpreted_name = d$taxon,
    latitude = suppressWarnings(as.numeric(d$latitude)),
    longitude = suppressWarnings(as.numeric(d$longitude)),
    coord_uncertainty_m = NA_real_,
    country_iso3 = NA_character_,
    state_province = NA_character_,
    county = NA_character_,
    locality = ifelse(is.na(d$collector_verbatim_locality), d$formatted_locality,
                      d$collector_verbatim_locality),
    year = NA_integer_,
    institute_code = d$site_short_name,
    accession_number = d$accession_number,
    source_issues = NA_character_
  )
}

#' Combine adapters' output, assign record ids and parse names
#'
#' @param ... Data frames from the `ingest_*` adapters.
#' @return One data frame with `record_id` (`<source>:<source_record_id>`),
#'   `parsed_name`, `authorship` and `name_qualifier` added.
combine_sources <- function(...) {
  records <- do.call(rbind, lapply(list(...), function(d) d[source_columns]))
  for (col in names(records)[vapply(records, is.character, logical(1))]) {
    records[[col]] <- blank_to_na(records[[col]])
  }
  records$record_id <- paste(records$source, records$source_record_id, sep = ":")
  if (anyDuplicated(records$record_id)) {
    dup <- unique(records$record_id[duplicated(records$record_id)])
    stop(length(dup), " record ids are not unique, e.g. ", dup[1], call. = FALSE)
  }
  parsed <- parse_name(records$verbatim_name)
  records$parsed_name <- parsed$parsed_name
  records$authorship <- parsed$authorship
  records$name_qualifier <- parsed$name_qualifier
  records$flags <- NA_character_
  records$review_status <- "unreviewed"
  records
}

# Append a fate code to the flags of the rows where `condition` holds.
add_flag <- function(records, condition, code) {
  condition <- condition %in% TRUE
  records$flags[condition] <- ifelse(
    is.na(records$flags[condition]), code,
    paste(records$flags[condition], code, sep = ";")
  )
  records
}
