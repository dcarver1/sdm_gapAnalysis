#' Flag coordinate problems
#'
#' Adds flags only; no row is removed. Checks are properties of the record,
#' independent of any study extent: missing, out of range or zero, in the sea,
#' outside the stated country.
#'
#' @param records Matched records.
#' @param land,countries `terra` vectors from manifested inputs.
#' @return `records` with `flags` extended.
flag_coordinates <- function(records, land, countries) {
  not_implemented()
}

#' Flag record-level exclusions carried by the source
#'
#' Absence records and fossils.
flag_record_status <- function(records) {
  not_implemented()
}

#' Flag duplicates across sources
#'
#' Germplasm: same institute code and accession number in GRIN and Genesys.
#' Sets `duplicate_group` on all members and flags all but the primary.
#'
#' @param priority Source order deciding the primary record.
flag_duplicates <- function(records, priority = c("grin", "genesys", "gbif")) {
  not_implemented()
}

#' Resolve flags to a single fate
#'
#' `fate` is the first applicable code in `fate_codes$preprocessing`, or
#' `kept`.
#' @return The occurrence table, validated against `schema_occurrence`.
assign_fate <- function(records) {
  not_implemented()
}

#' Write the occurrence table as a dated, versioned artefact
#'
#' Written to `occurrence/<project>/<version>/` in the data root with the
#' unmatched-names and concepts-without-records reports, a fate-by-source
#' count, and the manifest ids and taxonomy snapshot that produced it.
#' @return Path of the version folder.
write_occurrence_table <- function(occurrence, reports, project, version) {
  not_implemented()
}
