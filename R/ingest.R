#' Source adapters
#'
#' Each adapter reads one manifested file and returns the source columns of
#' `schema_occurrence` (everything up to `accession_number`). Adapters do not
#' filter rows, match names or judge coordinates: they only rename, parse and
#' type. Adding a source means adding one adapter.
#'
#' @param input_id Manifest id of the source file.
#' @return Data frame with the source columns of `schema_occurrence`.
#' @name ingest
NULL

#' @describeIn ingest GBIF Darwin Core Archive. `verbatim_name` comes from
#'   `verbatimScientificName`; the backbone's `scientificName`/`species` go to
#'   `source_interpreted_name`. `type` from `basisOfRecord` (the
#'   LIVING_SPECIMEN rule is an open decision). Absence and fossil records are
#'   kept and flagged later.
ingest_gbif <- function(input_id) {
  not_implemented()
}

#' @describeIn ingest Genesys passport data (MCPD fields). All records type G.
ingest_genesys <- function(input_id) {
  not_implemented()
}

#' @describeIn ingest GRIN passport export supplied by the user. All records
#'   type G. Expected columns are those of the old repo's GRIN-Global query
#'   (accession number, taxon, site, coordinates, locality).
ingest_grin <- function(input_id) {
  not_implemented()
}

#' Combine adapters' output and assign stable record ids
#'
#' @param ... Data frames from the `ingest_*` adapters.
#' @return One data frame with `record_id` added.
combine_sources <- function(...) {
  not_implemented()
}

#' Split an authored name into canonical name, authorship and hybrid marker
#'
#' Generic replacement for the old repo's `parseVitisName()`.
#' @param x Character vector of verbatim names.
#' @return Data frame: parsed_name, authorship, hybrid.
parse_name <- function(x) {
  not_implemented()
}
