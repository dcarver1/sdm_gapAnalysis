#' Apply variety roll-up for a run
#'
#' Default off, matching `GapAnalysis`, which selects records with
#' `species == taxon` exactly. When on, records of a child concept also count
#' toward its parent. Records are not duplicated in the occurrence table; the
#' result is the record set per concept for this run, with a `direct` column.
#'
#' @param occurrence Occurrence table.
#' @param index Taxonomy index (for `parent_concept_id`).
#' @param rollup `FALSE`, `TRUE`, or a character vector of parent concept ids.
#' @return Data frame: concept_id, record_id, direct (logical).
apply_rollup <- function(occurrence, index, rollup = FALSE) {
  not_implemented()
}

#' Apply the study-extent rule to one concept's records
#'
#' A run decision, separate from coordinate QC. Matches on concept id, never
#' on name strings. Records outside get the run fate `outside_extent`.
#'
#' @param records One concept's records.
#' @param extent_table Concept id -> permitted region codes; concepts with no
#'   row are reported, not silently passed.
#' @param regions `terra` vector of the region polygons.
apply_extent <- function(records, extent_table, regions) {
  not_implemented()
}

#' Thin points for modelling
#'
#' @param distance_km,min_points From the run config. Thinned records get the
#'   run fate `thinned`.
thin_points <- function(records, distance_km, min_points) {
  not_implemented()
}
