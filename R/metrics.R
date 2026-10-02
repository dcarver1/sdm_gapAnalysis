#' Which records feed which metric
#'
#' The one place this is stated. Counts and SRSex use every record assigned to
#' the concept that is not a duplicate or excluded name, with or without
#' coordinates. Model points and the spatial metrics use records with fate
#' `kept` that are inside the study extent (and survive thinning, for model
#' fitting only).
#'
#' @return List of record-id vectors: `counts`, `spatial`, `model`.
record_sets <- function(records) {
  not_implemented()
}

#' One concept's results as rows of the long metrics table
#'
#' Includes the gap scores and classes, model evaluation values, the method
#' used, and record counts (direct and rolled-up separately).
#' @return Data frame matching `schema_metrics`.
metrics_long <- function(run_id, concept_id, taxon, distribution, validity,
                         gap, record_counts) {
  not_implemented()
}

#' Compare two runs
#' @param a,b Metrics tables.
#' @return Joined table with difference and a class-changed flag.
compare_runs <- function(a, b) {
  not_implemented()
}
