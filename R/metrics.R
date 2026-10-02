# Fates that take a record out of every count: it is not a wild record of
# the concept at all. A record with missing or doubtful coordinates is still
# a record of the taxon, so it is counted.
uncounted_fates <- c("curator_removed", "unresolved_name", "excluded_name", "hybrid",
                     "absent_record", "fossil", "not_wild", "duplicate")

#' Which records feed which metric
#'
#' The one place this is stated.
#' - `counted`: every record of the concept except those in `uncounted_fates`.
#'   Records without coordinates, and records whose coordinates failed a
#'   test, are included. These totals feed SRSex.
#' - `spatial`: counted records with fate `kept`: usable coordinates. These
#'   feed the model and the geographic and ecological metrics, after the
#'   run's own study-extent and thinning steps.
#'
#' @param occurrence Occurrence table.
#' @return `occurrence` with logical columns `counted` and `spatial`.
record_sets <- function(occurrence) {
  occurrence$counted <- !is.na(occurrence$concept_id) & !occurrence$fate %in% uncounted_fates
  occurrence$spatial <- occurrence$counted & occurrence$fate == "kept"
  occurrence
}

#' Record counts per modelled concept
#'
#' The totals `GapAnalysis` reports: all records, G and H, and how many of
#' each have usable coordinates.
record_counts <- function(occurrence, index) {
  concepts <- unique(index[index$model & index$relationship == "accepted",
                           c("concept_id", "concept_name")])
  sets <- record_sets(occurrence)
  n <- function(id, condition) sum(sets$concept_id %in% id & condition)
  rows <- lapply(concepts$concept_id, function(id) {
    data.frame(
      total_records = n(id, sets$counted),
      total_G = n(id, sets$counted & sets$type == "G"),
      total_H = n(id, sets$counted & sets$type == "H"),
      G_with_coordinates = n(id, sets$spatial & sets$type == "G"),
      H_with_coordinates = n(id, sets$spatial & sets$type == "H"),
      not_counted = n(id, !sets$counted)
    )
  })
  out <- cbind(concepts, do.call(rbind, rows))
  rownames(out) <- NULL
  out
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
