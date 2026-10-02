# Fates that take a record out of every count: it is not a wild record of
# the concept at all. A record with missing or doubtful coordinates is still
# a record of the taxon, so it is counted.
uncounted_fates <- c("curator_removed", "unresolved_name", "excluded_name", "hybrid",
                     "uncertain_identification",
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

#' Compare two runs
#'
#' @param a,b Metrics tables (`metrics.csv` of two runs).
#' @return One row per taxon and metric: both values, the difference, and
#'   whether the class changed.
compare_runs <- function(a, b) {
  keys <- c("concept_id", "taxon", "metric")
  out <- merge(a[c(keys, "method", "value", "class")], b[c(keys, "method", "value", "class")],
               by = keys, all = TRUE, suffixes = c("_a", "_b"))
  out$difference <- out$value_b - out$value_a
  out$class_changed <- !is.na(out$class_a) & !is.na(out$class_b) & out$class_a != out$class_b
  out[order(out$concept_id, out$metric), ]
}
