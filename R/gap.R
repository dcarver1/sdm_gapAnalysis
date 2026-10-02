#' Conservation gap scores for one concept
#'
#' Prepares inputs and calls `GapAnalysis` (SRSex, GRSex, ERSex, FCSex, SRSin,
#' GRSin, ERSin, FCSin, FCSc_mean). No scoring logic lives in this repo;
#' corrections go upstream.
#'
#' @param taxon Concept name.
#' @param records This concept's records for the run (after roll-up).
#'   `record_sets()` defines which records feed which metric.
#' @param distribution From `choose_distribution()`.
#' @param ecoregions,protected_areas `terra` inputs.
#' @param cfg Run config; `cfg$gap` holds `g_buffer_km`, `limit_by_points`
#'   and the ecoregion id column.
#' @return List of the `GapAnalysis` result objects.
gap_scores <- function(taxon, records, distribution, ecoregions,
                       protected_areas, cfg) {
  not_implemented()
}

#' Reshape records to the columns `GapAnalysis` expects
#' (`species`, `latitude`, `longitude`, `type`)
as_gapanalysis_occurrences <- function(records, taxon) {
  not_implemented()
}
