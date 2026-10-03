#' Records of one concept for a run
#'
#' Default: a record counts only toward the concept it is assigned to, as in
#' `GapAnalysis` (`species == taxon`). With roll-up, records of child concepts
#' (varieties, subspecies) also count toward their parent.
#'
#' @param occurrence Occurrence table.
#' @param index Taxonomy index (for `parent_concept_id`).
#' @param concept_id Concept to collect records for.
#' @param rollup `FALSE`, `TRUE`, or a character vector of parent concept ids.
#' @return The concept's records, with `direct` (`FALSE` for rolled-up ones).
concept_records <- function(occurrence, index, concept_id, rollup = FALSE) {
  rolls <- isTRUE(rollup) || concept_id %in% unlist(rollup)
  children <- if (rolls) unique(index$concept_id[index$parent_concept_id %in% concept_id]) else character(0)
  records <- occurrence[occurrence$concept_id %in% c(concept_id, children), ]
  records$direct <- records$concept_id %in% concept_id
  records
}

#' Mark the run-level fate of a concept's records
#'
#' Adds `run_fate`: `model` for records used as model points; otherwise why
#' not (`not_spatial`: no usable coordinates; `outside_region`: outside the
#' project's region; `thinned`).
#'
#' @param records A concept's records, with `spatial` from `record_sets()`.
#' @param extent Project region (`terra` extent).
#' @param thin List with `enabled`, `distance_km`, `min_points`: reference
#'   (H) points are thinned to one per `distance_km` when the taxon has more
#'   than `min_points` of them. Germplasm points are never thinned.
run_fates <- function(records, extent, thin, seed) {
  records$run_fate <- ifelse(records$spatial, "model", "not_spatial")
  e <- as.vector(extent)
  inside <- (records$longitude >= e[1] & records$longitude <= e[2] &
    records$latitude >= e[3] & records$latitude <= e[4]) %in% TRUE
  records$run_fate[records$spatial & is.na(records$latitude + records$longitude)] <- "not_spatial"
  records$run_fate[records$run_fate == "model" & !inside] <- "outside_region"

  h <- which(records$run_fate == "model" & records$type == "H")
  if (isTRUE(thin$enabled) && length(h) > thin$min_points) {
    set.seed(seed)
    thinned <- spThin::thin(
      loc.data = data.frame(records[h, c("latitude", "longitude")], taxon = "taxon"),
      lat.col = "latitude", long.col = "longitude", spec.col = "taxon",
      thin.par = thin$distance_km, reps = 5, locs.thinned.list.return = TRUE,
      write.files = FALSE, write.log.file = FALSE, verbose = FALSE
    )
    keep <- as.integer(rownames(thinned[[which.max(vapply(thinned, nrow, integer(1)))]]))
    records$run_fate[h[-keep]] <- "thinned"
  }
  records
}
