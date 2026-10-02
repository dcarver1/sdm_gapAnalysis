#' Reshape records to the columns `GapAnalysis` expects
#' (`species`, `latitude`, `longitude`, `type`)
as_gapanalysis_occurrences <- function(records, taxon) {
  data.frame(species = rep(taxon, nrow(records)), latitude = records$latitude,
             longitude = records$longitude, type = records$type)
}

#' Conservation gap scores for one concept
#'
#' Prepares inputs and calls `GapAnalysis` (SRSex, GRSex, ERSex, FCSex, SRSin,
#' GRSin, ERSin, FCSin, FCSc_mean). No scoring logic lives in this repo;
#' corrections go upstream.
#'
#' Which records feed which score:
#' - SRSex: every counted record of the taxon, with or without coordinates.
#' - all other scores: the model points (usable coordinates, in the region).
#'
#' @param taxon Concept name.
#' @param counted Counted records of the concept (see `record_sets()`).
#' @param points Model points of the concept.
#' @param distribution 1 / NA raster.
#' @param ecoregions `terra` polygons.
#' @param protected 1 / NA raster on the distribution's grid.
#' @param cfg Run config; `cfg$gap` holds `g_buffer_km`, `limit_by_points`
#'   and `ecoregion_id`.
#' @return List of the `GapAnalysis` result objects.
gap_scores <- function(taxon, counted, points, distribution, ecoregions, protected, cfg) {
  quiet <- function(expr) suppressWarnings(suppressMessages(expr))
  occ_all <- as_gapanalysis_occurrences(counted, taxon)
  occ <- as_gapanalysis_occurrences(points, taxon)
  id <- cfg$gap$ecoregion_id
  limit <- isTRUE(cfg$gap$limit_by_points)
  protected <- terra::crop(protected, distribution)
  ecoregions <- terra::crop(ecoregions, distribution)

  g_buffer <- quiet(GapAnalysis::generateGBuffers(taxon, occ, cfg$gap$g_buffer_km * 1000))
  srs_ex <- quiet(GapAnalysis::SRSex(taxon, occ_all))
  grs_ex <- quiet(GapAnalysis::GRSex(taxon, distribution, g_buffer))
  ers_ex <- quiet(GapAnalysis::ERSex(taxon, distribution, occ, g_buffer, ecoregions, id, limit))
  fcs_ex <- GapAnalysis::FCSex(taxon, srs_ex, grs_ex, ers_ex)
  srs_in <- quiet(GapAnalysis::SRSin(taxon, distribution, occ, protected))
  grs_in <- quiet(GapAnalysis::GRSin(taxon, distribution, protected))
  ers_in <- quiet(GapAnalysis::ERSin(taxon, distribution, occ, protected, ecoregions, id, limit))
  fcs_in <- GapAnalysis::FCSin(taxon, srs_in, grs_in, ers_in)
  list(
    g_buffer = g_buffer, srs_ex = srs_ex, grs_ex = grs_ex, ers_ex = ers_ex, fcs_ex = fcs_ex,
    srs_in = srs_in, grs_in = grs_in, ers_in = ers_in, fcs_in = fcs_in,
    fcs_combined = GapAnalysis::FCSc_mean(taxon, fcs_in, fcs_ex)
  )
}

#' The gap scores as rows of the long metrics table
gap_metrics <- function(gap) {
  row <- function(metric, value, class = NA_character_) {
    data.frame(metric = metric, value = as.numeric(value), class = as.character(class))
  }
  ex <- gap$fcs_ex
  ins <- gap$fcs_in
  both <- gap$fcs_combined
  rbind(
    row("SRSex", ex$`SRS exsitu`), row("GRSex", ex$`GRS exsitu`), row("ERSex", ex$`ERS exsitu`),
    row("FCSex", ex$`FCS exsitu`, ex$`FCS exsitu score`),
    row("SRSin", ins$`SRS insitu`), row("GRSin", ins$`GRS insitu`), row("ERSin", ins$`ERS insitu`),
    row("FCSin", ins$`FCS insitu`, ins$`FCS insitu score`),
    row("FCSc_min", both$FCSc_min, both$FCSc_min_class),
    row("FCSc_max", both$FCSc_max, both$FCSc_max_class),
    row("FCSc_mean", both$FCSc_mean, both$FCSc_mean_class),
    row("distribution_area_km2", gap$grs_ex$results$`Area of model km2`),
    row("g_buffer_area_km2", gap$grs_ex$results$`G buffer areas in model km2`),
    row("protected_area_km2", gap$grs_in$results$`Area in protected areas km2`),
    row("ecoregions_in_distribution", gap$ers_in$results$`Ecoregions within model`),
    row("ecoregions_in_g_buffer", gap$ers_ex$results$`Ecoregions within G buffer`),
    row("ecoregions_protected", gap$ers_in$results$`Ecoregions with protected areas`),
    row("points_in_distribution", gap$srs_in$results$`Total records in SDM`),
    row("points_protected", gap$srs_in$results$`Records in Protected areas`)
  )
}
