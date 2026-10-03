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
  # SRSin is undefined when no point falls in the distribution, and
  # GapAnalysis 2.1.0 stops with an error there. The run decides: leave it out
  # (FCSin is then the mean of GRSin and ERSin) or count it as 0.
  in_distribution <- sum(terra::extract(distribution, as.matrix(occ[c("longitude", "latitude")]))[[1]] %in% 1)
  srs_in <- if (in_distribution > 0) {
    quiet(GapAnalysis::SRSin(taxon, distribution, occ, protected))
  } else {
    list(results = dplyr::tibble(
      Taxon = taxon, `Total Observations` = nrow(occ), `Total records in SDM` = 0,
      `Records in Protected areas` = 0,
      `SRS insitu` = if (identical(cfg$gap$srs_in_without_points, "zero")) 0 else NaN
    ))
  }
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

#' Layers and tables that show where the gaps are
#'
#' For maps and the report only: the scores themselves come from
#' `GapAnalysis`, and the gap ecoregions here are the ones it reports.
#'
#' Writes to `dir`:
#' - `ecoregions.gpkg`: the ecoregions the distribution occupies, with the
#'   distribution's area in each and whether each is an ex situ gap (no
#'   germplasm buffer reaches it) or an in situ gap (no protected area in it);
#' - `model_points.csv`: each model point, whether it lies in the
#'   distribution, in a protected cell, and within a germplasm buffer.
#'
#' @param gap Result of `gap_scores()`.
#' @param points Model points (data frame with coordinates).
write_gap_layers <- function(dir, gap, points, distribution, ecoregions, protected, id_column) {
  gap_ids <- function(x) if (inherits(x, "SpatVector")) x$id_column else x
  eco <- terra::crop(ecoregions, distribution)
  area <- terra::zonal(distribution * terra::cellSize(distribution, unit = "km"), eco,
                       fun = "sum", na.rm = TRUE)[[1]]
  eco <- eco[!is.na(area) & area > 0, ]
  eco$eco_id <- eco[[id_column]][[1]]
  eco$eco_name <- if ("ECO_NAME" %in% names(eco)) eco$ECO_NAME else as.character(eco$eco_id)
  eco$distribution_km2 <- area[!is.na(area) & area > 0]
  eco$ex_situ_gap <- eco$eco_id %in% gap_ids(gap$ers_ex$ecoGaps)
  eco$in_situ_gap <- eco$eco_id %in% gap_ids(gap$ers_in$missingEcos)
  terra::writeVector(eco[, c("eco_id", "eco_name", "distribution_km2", "ex_situ_gap", "in_situ_gap")],
                     file.path(dir, "ecoregions.gpkg"), overwrite = TRUE)

  xy <- as.matrix(points[c("longitude", "latitude")])
  in_buffer <- rep(FALSE, nrow(points))
  if (!is.character(gap$g_buffer$data)) {
    v <- terra::vect(xy, crs = "EPSG:4326")
    in_buffer <- terra::is.related(v, terra::aggregate(gap$g_buffer$data), "intersects")
  }
  readr::write_csv(data.frame(
    points[c("record_id", "type", "longitude", "latitude")],
    in_distribution = terra::extract(distribution, xy)[[1]] %in% 1,
    protected = terra::extract(terra::crop(protected, distribution), xy)[[1]] %in% 1,
    in_g_buffer = in_buffer
  ), file.path(dir, "model_points.csv"))
  invisible(dir)
}
