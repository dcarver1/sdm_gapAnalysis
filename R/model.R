#' Per-taxon modelling steps
#'
#' All spatial work uses `terra`. Every function takes its inputs as
#' arguments and its settings from the run config list `cfg`; none reads
#' globals. Randomness comes from a seed derived from `cfg$seed` and the
#' concept id, so a taxon's result does not depend on which other taxa ran.
#' @name model
NULL

#' @describeIn model Ecoregions containing at least one model point,
#'   dissolved to one feature per ecoregion id.
natural_area <- function(points, ecoregions, id_column) {
  not_implemented()
}

#' @describeIn model Background points within the natural area.
background_points <- function(natural_area, template, cfg, seed) {
  not_implemented()
}

#' @describeIn model Predictor values at presence and background points.
model_data <- function(points, background, predictors) {
  not_implemented()
}

#' @describeIn model VSURF selection then correlation pruning.
#'   `cfg$model$corr_pruning$full` controls whether every selected predictor
#'   is tested or only the top five (published behaviour).
select_variables <- function(model_data, cfg, seed) {
  not_implemented()
}

#' @describeIn model k-fold maxnet. Returns fold models, evaluation table and
#'   the seed and fold assignment actually used. Projection is a separate
#'   step so fold rasters are written to the run's temp folder, not the system
#'   temp dir.
fit_sdm <- function(model_data, variables, cfg, seed) {
  not_implemented()
}

#' @describeIn model Project folds with `terra::predict`, summarise to median
#'   and standard deviation, threshold to a binary map.
project_sdm <- function(fit, predictors, natural_area, cfg, tmp_dir) {
  not_implemented()
}

#' @describeIn model Validity rule (mean test AUC, SD of AUC, ASD15) from
#'   `cfg$model$validity`. Returns pass/fail and the reason.
assess_validity <- function(fit, projection, cfg) {
  not_implemented()
}

#' @describeIn model Buffer distribution, used below `cfg$model$min_points`
#'   and, when `cfg$model$validity$on_fail` is `buffer`, for invalid models.
buffer_distribution <- function(points, natural_area, template, cfg) {
  not_implemented()
}

#' @describeIn model Choose the distribution used for scoring and record why.
#' @return List: raster, method (`sdm` | `buffer` | `none`), reason.
choose_distribution <- function(n_points, validity, projection, buffer, cfg) {
  not_implemented()
}
