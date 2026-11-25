# Do this repo's projection and thresholding reproduce the old run's
# distribution raster when given the old run's own fitted models?
#
#   Rscript tests/regression/published_projection.R [old_repo]
#
# Takes the fold models stored by run09162026_1k (sdm_results.RDS), projects
# them with project_sdm() over the natural area this repo derives from the
# same points, and compares the result cell by cell with the stored
# prj_threshold.tif. Separates the deterministic steps (natural area,
# projection, median, threshold) from the random ones (background, variable
# selection, folds). The old repo is read, never written.

for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
old_repo <- path.expand(if (length(args)) args[1] else "~/trueNAS/work/cwr_wildgrapes")
cfg <- read_run_config("config/published.yml")
project <- read_project(cfg$project)
occurrence_file <- occurrence_path(project, cfg$occurrence$read_version)
occurrence <- read_occurrence_table(occurrence_file)
index <- read_occurrence_index(occurrence_file)
predictors <- terra::rast(input_path(project$layers$predictors))
ecoregions <- read_vector(project$layers$ecoregions)

result <- do.call(rbind, lapply(unlist(cfg$taxonomy$only), function(concept_id) {
  taxon <- index$concept_name[match(concept_id, index$concept_id)]
  dir <- file.path(old_repo, "data", "Vitis", taxon, "run09162026_1k")
  records <- run_fates(record_sets(taxon_input(concept_id, occurrence, index)$records),
                       project_extent(project), cfg$model$thin, 1)
  points <- records[records$run_fate == "model", ]
  area <- natural_area(terra::vect(points, geom = c("longitude", "latitude"), crs = "EPSG:4326"),
                       ecoregions, cfg$gap$ecoregion_id, project_extent(project))
  old_area <- terra::vect(file.path(dir, "results", "naturalArea.gpkg"))
  stored <- suppressWarnings(readRDS(file.path(dir, "results", "sdm_results.RDS")))
  evaluation <- utils::read.csv(file.path(dir, "results", "evaluationTable.csv"))
  fit <- list(models = stored$model_train, variables = names(stored$model_train[[1]]$samplemeans),
              evaluation = data.frame(threshold = evaluation$threshold_train))
  out <- file.path(tempdir(), concept_id); dir.create(out)
  projection <- project_sdm(fit, predictors, area, out)
  new <- terra::rast(projection$files[["distribution"]])
  old <- terra::classify(terra::rast(file.path(dir, "results", "prj_threshold.tif")), cbind(0, NA))
  same_grid <- terra::compareGeom(new, old, stopOnError = FALSE)
  if (!same_grid) new <- terra::extend(terra::crop(new, old), old)
  n_old <- terra::global(old, "sum", na.rm = TRUE)[[1]]
  n_new <- terra::global(new, "sum", na.rm = TRUE)[[1]]
  both <- terra::global(old * new, "sum", na.rm = TRUE)[[1]]
  old_median <- terra::rast(file.path(dir, "results", "median.tif"))
  new_median <- terra::rast(projection$files[["median"]])
  if (!terra::compareGeom(new_median, old_median, stopOnError = FALSE)) new_median <- terra::extend(terra::crop(new_median, old_median), old_median)
  data.frame(
    taxon = taxon, natural_area_same_ecoregions = setequal(area$ECO_ID_U, old_area$ECO_ID_U),
    same_grid = same_grid, cells_published = n_old, cells_here = n_new,
    cells_only_published = n_old - both, cells_only_here = n_new - both,
    largest_median_difference = terra::global(abs(new_median - old_median), "max", na.rm = TRUE)[[1]],
    threshold = projection$threshold
  )
}))
print(result, row.names = FALSE)
