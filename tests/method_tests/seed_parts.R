# Which part of the seed moves a taxon's result? (docs/method_tests.md, finding 6)
#
#   Rscript tests/method_tests/seed_parts.R <concept_id> <out dir>
#
# One part is redrawn at a time over five seeds: the background, the VSURF
# seed, the folds, the spatial blocks; then everything but the blocks
# ("model"), and everything ("all"). Nothing is projected: area is the share
# of a fixed sample of 20,000 natural-area cells predicted present. Run on
# 2026-11-29 for six taxa of the screening set; the tables are in
# runs/vitis16_assessment/seed_parts/ of the data root.
for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
id <- args[1]; out <- args[2]
t0 <- Sys.time()
cfg <- read_run_config("config/vitis16/seed2.yml")
cfg$model$spatial_blocks$partitions <- 1   # as measured: blocks drawn once, from the seed under test
project <- read_project(cfg$project)
file <- occurrence_path(project, cfg$occurrence$read_version)
occurrence <- read_occurrence_table(file)
index <- read_occurrence_index(file)
input <- taxon_input(id, occurrence, index, cfg$taxonomy$rollup)
seeds <- vapply(c(1234, 2345, 3456, 4567, 5678), taxon_seed, integer(1), concept_id = id)

predictors <- terra::rast(input_path(project$layers$predictors))
ecoregions <- read_vector(project$layers$ecoregions)
extent <- project_extent(project)
records <- run_fates(record_sets(input$records), extent, cfg$model$thin, seeds[1])
points <- records[records$run_fate == "model", ]
pv <- terra::vect(points, geom = c("longitude", "latitude"), crs = "EPSG:4326")
area <- natural_area(pv, ecoregions, cfg$gap$ecoregion_id, extent, 1)
presences <- model_presences(points, predictors, area, cfg)
predictor_names <- names(predictors)

# as background_points(), with the cropping done once
env <- terra::mask(terra::crop(predictors, area), area)
complete <- terra::app(env, "sum")
cells <- which(!is.na(terra::values(complete)[, 1]))
area_km2 <- sum(terra::expanse(area, unit = "km"))
n <- as.integer(min(cfg$model$background_max, floor(area_km2), length(cells)))
weight <- terra::values(terra::cellSize(complete, unit = "km"))[cells, 1]
draw <- function(seed, n) {
  set.seed(seed)
  xy <- terra::xyFromCell(complete, sample(cells, n, prob = weight))
  data.frame(longitude = xy[, 1], latitude = xy[, 2])
}
data <- lapply(seeds, function(s) model_data(presences, draw(s, n), predictors))
sample_xy <- draw(99L, min(20000L, length(cells)))
sample_env <- terra::extract(predictors, as.matrix(sample_xy))
sample_env <- sample_env[stats::complete.cases(sample_env), ]
message(id, ": data ready, ", round(difftime(Sys.time(), t0, units = "secs")), " s")

selections <- list()
select <- function(b, s) {
  key <- paste(b, s)
  if (is.null(selections[[key]])) {
    selections[[key]] <<- select_variables(data[[b]], predictor_names, cfg, seeds[s])$variables
  }
  selections[[key]]
}
one <- function(part, b, s, f, k) {
  vars <- select(b, s)
  fit <- fit_sdm(data[[b]], vars, cfg, seeds[f])
  spatial <- spatial_block_auc(data[[b]], vars, cfg, seeds[k], fit$features, fit$regmult)
  p <- vapply(fit$models, function(m) as.numeric(stats::predict(m, sample_env[vars], type = "logistic")),
              numeric(nrow(sample_env)))
  threshold <- mean(fit$evaluation$threshold)
  data.frame(concept_id = id, part = part, background = b, selection = s, folds = f, blocks = k,
             presences = sum(data[[b]]$presence == 1), variables = length(vars),
             spatial_auc = mean(spatial$auc, na.rm = TRUE), random_auc = mean(fit$evaluation$auc_test),
             threshold = threshold,
             area_share = mean(apply(p, 1, stats::median) > threshold),
             variables_named = paste(vars, collapse = " "))
}
rows <- list(one("base", 1, 1, 1, 1))
for (j in 2:5) {
  rows <- c(rows, list(one("background", j, 1, 1, 1), one("selection", 1, j, 1, 1),
                       one("folds", 1, 1, j, 1), one("blocks", 1, 1, 1, j),
                       one("model", j, j, j, 1), one("all", j, j, j, j)))
  message(id, ": seed ", j, " done, ", round(difftime(Sys.time(), t0, units = "secs")), " s")
}
readr::write_csv(do.call(rbind, rows), file.path(out, paste0(id, ".csv")))
