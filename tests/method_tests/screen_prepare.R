# Model data of one taxon for the screening (screen.R), read from the
# rasters once and kept.
#
#   Rscript tests/method_tests/screen_prepare.R <concept_id>
#
# Writes runs/vitis16_screen/data/<concept_id>.rds in the data root: the
# model data of every run seed and replicate (the background draws the
# pipeline would make, cell for cell), and the predictor values of a fixed
# sample of natural-area cells on which area is measured.

for (f in list.files("R", full.names = TRUE)) source(f)
source("tests/method_tests/screen_common.R")
id <- commandArgs(trailingOnly = TRUE)[1]
file <- file.path(screen_root(), "data", paste0(id, ".rds"))
if (file.exists(file)) quit(save = "no")
started <- Sys.time()
cfg <- screen_cfg()
project <- read_project(cfg$project)
occurrence_file <- occurrence_path(project, cfg$occurrence$read_version)
input <- taxon_input(id, read_occurrence_table(occurrence_file), read_occurrence_index(occurrence_file),
                     cfg$taxonomy$rollup)
predictors <- terra::rast(input_path(project$layers$predictors))
extent <- project_extent(project)
first_seed <- taxon_seed(run_seeds[1], id)
records <- run_fates(record_sets(input$records), extent, cfg$model$thin, first_seed)
points <- records[records$run_fate == "model", ]
area <- natural_area(terra::vect(points, geom = c("longitude", "latitude"), crs = "EPSG:4326"),
                     read_vector(project$layers$ecoregions), cfg$gap$ecoregion_id, extent,
                     cfg$model$natural_area$min_points)
presences <- model_presences(points, predictors, area, cfg)

# as background_points(), with the natural area cut out once
env <- terra::mask(terra::crop(predictors, area), area)
complete <- terra::app(env, "sum")
cells <- which(!is.na(terra::values(complete)[, 1]))
n <- as.integer(min(cfg$model$background_max, floor(sum(terra::expanse(area, unit = "km"))), length(cells)))
weight <- terra::values(terra::cellSize(complete, unit = "km"))[cells, 1]
draw <- function(seed, n) {
  set.seed(seed)
  sample(cells, n, prob = weight)
}
seeds <- unlist(lapply(run_seeds, function(s) {
  vapply(seq_len(max_replicates), function(r) replicate_seed(taxon_seed(s, id), r), integer(1))
}))
draws <- lapply(seeds, draw, n = n)
sampled <- draw(99L, min(sample_cells, length(cells)))
pool <- unique(c(unlist(draws), sampled))
pool_xy <- terra::xyFromCell(complete, pool)
pool_env <- terra::extract(predictors, pool_xy)
presence_xy <- as.matrix(presences[c("longitude", "latitude")])
presence_rows <- data.frame(presence = 1L, longitude = presence_xy[, 1], latitude = presence_xy[, 2],
                            terra::extract(predictors, presence_xy))
data <- lapply(draws, function(d) {
  at <- match(d, pool)
  rows <- rbind(presence_rows, data.frame(presence = 0L, longitude = pool_xy[at, 1],
                                          latitude = pool_xy[at, 2], pool_env[at, , drop = FALSE]))
  rows <- rows[stats::complete.cases(rows), ]
  rownames(rows) <- NULL
  rows
})
names(data) <- seeds
# the first must be what the pipeline builds
pipeline <- model_data(presences, background_points(area, predictors, cfg$model$background_max, seeds[1]),
                       predictors)
stopifnot(isTRUE(all.equal(data[[1]], pipeline, check.attributes = FALSE)))
sample_env <- pool_env[match(sampled, pool), , drop = FALSE]
saveRDS(list(concept_id = id, taxon = input$taxon, data = data,
             sample_env = sample_env[stats::complete.cases(sample_env), ],
             cells_km2 = sum(weight), predictor_names = names(predictors)), file)
message(id, ": ", length(data), " draws of ", n, ", ", round(difftime(Sys.time(), started, units = "mins"), 1), " min")
