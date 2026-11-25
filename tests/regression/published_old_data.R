# Where does the model-stage difference from the published run come from?
#
#   Rscript tests/regression/published_old_data.R [old_repo]
#
# Refits two taxa with this repo's code on the old run's own model data
# (its presences and background, allmodelData.csv), three seeds each:
#   A  old data, old selected variables: only the folds and fitting are new
#   B  old data, variables selected here: selection is new as well
# and projects each fit. Compare with the published threshold and cell count
# and with the full pipeline (new background as well). Old repo: read only.

for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
old_repo <- path.expand(if (length(args)) args[1] else "~/trueNAS/work/cwr_wildgrapes")
cfg <- read_run_config("config/published.yml")
project <- read_project(cfg$project)
predictors <- terra::rast(input_path(project$layers$predictors))

out <- do.call(rbind, lapply(c("Vitis nesbittiana", "Vitis biformis", "Vitis x doaniana", "Vitis x champinii"), function(taxon) {
  dir <- file.path(old_repo, "data", "Vitis", taxon, "run09162026_1k")
  data <- utils::read.csv(file.path(dir, "occurances", "allmodelData.csv"))
  data <- data[stats::complete.cases(data[names(predictors)]), ]
  # as the old driver: background rows with identical values count once
  background <- data[data$presence == 0, ]
  data <- rbind(data[data$presence == 1, ], background[!duplicated(background[names(predictors)]), ])
  old_variables <- utils::read.csv(file.path(dir, "occurances", "topVariablesData.csv"))
  old_variables <- old_variables$varNames[old_variables$includeInFinal]
  area <- terra::vect(file.path(dir, "results", "naturalArea.gpkg"))
  published <- terra::global(terra::rast(file.path(dir, "results", "prj_threshold.tif")), "sum", na.rm = TRUE)[[1]]
  threshold <- mean(utils::read.csv(file.path(dir, "results", "evaluationTable.csv"))$threshold_train)
  rows <- list(data.frame(taxon = taxon, variant = "published", seed = NA, variables = length(old_variables),
                          threshold = threshold, cells = published))
  for (seed in 1:3) for (variant in c("A", "B")) {
    variables <- if (variant == "A") old_variables else select_variables(data, names(predictors), cfg, seed)$variables
    fit <- fit_sdm(data, variables, cfg, seed)
    tmp <- tempfile(); dir.create(tmp)
    p <- project_sdm(fit, predictors, area, tmp)
    rows[[length(rows) + 1]] <- data.frame(
      taxon = taxon, variant = variant, seed = seed, variables = length(variables), threshold = p$threshold,
      cells = terra::global(terra::rast(p$files[["distribution"]]), "sum", na.rm = TRUE)[[1]])
  }
  do.call(rbind, rows)
}))
out$cells_vs_published <- round(out$cells / ave(out$cells, out$taxon, FUN = function(x) x[1]), 3)
print(out, row.names = FALSE)
