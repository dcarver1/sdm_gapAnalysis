# Regression against the published Vitis method (decision 3).
#
#   Rscript tests/regression/published_vitis.R [old_repo]
#
# Compares, for the baseline taxa of config/published.yml, three sets of
# values:
#   published  what run09162026_1k stored in the old repo (read, never written)
#   rescored   GapAnalysis scores computed here from the old run's stored
#              distribution raster, with the old points, ecoregions and
#              protected areas: the scoring alone
#   pipeline   this repo's full run (run_pipeline("config/published.yml")):
#              the model as well
# Writes comparison.csv to the run folder and prints it.
#
# The layout of the old run folder is known only to this script, not to R/.

for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
old_repo <- if (length(args)) args[1] else "~/trueNAS/work/cwr_wildgrapes"
old_run <- "run09162026_1k"
cfg <- read_run_config("config/published.yml")
project <- read_project(cfg$project)

occurrence_file <- occurrence_path(project, cfg$occurrence$read_version)
occurrence <- read_occurrence_table(occurrence_file)
index <- read_occurrence_index(occurrence_file)
ecoregions <- read_vector(project$layers$ecoregions)
protected <- terra::rast(protected_area_raster(project))

rows <- function(set, metric, value, class = NA_character_) {
  data.frame(set = set, metric = metric, value = as.numeric(value), class = as.character(class))
}

# what the old run stored, under this repo's metric names
published <- function(dir) {
  csv <- function(...) utils::read.csv(file.path(dir, ...))
  counts <- csv("occurances", "counts.csv")
  points <- sf::st_read(file.path(dir, "occurances", "spatialData.gpkg"), quiet = TRUE)
  srs_ex <- csv("gap_analysis", "srs_ex.csv"); grs_ex <- csv("gap_analysis", "grs_ex.csv")
  ers_ex <- csv("gap_analysis", "ers_ex.csv"); fcs_ex <- csv("gap_analysis", "fcs_ex.csv")
  srs_in <- csv("gap_analysis", "srs_in.csv"); grs_in <- csv("gap_analysis", "grs_in.csv")
  ers_in <- csv("gap_analysis", "ers_in.csv"); fcs_in <- csv("gap_analysis", "fcs_in.csv")
  both <- csv("gap_analysis", "fcs_combined.csv")
  model <- csv("occurances", "modelDataSummary.csv")
  variables <- csv("occurances", "topVariablesData.csv")
  evaluation <- csv("results", "evaluationTable.csv")
  auc <- csv("results", "aucMetrics.csv")
  rbind(
    rows("published", "records_counted", counts$totalRecords),
    rows("published", "records_G", counts$totalGRecords),
    rows("published", "records_H", counts$totalHRecords),
    rows("published", "model_points", nrow(points)),
    rows("published", "model_points_G", sum(points$type == "G")),
    rows("published", "model_points_H", sum(points$type == "H")),
    rows("published", "presences_in_model", model$presenceRecords),
    rows("published", "background_points", model$backgroudRecords),
    rows("published", "variables_selected", sum(variables$includeInFinal)),
    rows("published", "folds", nrow(evaluation)),
    rows("published", "threshold", mean(evaluation$threshold_train)),
    rows("published", "mean_test_auc", auc$ATAUC),
    rows("published", "sd_test_auc", auc$STAUC),
    rows("published", "asd15", 100 * auc$ASD15),   # stored as a proportion
    rows("published", "model_valid", as.numeric(auc$Valid)),
    rows("published", "SRSex", srs_ex$SRS), rows("published", "GRSex", grs_ex$GRS),
    rows("published", "ERSex", ers_ex$ERS), rows("published", "FCSex", fcs_ex$FCS, fcs_ex$FCS_Score),
    rows("published", "SRSin", srs_in$SRS), rows("published", "GRSin", grs_in$GRS),
    rows("published", "ERSin", ers_in$ERS), rows("published", "FCSin", fcs_in$FCS, fcs_in$FCS_Score),
    rows("published", "FCSc_min", both$FCSc_min, both$FCSc_min_class),
    rows("published", "FCSc_max", both$FCSc_max, both$FCSc_max_class),
    rows("published", "FCSc_mean", both$FCSc_mean, both$FCSc_mean_class),
    rows("published", "distribution_area_km2", grs_ex$SPP_AREA_km2),
    rows("published", "g_buffer_area_km2", grs_ex$G_AREA_km2),
    rows("published", "protected_area_km2", grs_in$SPP_WITHIN_PA_AREA_km2),
    rows("published", "ecoregions_in_distribution", ers_in$SPP_N_ECO),
    rows("published", "ecoregions_in_distribution_ex", ers_ex$SPP_N_ECO),
    rows("published", "ecoregions_in_g_buffer", ers_ex$G_N_ECO),
    rows("published", "ecoregions_protected", ers_in$SPP_WITHIN_PA_N_ECO),
    rows("published", "points_in_distribution", srs_in$NTOTAL),
    rows("published", "points_protected", srs_in$ProTotal)
  )
}

# GapAnalysis scores from the old run's stored distribution raster
rescored <- function(dir, concept_id, taxon) {
  records <- taxon_input(concept_id, occurrence, index, cfg$taxonomy$rollup)$records
  records <- run_fates(record_sets(records), project_extent(project), cfg$model$thin, 1)
  counted <- records[records$counted, ]
  points <- records[records$run_fate == "model", ]
  stored <- terra::rast(file.path(dir, "results", "prj_threshold.tif"))
  distribution <- terra::classify(stored, cbind(0, NA))   # stored as 1 / 0
  gap <- gap_scores(taxon, counted, points, distribution, ecoregions, protected, cfg)
  m <- gap_metrics(gap)
  rbind(
    rows("rescored", c("records_counted", "records_G", "records_H", "model_points",
                       "model_points_G", "model_points_H"),
         c(nrow(counted), sum(counted$type == "G"), sum(counted$type == "H"), nrow(points),
           sum(points$type == "G"), sum(points$type == "H"))),
    rows("rescored", m$metric, m$value, m$class),
    rows("rescored", "ecoregions_in_distribution_ex", gap$ers_ex$results$`Ecoregions with records`)
  )
}

pipeline <- function(concept_id) {
  file <- file.path(run_dir(cfg$run_id), "taxa", concept_id, "metrics.csv")
  if (!file.exists(file)) return(NULL)
  m <- utils::read.csv(file)
  m <- m[!is.na(m$value), ]
  rbind(rows("pipeline", m$metric, m$value, m$class), rows("pipeline", "method_is_sdm", m$method[1] == "sdm"))
}

concepts <- unlist(cfg$taxonomy$only)
long <- do.call(rbind, lapply(concepts, function(concept_id) {
  taxon <- index$concept_name[match(concept_id, index$concept_id)]
  dir <- file.path(path.expand(old_repo), "data", "Vitis", taxon, old_run)
  cbind(taxon = taxon, rbind(published(dir), rescored(dir, concept_id, taxon), pipeline(concept_id)))
}))

wide <- function(column) {
  w <- stats::reshape(long[c("taxon", "metric", "set", column)], idvar = c("taxon", "metric"),
                      timevar = "set", direction = "wide")
  names(w) <- sub(paste0("^", column, "\\."), "", names(w))
  w
}
value <- wide("value"); class <- wide("class")
for (set in c("published", "rescored", "pipeline")) if (!set %in% names(value)) { value[[set]] <- NA_real_; class[[set]] <- NA_character_ }
comparison <- data.frame(
  value[c("taxon", "metric", "published", "rescored", "pipeline")],
  rescored_minus_published = value$rescored - value$published,
  pipeline_minus_published = value$pipeline - value$published,
  class_published = class$published, class_rescored = class$rescored, class_pipeline = class$pipeline
)
comparison <- comparison[!is.na(comparison$published), ]
out <- file.path(run_dir(cfg$run_id), "comparison.csv")
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(comparison, out, na = "")
print(format(comparison, digits = 6), row.names = FALSE)
message("Written: ", out)
