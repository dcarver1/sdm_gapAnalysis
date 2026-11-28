# Compare each method-test run with the baseline.
#
#   Rscript tests/method_tests/assess.R [baseline] [set]
#
# baseline: default vitis40_published. set: a config folder such as
# config/vitis16 whose _base.yml lists taxa in taxonomy$only; every run
# (vitis40_* and vitis16_*) is then compared on those taxa only, and the
# output goes to runs/vitis16_assessment/.
#
# Reads metrics.csv and timing.csv of every run named vitis40_* in the data
# root and writes, under runs/vitis40_assessment/:
#   per_taxon.csv  one row per run and taxon: the measures compared
#   summary.csv    one row per run: how it differs from the baseline
# A run still in progress is included with the taxa it has so far.

for (f in list.files("R", full.names = TRUE)) source(f)
args <- commandArgs(trailingOnly = TRUE)
baseline <- if (length(args)) args[1] else "vitis40_published"
root <- file.path(data_root(), "runs")
set <- if (length(args) > 1) args[2] else NULL
only <- if (!is.null(set)) unlist(yaml::read_yaml(file.path(set, "_base.yml"))$taxonomy$only)
runs <- list.files(root, pattern = if (is.null(set)) "^vitis40_" else "^vitis(40|16)_")
runs <- runs[file.exists(file.path(root, runs, "metrics.csv")) & !grepl("_assessment$", runs)]

keep <- c("model_points", "presences_in_model", "presence_cells", "variables_selected", "threshold",
          "threshold_fold_min", "threshold_fold_max", "random_auc_mean", "spatial_auc_mean",
          "spatial_auc_min", "spatial_blocks", "regmult", "model_valid", "distribution_area_km2",
          "SRSex", "GRSex", "ERSex", "FCSex", "SRSin", "GRSin", "ERSin", "FCSin", "FCSc_mean")
wide <- do.call(rbind, lapply(runs, function(run) {
  m <- utils::read.csv(file.path(root, run, "metrics.csv"))
  if (!nrow(m)) return(NULL)
  taxa <- unique(m[c("concept_id", "taxon", "method")])
  for (k in keep) taxa[[k]] <- m$value[match(paste(taxa$concept_id, k), paste(m$concept_id, m$metric))]
  class_of <- function(k) m$class[match(paste(taxa$concept_id, k), paste(m$concept_id, m$metric))]
  taxa$features <- class_of("regmult")
  taxa$class_ex <- class_of("FCSex"); taxa$class_in <- class_of("FCSin"); taxa$class_c <- class_of("FCSc_mean")
  taxa$reason <- class_of("method_reason")
  timing <- utils::read.csv(file.path(root, run, "timing.csv"))
  taxa$seconds <- timing$seconds[match(taxa$concept_id, timing$concept_id)]
  cbind(run = run, taxa)
}))
if (!is.null(only)) wide <- wide[wide$concept_id %in% only, ]
out <- file.path(root, if (is.null(set)) "vitis40_assessment" else paste0(basename(set), "_assessment"))
dir.create(out, showWarnings = FALSE)
readr::write_csv(wide, file.path(out, "per_taxon.csv"), na = "")

base <- wide[wide$run == baseline, ]
med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
summary <- do.call(rbind, lapply(runs, function(run) {
  r <- wide[wide$run == run, ]
  b <- base[match(r$concept_id, base$concept_id), ]
  both <- r$method == "sdm" & b$method %in% "sdm"
  d_auc <- (r$spatial_auc_mean - b$spatial_auc_mean)[both]
  area <- (r$distribution_area_km2 / b$distribution_area_km2)
  d_fcs <- r$FCSc_mean - b$FCSc_mean
  failures <- utils::read.csv(file.path(root, run, "failures.csv"))
  data.frame(
    run = run, taxa = nrow(r), failed = nrow(failures),
    sdm = sum(r$method == "sdm"), buffer = sum(r$method == "buffer"), none = sum(r$method == "none"),
    invalid = sum(r$model_valid %in% 0),
    spatial_auc_median = med(r$spatial_auc_mean), spatial_auc_below_0.7 = sum(r$spatial_auc_mean < 0.7, na.rm = TRUE),
    random_auc_median = med(r$random_auc_mean),
    spatial_auc_change_mean = mean(d_auc, na.rm = TRUE),
    spatial_auc_up_0.02 = sum(d_auc > 0.02, na.rm = TRUE), spatial_auc_down_0.02 = sum(d_auc < -0.02, na.rm = TRUE),
    variables_median = med(r$variables_selected),
    threshold_spread_median = med(r$threshold_fold_max / r$threshold_fold_min),
    area_ratio_median = med(area), area_changed_25pct = sum(abs(area - 1) > 0.25, na.rm = TRUE),
    fcs_change_mean_abs = mean(abs(d_fcs), na.rm = TRUE), fcs_change_max_abs = suppressWarnings(max(abs(d_fcs), na.rm = TRUE)),
    class_changes = sum(r$class_c != b$class_c, na.rm = TRUE),
    hours = sum(r$seconds, na.rm = TRUE) / 3600
  )
}))
readr::write_csv(summary, file.path(out, "summary.csv"), na = "")
options(width = 250)
print(format(summary, digits = 3), row.names = FALSE)
