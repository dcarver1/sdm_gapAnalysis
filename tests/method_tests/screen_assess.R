# Summarise the screening (screen.R).
#
#   Rscript tests/method_tests/screen_assess.R
#
# Reads runs/vitis16_screen/results/*.csv in the data root and writes beside
# them:
#   per_taxon.csv   one row per setting and taxon: means and spread over seeds
#   summary.csv     one row per setting, against the baseline
#   area_check.csv  the sampled area of the baseline (seed 1234) beside the
#                   projected area of the full run vitis40_published
# A setting is compared with the baseline on the seeds both were run with.

for (f in list.files("R", full.names = TRUE)) source(f)
source("tests/method_tests/screen_common.R")
root <- screen_root()
rows <- do.call(rbind, lapply(list.files(file.path(root, "results"), full.names = TRUE), utils::read.csv))
settings <- unique(rows$setting)
base <- rows[rows$setting == "baseline", ]

per_taxon <- do.call(rbind, lapply(settings, function(s) {
  do.call(rbind, lapply(split(rows[rows$setting == s, ], rows$concept_id[rows$setting == s]), function(r) {
    b <- base[base$concept_id == r$concept_id[1] & base$run_seed %in% r$run_seed, ]
    data.frame(
      setting = s, concept_id = r$concept_id[1], seeds = nrow(r), presences = r$presences[1],
      variables = stats::median(r$variables),
      spatial_auc = mean(r$spatial_auc), spatial_auc_sd = stats::sd(r$spatial_auc),
      spatial_auc_change = mean(r$spatial_auc) - mean(b$spatial_auc),
      random_auc = mean(r$random_auc),
      area_km2 = mean(r$area_km2), area_cv = stats::sd(r$area_km2) / mean(r$area_km2),
      area_max_over_min = max(r$area_km2) / min(r$area_km2),
      area_ratio = mean(r$area_km2) / mean(b$area_km2),
      seconds = sum(r$seconds)
    )
  }))
}))
readr::write_csv(per_taxon, file.path(root, "per_taxon.csv"), na = "")

summary <- do.call(rbind, lapply(settings, function(s) {
  t <- per_taxon[per_taxon$setting == s, ]
  data.frame(
    setting = s, taxa = nrow(t), seeds = stats::median(t$seeds),
    spatial_auc = mean(t$spatial_auc), below_0.7 = sum(t$spatial_auc < 0.7),
    change = mean(t$spatial_auc_change),
    change_se = stats::sd(t$spatial_auc_change) / sqrt(nrow(t)),
    up_0.02 = sum(t$spatial_auc_change > 0.02), down_0.02 = sum(t$spatial_auc_change < -0.02),
    auc_sd_between_seeds = mean(t$spatial_auc_sd),
    area_cv = mean(t$area_cv), area_cv_worst = max(t$area_cv),
    area_max_over_min_worst = max(t$area_max_over_min),
    area_ratio_median = stats::median(t$area_ratio),
    variables = stats::median(t$variables), hours = sum(t$seconds) / 3600
  )
}))
readr::write_csv(summary, file.path(root, "summary.csv"), na = "")
options(width = 250)
print(format(summary, digits = 3), row.names = FALSE)

full <- file.path(data_root(), "runs", "vitis40_published", "metrics.csv")
if (file.exists(full)) {
  m <- utils::read.csv(full)
  m <- m[m$metric == "distribution_area_km2", ]
  check <- base[base$run_seed == run_seeds[1], c("concept_id", "area_km2")]
  check$projected_km2 <- m$value[match(check$concept_id, m$concept_id)]
  check$ratio <- check$area_km2 / check$projected_km2
  readr::write_csv(check, file.path(root, "area_check.csv"), na = "")
  cat("\nSampled area over projected area, baseline seed", run_seeds[1], "\n")
  print(format(check, digits = 3), row.names = FALSE)
}
