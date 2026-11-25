# How much the published-method run moves from seed to seed.
#
#   Rscript tests/regression/published_seed_spread.R 1 2 3 4 5
#
# The old run cannot be repeated bit for bit here (different random stream,
# background sample and folds), so the full-pipeline regression needs a
# tolerance. This reruns config/published.yml with other seeds, as runs
# regression_published_seed<N>, and writes seed_spread.csv beside the main
# run: per taxon and metric, the lowest and highest value over all seeds
# (the main run's included).

for (f in list.files("R", full.names = TRUE)) source(f)
seeds <- as.integer(commandArgs(trailingOnly = TRUE))
base <- yaml::read_yaml("config/published.yml")
for (seed in seeds) {
  cfg <- utils::modifyList(base, list(run_id = paste0(base$run_id, "_seed", seed), seed = seed))
  file <- file.path(tempdir(), paste0(cfg$run_id, ".yml"))
  yaml::write_yaml(cfg, file)
  run_pipeline(file)
}
runs <- c(base$run_id, list.files(file.path(data_root(), "runs"),
                                  pattern = paste0("^", base$run_id, "_seed\\d+$")))
metrics <- do.call(rbind, lapply(runs, function(run) {
  utils::read.csv(file.path(data_root(), "runs", run, "metrics.csv"))
}))
metrics <- metrics[!is.na(metrics$value), ]
key <- interaction(metrics$taxon, metrics$metric, drop = TRUE, sep = "|")
spread <- data.frame(
  taxon = tapply(metrics$taxon, key, `[`, 1), metric = tapply(metrics$metric, key, `[`, 1),
  runs = as.integer(tapply(metrics$value, key, length)),
  lowest = tapply(metrics$value, key, min), highest = tapply(metrics$value, key, max),
  classes = tapply(metrics$class, key, function(x) paste(sort(unique(x[!is.na(x) & nzchar(x)])), collapse = " "))
)
out <- file.path(run_dir(base$run_id), "seed_spread.csv")
readr::write_csv(spread, out, na = "")
message("Written: ", out)
