# Screen method settings on one taxon without projecting a map.
#
#   Rscript tests/method_tests/screen.R <concept_id> [setting ...]
#
# For every setting of screen_settings.yml (or those named) and every run
# seed, the taxon is selected, fitted and tested exactly as the pipeline
# would (fit_taxon()), from the model data kept by screen_prepare.R. What is
# left out is the projection and the gap scores: area is the share of a
# fixed sample of natural-area cells predicted present, times the area of
# the cells that could be predicted. Rows go to
# runs/vitis16_screen/results/<concept_id>.csv as they finish; a row already
# there is not run again. SCREEN_WORKERS (default 4) sets how many folds or
# blocks are fitted at once; it does not change a result.

for (f in list.files("R", full.names = TRUE)) source(f)
source("tests/method_tests/screen_common.R")
args <- commandArgs(trailingOnly = TRUE)
id <- args[1]
settings <- yaml::read_yaml("tests/method_tests/screen_settings.yml")
if (length(args) > 1) settings <- settings[args[-1]]
workers <- as.integer(Sys.getenv("SCREEN_WORKERS", "4"))
root <- screen_root()
cache <- readRDS(file.path(root, "data", paste0(id, ".rds")))
out <- file.path(root, "results", paste0(id, ".csv"))
done <- if (file.exists(out)) utils::read.csv(out)[c("setting", "run_seed")] else NULL

for (name in names(settings)) {
  setting <- settings[[name]]
  cfg <- screen_cfg(if (is.null(setting$config)) list() else setting$config)
  cfg$model$fold_workers <- workers
  n_seeds <- if (is.null(setting$seeds)) length(run_seeds) else setting$seeds
  for (run_seed in run_seeds[seq_len(n_seeds)]) {
    if (any(done$setting == name & done$run_seed == run_seed)) next
    started <- Sys.time()
    seed <- taxon_seed(run_seed, id)
    data <- cache$data[as.character(vapply(seq_len(cfg$model$replicates), replicate_seed, integer(1), seed = seed))]
    predictor_names <- setdiff(cache$predictor_names, unlist(cfg$model$exclude_predictors))
    # predictors are selected once per seed and way of selecting
    how <- cfg$model[c("variable_selection", "corr_pruning", "presences_per_predictor", "exclude_predictors")]
    selection_file <- file.path(root, "selections", paste0(id, "_", digest::digest(list(seed, how)), ".rds"))
    selection <- if (file.exists(selection_file)) readRDS(selection_file)
    fitted <- fit_taxon(data, predictor_names, cfg, seed, block_seed(id), selection)
    if (is.null(selection)) saveRDS(fitted$selection, selection_file)
    fit <- fitted$fit
    spatial <- fitted$spatial
    if (isTRUE(setting$nested_tune)) {
      spatial <- nested_block_auc(data[[1]], fit$variables, cfg, block_seed(id), workers)
    }
    prediction <- vapply(fit$models, function(m) {
      as.numeric(stats::predict(m, cache$sample_env[fit$variables], type = "logistic"))
    }, numeric(nrow(cache$sample_env)))
    threshold <- mean(fit$evaluation$threshold)
    share <- mean(apply(prediction, 1, stats::median) > threshold)
    by_partition <- tapply(spatial$auc, factor(spatial$partition, seq_len(cfg$model$spatial_blocks$partitions)),
                           mean, na.rm = TRUE)
    row <- data.frame(
      concept_id = id, setting = name, run_seed = run_seed,
      presences = sum(data[[1]]$presence == 1), variables = length(fit$variables),
      features = fit$features, regmult = fit$regmult, models = length(fit$models),
      spatial_auc = spatial_auc_mean(spatial), t(stats::setNames(by_partition, paste0("spatial_auc_p", names(by_partition)))),
      random_auc = mean(fit$evaluation$auc_test), threshold = threshold,
      area_share = share, area_km2 = share * cache$cells_km2,
      seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs"))),
      variables_named = paste(fit$variables, collapse = " ")
    )
    utils::write.table(row, out, sep = ",", row.names = FALSE, col.names = !file.exists(out),
                       append = file.exists(out), qmethod = "double")
    message(format(Sys.time(), "%T "), id, " ", name, " ", run_seed, ": ", row$seconds, " s")
  }
}
