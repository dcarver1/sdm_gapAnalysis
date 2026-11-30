# Shared by screen_prepare.R, screen.R and screen_assess.R.

run_seeds <- c(1234L, 2345L, 3456L, 4567L, 5678L)
max_replicates <- 5L
sample_cells <- 20000L

screen_root <- function() {
  root <- file.path(data_root(), "runs", "vitis16_screen")
  for (d in c("data", "selections", "results")) dir.create(file.path(root, d), recursive = TRUE, showWarnings = FALSE)
  root
}

# The run config of a setting: the defaults, the screening set's shared
# settings, then what the setting changes.
screen_cfg <- function(change = list()) {
  cfg <- yaml::read_yaml("config/default.yml")
  cfg <- utils::modifyList(cfg, yaml::read_yaml("config/vitis16/_base.yml"), keep.null = TRUE)
  cfg <- utils::modifyList(cfg, change, keep.null = TRUE)
  cfg$run_id <- "vitis16_screen"
  cfg
}

# Spatial-block AUC of a tuned model, scored fairly: for each block held
# out, the settings are chosen again on the rest (on blocks drawn within
# it), so no block is scored with settings it helped to choose.
nested_block_auc <- function(data, variables, cfg, seed, workers) {
  partitions <- cfg$model$spatial_blocks$partitions
  jobs <- do.call(rbind, lapply(seq_len(partitions), function(p) {
    data.frame(partition = p, block = sort(unique(spatial_blocks(data, seed + p - 1L))))
  }))
  inner <- cfg
  inner$model$fold_workers <- 1
  one <- function(j) {
    block <- spatial_blocks(data, seed + jobs$partition[j] - 1L)
    train <- data[block != jobs$block[j], ]
    test <- data[block == jobs$block[j], ]
    auc <- NA_real_
    features <- regmult <- NA
    if (sum(train$presence == 1) >= 2 && any(test$presence == 1) && any(test$presence == 0)) {
      tuned <- tune_sdm(train, variables, inner, seed)
      features <- if (is.null(tuned)) sdm_features(sum(train$presence == 1), cfg$model$features) else tuned$features
      regmult <- if (is.null(tuned)) cfg$model$regmult else tuned$regmult
      auc <- tryCatch({
        model <- fit_model(train, variables, features, regmult, cfg)$model
        p <- as.numeric(stats::predict(model, test[variables], type = "logistic"))
        as.numeric(pROC::roc(test$presence, p, levels = c(0, 1), direction = "<", quiet = TRUE)$auc)
      }, error = function(e) NA_real_)
    }
    data.frame(partition = jobs$partition[j], block = jobs$block[j], auc = auc,
               features = features, regmult = regmult)
  }
  do.call(rbind, fork_lapply(seq_len(nrow(jobs)), one, workers))
}
