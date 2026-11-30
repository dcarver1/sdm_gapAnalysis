#' Per-taxon modelling steps
#'
#' All spatial work uses `terra`. Every function takes its inputs as
#' arguments and its settings from the run config; none reads globals.
#' Randomness comes from a seed derived from the run seed and the concept id,
#' so a taxon's result does not depend on which other taxa ran.
#' @name model
NULL

#' @describeIn model Seed for one taxon.
taxon_seed <- function(seed, concept_id) {
  codes <- utf8ToInt(concept_id)
  as.integer(seed + sum(codes * seq_along(codes)) %% 100000L)
}

#' @describeIn model Ecoregions containing at least one model point, one
#'   feature per ecoregion id, cut to the project region. This is the area the
#'   model is fitted and projected in.
#' @param points `terra` points.
#' @param ecoregions `terra` polygons.
#' @param id_column Ecoregion id field.
#' @param extent Project region.
#' @param min_points Points an ecoregion must hold to join (`model$natural_area$min_points`).
natural_area <- function(points, ecoregions, id_column, extent, min_points = 1) {
  ecoregions <- terra::crop(ecoregions, extent)
  hit <- terra::extract(ecoregions[, id_column], points)
  ids <- unique(stats::na.omit(hit[[id_column]]))
  if (!length(ids)) stop("No model point falls in an ecoregion.", call. = FALSE)
  if (!is.null(min_points) && min_points > 1) {
    # an ecoregion joins only with at least `min_points` points; if none
    # has that many, the one with the most is used
    n <- table(stats::na.omit(hit[[id_column]]))
    ids <- names(n)[n >= min_points]
    if (!length(ids)) ids <- names(n)[n == max(n)]
  }
  area <- ecoregions[ecoregions[[id_column]][[1]] %in% ids, ]
  terra::aggregate(area, by = id_column)
}

#' @describeIn model Random background points: grid cells of the natural
#'   area that have a value for every predictor, drawn without replacement
#'   with probability proportional to cell area. One per square kilometre of
#'   natural area, up to `max_points` and to the number of such cells. Each
#'   point is a cell centre.
#' @param predictors Predictor stack; defines the cells.
background_points <- function(natural_area, predictors, max_points = 10000, seed = NULL,
                              target = NULL) {
  env <- terra::mask(terra::crop(predictors, natural_area), natural_area)
  complete <- terra::app(env, "sum")   # NA wherever any predictor is NA
  cells <- which(!is.na(terra::values(complete)[, 1]))
  if (!length(cells)) stop("The natural area holds no cell with predictor values.", call. = FALSE)
  area_km2 <- sum(terra::expanse(natural_area, unit = "km"))
  n <- as.integer(min(max_points, floor(area_km2), length(cells)))
  weight <- terra::values(terra::cellSize(complete, unit = "km"))[cells, 1]
  # background drawn where the genus has been recorded (see target_group_weights())
  if (!is.null(target)) weight <- weight * terra::values(target_group_weights(target, complete))[cells, 1]
  if (!is.null(seed)) set.seed(seed)
  xy <- terra::xyFromCell(complete, sample(cells, n, prob = weight))
  data.frame(longitude = xy[, 1], latitude = xy[, 2])
}

#' @describeIn model Predictor values at presence and background points.
#'   Points with no predictor value (sea, outside the grid) are dropped.
#' @param presence Data frame with `longitude`, `latitude`.
#' @return Data frame: presence (1/0), longitude, latitude, one column per
#'   predictor.
model_data <- function(presence, background, predictors) {
  xy <- rbind(
    data.frame(presence = 1L, presence[c("longitude", "latitude")]),
    data.frame(presence = 0L, background[c("longitude", "latitude")])
  )
  values <- terra::extract(predictors, as.matrix(xy[c("longitude", "latitude")]))
  data <- cbind(xy, values)
  data <- data[stats::complete.cases(data), ]
  rownames(data) <- NULL
  data
}

#' @describeIn model Drop predictors correlated with a more important one.
#'   Walks the predictors in order of importance; each one not already
#'   dropped removes every later predictor with |r| above `threshold`.
#' @param x Predictor columns, ordered by importance.
#' @param full Test every predictor (`TRUE`) or only the top five, as in the
#'   published method.
#' @return Names of the predictors kept.
prune_correlated <- function(x, threshold = 0.7, full = FALSE) {
  correlation <- stats::cor(x, method = "pearson")
  names <- colnames(correlation)
  dropped <- character(0)
  last <- if (full) length(names) else min(5, length(names))
  for (i in seq_len(last)) {
    if (names[i] %in% dropped || i == length(names)) next
    later <- names[(i + 1):length(names)]
    dropped <- union(dropped, later[abs(correlation[later, names[i]]) > threshold])
  }
  setdiff(names, dropped)
}

#' @describeIn model Variable selection: VSURF's thresholding step ranks the
#'   predictors and drops the uninformative ones; correlation pruning then
#'   removes redundant ones. At least two predictors are always kept, since
#'   maxnet cannot fit one. Reproducible for a given seed and worker count.
#' @return List: `variables` (kept, in order of importance) and `table` (every
#'   ranked predictor with its importance and whether it was kept).
select_variables <- function(data, predictor_names, cfg, seed) {
  workers <- cfg$model$variable_selection$workers
  if (identical(cfg$model$variable_selection$method, "fixed")) {
    # a set chosen beforehand, in the order given; correlated ones are still
    # pruned, each against those before it
    ranked <- intersect(unlist(cfg$model$variable_selection$fixed), predictor_names)
    if (length(ranked) < 2) stop("variable_selection$fixed names fewer than two predictors.", call. = FALSE)
    kept <- prune_correlated(data[ranked], cfg$model$corr_pruning$threshold, TRUE)
    if (length(kept) < 2) kept <- ranked[1:2]
    kept <- cap_predictors(kept, data, cfg)
    return(list(variables = kept, table = data.frame(variable = ranked, importance = NA_real_,
                                                     selected = ranked %in% kept)))
  }
  old_kind <- RNGkind("L'Ecuyer-CMRG")
  on.exit(do.call(RNGkind, as.list(old_kind)))
  set.seed(seed)
  vsurf <- VSURF::VSURF_thres(
    x = data[predictor_names], y = factor(data$presence),
    parallel = workers > 1, clusterType = "FORK", ncores = workers, verbose = FALSE
  )
  ranked <- predictor_names[vsurf$varselect.thres]
  kept <- prune_correlated(data[ranked], cfg$model$corr_pruning$threshold,
                           isTRUE(cfg$model$corr_pruning$full))
  kept <- cap_predictors(kept, data, cfg)
  table <- data.frame(variable = ranked, importance = vsurf$imp.varselect.thres,
                      selected = ranked %in% kept)
  # maxnet cannot fit a single predictor: the next most important is added
  # back, even if it was dropped as correlated or ranked uninformative
  if (length(kept) < 2) {
    every <- predictor_names[vsurf$imp.mean.dec.ind]
    kept <- utils::head(union(kept, c(ranked, every)), 2)
    extra <- setdiff(kept, table$variable)
    table <- rbind(table, data.frame(
      variable = extra, importance = vsurf$imp.mean.dec[match(extra, every)],
      selected = rep(TRUE, length(extra))
    ))
    table$selected <- table$variable %in% kept
  }
  list(variables = kept, table = table)
}

# With `model$presences_per_predictor` set, at most one predictor per that
# many presences is kept (never fewer than two), the most important first.
cap_predictors <- function(kept, data, cfg) {
  per <- cfg$model$presences_per_predictor
  if (is.null(per)) return(kept)
  utils::head(kept, max(2, floor(sum(data$presence == 1) / per)))
}

# Threshold from a ROC curve: the candidates are the points of maximum TSS
# and of minimum distance to the top-left corner; the one with the highest
# specificity is used.
roc_threshold <- function(roc) {
  s <- data.frame(sensi = round(roc$sensitivities, 3), speci = round(roc$specificities, 3),
                  threshold = round(roc$thresholds, 3))
  s <- s[is.finite(s$threshold), ]
  tss <- s$sensi + s$speci - 1
  distance <- sqrt((1 - s$sensi)^2 + (s$speci - 1)^2)
  candidates <- s[tss == max(tss) | distance == min(distance), ]
  candidates[which.max(candidates$speci), ]
}

#' @describeIn model k-fold maxnet. The number of folds and the feature
#'   classes follow the number of presences (8-12: 3 folds, linear + product;
#'   13-25: 6 folds; more: 10 folds, linear + quadratic + product + hinge).
#'   In each fold the training presences are also added to the background.
#'   Folds are stratified: presences and background are each split evenly.
#' @return List: `models`, `evaluation` (one row per fold), `fold`, `features`,
#'   `regmult`, `variables`, `full` (see `model$threshold`). `NULL` below the
#'   minimum number of presences.
#' @param features,regmult Feature classes and regularisation multiplier; by
#'   default from the number of presences and the run config.
fit_sdm <- function(data, variables, cfg, seed, features = NULL, regmult = NULL) {
  loadNamespace("maxnet")
  n <- sum(data$presence == 1)
  if (n < cfg$model$min_points) return(NULL)
  k <- if (n <= 12) 3 else if (n <= 25) 6 else 10
  if (is.null(features)) features <- sdm_features(n, cfg$model$features)
  if (is.null(regmult)) regmult <- cfg$model$regmult
  if (isTRUE(cfg$model$small_models$enabled)) features <- cfg$model$small_models$features

  # folds are drawn within presences and within background, so every fold
  # holds its share of each
  set.seed(seed)
  fold <- integer(nrow(data))
  for (class in c(1L, 0L)) {
    rows <- which(data$presence == class)
    fold[rows] <- sample(rep(seq_len(k), length.out = length(rows)))
  }

  fit_fold <- function(i) {
    train <- data[fold != i, ]
    test <- data[fold == i, ]
    fitted <- fit_model(train, variables, features, regmult, cfg)
    model <- fitted$model
    used <- fitted$features
    predict_at <- function(d) as.numeric(stats::predict(model, d[variables], type = "logistic"))
    roc <- function(d, p) pROC::roc(d$presence, p, levels = c(0, 1), direction = "<", quiet = TRUE)
    roc_train <- roc(train, predict_at(train))
    threshold <- roc_threshold(roc_train)
    pred_test <- predict_at(test)
    positive <- pred_test >= threshold$threshold
    a <- sum(positive & test$presence == 1)
    b <- sum(positive & test$presence == 0)
    c <- sum(!positive & test$presence == 1)
    d <- sum(!positive & test$presence == 0)
    list(model = model, evaluation = data.frame(
      fold = i, features = used,
      n_train_presence = sum(train$presence == 1), n_test_presence = sum(test$presence == 1),
      auc_train = as.numeric(roc_train$auc), auc_test = as.numeric(roc(test, pred_test)$auc),
      threshold = threshold$threshold,
      sensitivity_train = threshold$sensi, specificity_train = threshold$speci,
      sensitivity_test = a / (a + c), specificity_test = d / (b + d)
    ))
  }
  workers <- min(k, cfg$model$fold_workers)
  folds <- fork_lapply(seq_len(k), fit_fold, workers)
  # `model$threshold: full_model`: one model fitted to all the data gives
  # the distribution and its threshold; the folds then only evaluate
  full <- NULL
  if (identical(cfg$model$threshold, "full_model")) {
    model <- fit_model(data, variables, features, regmult, cfg)$model
    p <- as.numeric(stats::predict(model, data[variables], type = "logistic"))
    roc <- pROC::roc(data$presence, p, levels = c(0, 1), direction = "<", quiet = TRUE)
    full <- list(model = model, threshold = roc_threshold(roc)$threshold)
  }
  list(
    models = lapply(folds, `[[`, "model"),
    evaluation = do.call(rbind, lapply(folds, `[[`, "evaluation")),
    fold = fold, features = features, regmult = regmult, variables = variables, full = full
  )
}

#' @describeIn model `lapply` over forked workers that never returns less
#'   than it was asked for: an element whose worker died or failed is
#'   computed again in this process, where an error stops the run. (A worker
#'   that dies returns nothing, with only a warning; a result silently
#'   missing is worse than a slow one.)
fork_lapply <- function(x, f, workers = 1) {
  if (workers <= 1 || length(x) <= 1) return(lapply(x, f))
  out <- suppressWarnings(parallel::mclapply(x, f, mc.cores = workers))
  lost <- vapply(out, function(o) is.null(o) || inherits(o, "try-error"), logical(1))
  out[lost] <- lapply(x[lost], f)
  # a worker that died can take the session's temporary folder with it
  tempdir(check = TRUE)
  out
}

#' @describeIn model Project every fold over the natural area with
#'   `terra::predict`, summarise to median, mean and standard deviation, and
#'   threshold the median (mean of the fold thresholds) to a map of 1 / NA.
#'   Rasters are written to `dir`. `workers` folds are projected at once.
#' @return List: file paths, `threshold`, and `asd15`, the percentage of
#'   cells whose standard deviation across folds exceeds 0.15.
project_sdm <- function(fit, predictors, natural_area, dir, workers = 1) {
  # the folds may have been fitted in forked workers, leaving maxnet (and its
  # predict method) unloaded in this process
  loadNamespace("maxnet")
  env <- terra::mask(terra::crop(predictors[[fit$variables]], natural_area), natural_area)
  workers <- min(workers, length(fit$models))
  if (workers > 1) {
    # folds projected side by side: each worker reads the predictors from a
    # file and writes its fold to one (double precision, so the values are
    # those of the one-at-a-time route)
    tmp <- tempfile("project_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
    env_file <- file.path(tmp, "env.tif")
    terra::writeRaster(env, env_file, datatype = "FLT8S")
    fold_files <- file.path(tmp, sprintf("fold_%02d.tif", seq_along(fit$models)))
    # separate R processes, not forks: a forked copy of a process that has
    # GDAL open can wait for ever on a lock (seen: an 11-hour hang)
    groups <- split(seq_along(fit$models), rep_len(seq_len(workers), length(fit$models)))
    jobs <- lapply(groups, function(g) {
      callr::r_bg(function(env_file, models, files, share, predict_small) {
        loadNamespace("maxnet")
        # a fresh process does not know this repo's predict method
        assign("predict.small_models", predict_small, envir = globalenv())
        # each process may plan for its share of memory only
        terra::terraOptions(memfrac = 0.5 * share, progress = 0)
        for (i in seq_along(models)) {
          terra::predict(terra::rast(env_file), models[[i]], type = "logistic", na.rm = TRUE,
                         filename = files[i], wopt = list(datatype = "FLT8S"))
        }
        TRUE
      }, args = list(env_file = env_file, models = fit$models[g], files = fold_files[g],
                  share = 1 / workers, predict_small = predict.small_models),
      supervise = TRUE)
    })
    on.exit(for (job in jobs) if (job$is_alive()) job$kill(), add = TRUE)
    for (job in jobs) job$wait()
    done <- vapply(jobs, function(job) isTRUE(tryCatch(job$get_result(), error = function(e) FALSE)),
                   logical(1))
    if (!all(done) || !all(file.exists(fold_files))) {
      stop("Projecting the folds failed.", call. = FALSE)
    }
    folds <- terra::rast(fold_files)
    env <- terra::rast(env_file)
  } else {
    folds <- terra::rast(lapply(fit$models, function(model) {
      terra::predict(env, model, type = "logistic", na.rm = TRUE)
    }))
  }
  threshold <- mean(fit$evaluation$threshold)
  median <- terra::median(folds, na.rm = TRUE)
  stdev <- fold_sd(folds)
  files <- c(median = "sdm_median.tif", mean = "sdm_mean.tif", stdev = "sdm_stdev.tif",
             distribution = "distribution.tif")
  files <- stats::setNames(file.path(dir, files), names(files))
  write <- function(x, file, name) {
    names(x) <- name
    terra::writeRaster(x, file, overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
  }
  write(median, files[["median"]], "median")
  write(terra::mean(folds, na.rm = TRUE), files[["mean"]], "mean")
  write(stdev, files[["stdev"]], "stdev")
  distribution <- median > threshold
  if (!is.null(fit$full)) {
    threshold <- fit$full$threshold
    full <- terra::predict(env, fit$full$model, type = "logistic", na.rm = TRUE)
    write(full, file.path(dir, "sdm_full.tif"), "full")
    distribution <- full > threshold
  }
  write(terra::ifel(distribution, 1, NA), files[["distribution"]], "distribution")
  list(files = files, threshold = threshold,
       asd15 = 100 * terra::global(stdev > 0.15, "mean", na.rm = TRUE)[[1]])
}

#' @describeIn model Standard deviation across fold projections: the sample
#'   SD, as for the SD of test AUC (terra's default is the population SD).
fold_sd <- function(folds) terra::stdev(folds, pop = FALSE, na.rm = TRUE)

#' @describeIn model Validity rule: mean test AUC, its standard deviation
#'   across folds, and ASD15, against the limits in `cfg$model$validity`.
#' @return One-row data frame: the three values, `valid`, and `reason`.
assess_validity <- function(evaluation, asd15, cfg, spatial = NULL) {
  limits <- cfg$model$validity
  atauc <- mean(evaluation$auc_test)
  stauc <- stats::sd(evaluation$auc_test)
  # `validity$basis: spatial`: the rule is applied to the spatial-block AUCs
  if (identical(limits$basis, "spatial") && !is.null(spatial) && sum(!is.na(spatial$auc)) >= 2) {
    atauc <- mean(spatial$auc, na.rm = TRUE)
    stauc <- stats::sd(spatial$auc, na.rm = TRUE)
  }
  reasons <- c(
    if (atauc <= limits$auc_min) "low mean test AUC",
    if (stauc >= limits$auc_sd_max) "high SD of test AUC",
    if (asd15 > limits$asd15_max) "high ASD15"
  )
  data.frame(mean_test_auc = atauc, sd_test_auc = stauc, asd15 = asd15,
             valid = !length(reasons),
             reason = if (length(reasons)) paste(reasons, collapse = "; ") else "all conditions met")
}

#' @describeIn model Buffer distribution: a circle of `buffer_km` round every
#'   point, within the natural area, on the predictor grid. Used when there
#'   are too few points to model.
buffer_distribution <- function(points, natural_area, template, buffer_km, file) {
  grid <- terra::mask(terra::crop(template, natural_area), natural_area)
  buffer <- terra::buffer(points, width = buffer_km * 1000)
  distribution <- terra::mask(terra::rasterize(buffer, grid, field = 1), grid)
  names(distribution) <- "distribution"
  terra::writeRaster(distribution, file, overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
  file
}

#' @describeIn model Protected areas as a 1 / NA raster on the predictor grid
#'   (a cell is protected when its centre falls in a polygon). Derived once
#'   per project and resolution, written under `derived/` in the data root.
#'   A project may instead register protected areas already rasterised: that
#'   file is used as it is, and must be on the predictor grid.
protected_area_raster <- function(project) {
  template <- terra::rast(input_path(project$layers$predictors))[[1]]
  source <- input_path(project$layers$protected_areas)
  if (grepl("\\.tiff?$", source, ignore.case = TRUE)) {
    terra::compareGeom(terra::rast(source), template, stopOnError = TRUE,
                       messages = TRUE)
    return(source)
  }
  file <- file.path(data_root(), "derived", project$name,
                    paste0("protected_", project$layers$protected_areas, "_on_",
                           project$layers$predictors, ".tif"))
  if (file.exists(file)) return(file)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  polygons <- terra::vect(source)
  raster <- terra::rasterize(polygons, template, field = 1)
  names(raster) <- "protected"
  terra::writeRaster(raster, file, gdal = "COMPRESS=DEFLATE")
  file
}
