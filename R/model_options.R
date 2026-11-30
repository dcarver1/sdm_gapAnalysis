#' Optional modelling steps
#'
#' Each is a run setting, off by default (`config/default.yml`), so a run
#' without them is the published method. They come from the modelling review
#' (`docs/modelling_review.md`); none is a default until it has been run on
#' every taxon (`docs/decisions.md`).
#' @name model_options
NULL

#' @describeIn model_options The presences a model is fitted to. By default
#'   every model point. `model$one_per_cell` keeps one per predictor cell;
#'   with `model$natural_area$min_points` above 1, points outside the natural
#'   area (in ecoregions that did not qualify) are left out. The points used
#'   for the gap scores are not changed.
model_presences <- function(points, predictors, natural_area, cfg) {
  keep <- rep(TRUE, nrow(points))
  xy <- as.matrix(points[c("longitude", "latitude")])
  minimum <- cfg$model$natural_area$min_points
  if (!is.null(minimum) && minimum > 1) {
    v <- terra::vect(xy, crs = "EPSG:4326")
    keep <- keep & terra::is.related(v, terra::aggregate(natural_area), "intersects")
  }
  if (isTRUE(cfg$model$one_per_cell)) {
    cell <- terra::cellFromXY(predictors, xy)
    keep <- keep & !duplicated(ifelse(keep, cell, -seq_along(cell)))
  }
  points[keep, ]
}

#' @describeIn model_options Feature classes for a number of presences.
#'   `published`: linear and product up to 12 presences, all four above.
#'   `maxent`: as Maxent's own defaults (linear below 10, quadratic from 10,
#'   hinge from 15, product from 80). Anything else is taken as the classes
#'   themselves, the same for every taxon (`lq`: linear and quadratic).
sdm_features <- function(n, rule = "published") {
  if (identical(rule, "maxent")) {
    return(paste0("l", if (n >= 10) "q", if (n >= 80) "p", if (n >= 15) "h"))
  }
  if (identical(rule, "published") || is.null(rule)) return(if (n <= 12) "lp" else "lqph")
  if (!grepl("^[lqpht]+$", rule)) {
    stop("model$features must be published, maxent, or feature classes such as lq.", call. = FALSE)
  }
  rule
}

#' @describeIn model_options One maxnet model: the training presences are
#'   also added to the background; if the feature classes cannot be fitted,
#'   linear and product are used.
#' @return List: `model`, `features` (those used).
fit_maxnet <- function(train, variables, features, regmult) {
  fit_data <- rbind(train, transform(train[train$presence == 1, ], presence = 0L))
  fit <- function(classes) {
    maxnet::maxnet(
      p = fit_data$presence, data = fit_data[variables], regmult = regmult,
      f = maxnet::maxnet.formula(fit_data$presence, fit_data[variables], classes = classes)
    )
  }
  used <- features
  model <- tryCatch(fit(features), error = function(e) {
    used <<- "lp"
    fit("lp")
  })
  list(model = model, features = used)
}

#' @describeIn model_options The model for one training set: maxnet on the
#'   selected predictors, or with `model$small_models$enabled` an ensemble of
#'   small models (`fit_small_models()`).
#' @return List: `model`, `features` (those used).
fit_model <- function(train, variables, features, regmult, cfg) {
  if (isTRUE(cfg$model$small_models$enabled)) {
    return(fit_small_models(train, variables, regmult, cfg$model$small_models))
  }
  fit_maxnet(train, variables, features, regmult)
}

#' @describeIn model_options Ensemble of small models (after Breiner et al.
#'   2015): one maxnet model for every pair of the selected predictors, so
#'   that no model has more than two predictors however few the presences.
#'   Each pair is weighted by Somers' D (2 x AUC - 1) on presences and
#'   background held out within the training set (`inner_folds` folds); a
#'   pair no better than chance (D <= 0) is left out. The prediction is the
#'   weighted mean of the pairs' predictions.
#' @param settings `model$small_models`: `features` (classes of each small
#'   model), `inner_folds`.
fit_small_models <- function(train, variables, regmult, settings) {
  features <- if (is.null(settings$features)) "lq" else settings$features
  k <- if (is.null(settings$inner_folds)) 3 else settings$inner_folds
  pairs <- utils::combn(variables, 2, simplify = FALSE)
  # the inner folds depend on the training set only, not on the session's
  # random numbers
  inner <- withr::with_seed(nrow(train), {
    fold <- integer(nrow(train))
    for (class in c(1L, 0L)) {
      rows <- which(train$presence == class)
      fold[rows] <- sample(rep(seq_len(k), length.out = length(rows)))
    }
    fold
  })
  auc <- function(truth, p) {
    as.numeric(pROC::roc(truth, p, levels = c(0, 1), direction = "<", quiet = TRUE)$auc)
  }
  fitted <- lapply(pairs, function(pair) {
    d <- vapply(seq_len(k), function(i) {
      test <- train[inner == i, ]
      if (!any(test$presence == 1) || sum(train$presence[inner != i] == 1) < 2) return(NA_real_)
      tryCatch({
        m <- fit_maxnet(train[inner != i, ], pair, features, regmult)$model
        2 * auc(test$presence, as.numeric(stats::predict(m, test[pair], type = "logistic"))) - 1
      }, error = function(e) NA_real_)
    }, numeric(1))
    weight <- mean(d, na.rm = TRUE)
    if (is.na(weight) || weight <= 0) return(list(weight = 0))
    model <- tryCatch(fit_maxnet(train, pair, features, regmult)$model, error = function(e) NULL)
    if (is.null(model)) list(weight = 0) else list(model = model, pair = pair, weight = weight)
  })
  kept <- Filter(function(f) f$weight > 0, fitted)
  if (!length(kept)) {
    # no pair beats chance: every pair that can be fitted, equally weighted
    kept <- Filter(Negate(is.null), lapply(pairs, function(pair) {
      model <- tryCatch(fit_maxnet(train, pair, features, regmult)$model, error = function(e) NULL)
      if (!is.null(model)) list(model = model, pair = pair, weight = 1)
    }))
  }
  if (!length(kept)) stop("No small model could be fitted.", call. = FALSE)
  weights <- vapply(kept, `[[`, numeric(1), "weight")
  model <- structure(list(models = lapply(kept, `[[`, "model"), pairs = lapply(kept, `[[`, "pair"),
                          weights = weights / sum(weights), pairs_offered = length(pairs)),
                     class = "small_models")
  list(model = model, features = features)
}

#' @describeIn model_options Prediction of an ensemble of small models.
predict.small_models <- function(object, newdata, type = "logistic", ...) {
  loadNamespace("maxnet")
  total <- numeric(nrow(newdata))
  for (i in seq_along(object$models)) {
    p <- stats::predict(object$models[[i]], newdata[, object$pairs[[i]], drop = FALSE], type = type)
    total <- total + object$weights[i] * as.numeric(p)
  }
  total
}

#' @describeIn model_options Spatial blocks: the distinct presence places are
#'   grouped by k-means (5 blocks from 25 places, 4 from 16, 3 from 9, else
#'   2), and every row, background included, joins the block of the nearest
#'   centre. `NULL` with fewer than four distinct places.
#' @return Integer block per row of `data`.
spatial_blocks <- function(data, seed) {
  xy <- as.matrix(data[c("longitude", "latitude")])
  places <- unique(xy[data$presence == 1, , drop = FALSE])
  n <- nrow(places)
  if (n < 4) return(NULL)
  k <- if (n >= 25) 5 else if (n >= 16) 4 else if (n >= 9) 3 else 2
  set.seed(seed)
  centre <- stats::kmeans(places, centers = k, nstart = 10)$centers
  distance <- outer(xy[, 1], centre[, 1], "-")^2 + outer(xy[, 2], centre[, 2], "-")^2
  max.col(-distance, ties.method = "first")
}

#' @describeIn model_options Test AUC with spatial blocks held out one at a
#'   time: a block's presences and background are tested on a model fitted
#'   to the others. A fairer measure of skill than random folds, where a
#'   test point usually has training points in the same or the next cell.
#'
#'   How the places fall into blocks moves the AUC of a small taxon by as
#'   much as 0.18 with nothing else changed (`docs/method_tests.md`), so the
#'   blocks are drawn `model$spatial_blocks$partitions` times from `seed`,
#'   and the caller passes a seed that does not depend on the run seed
#'   (`block_seed()`): every run of a taxon then sits the same test.
#'
#'   With replicates (`model$replicates`), `others` holds the other
#'   replicates' model data: each is fitted without the block and the
#'   block is scored on the mean of the predictions.
#' @param partitions How many times the blocks are drawn.
#' @return Data frame, one row per partition and block: `partition`,
#'   `block`, `n_test_presence`, `n_test_background`, `auc` (`NA` where a
#'   block cannot be tested). `NULL` when blocks cannot be made.
spatial_block_auc <- function(data, variables, cfg, seed, features, regmult = cfg$model$regmult,
                              others = NULL, partitions = cfg$model$spatial_blocks$partitions) {
  loadNamespace("maxnet")
  if (is.null(spatial_blocks(data, seed))) return(NULL)
  if (is.null(partitions)) partitions <- 1
  jobs <- do.call(rbind, lapply(seq_len(partitions), function(p) {
    data.frame(partition = p, block = sort(unique(spatial_blocks(data, seed + p - 1L))))
  }))
  one <- function(j) {
    p <- jobs$partition[j]
    b <- jobs$block[j]
    block <- spatial_blocks(data, seed + p - 1L)
    test <- data[block == b, ]
    auc <- NA_real_
    if (sum(data$presence[block != b] == 1) >= 2 && any(test$presence == 1) && any(test$presence == 0)) {
      auc <- tryCatch({
        predictions <- lapply(c(list(data), others), function(d) {
          train <- d[spatial_blocks(d, seed + p - 1L) != b, ]
          model <- fit_model(train, variables, features, regmult, cfg)$model
          as.numeric(stats::predict(model, test[variables], type = "logistic"))
        })
        prediction <- Reduce(`+`, predictions) / length(predictions)
        as.numeric(pROC::roc(test$presence, prediction, levels = c(0, 1), direction = "<", quiet = TRUE)$auc)
      }, error = function(e) NA_real_)
    }
    data.frame(partition = p, block = b, n_test_presence = sum(test$presence == 1),
               n_test_background = sum(test$presence == 0), auc = auc)
  }
  workers <- min(nrow(jobs), cfg$model$fold_workers)
  do.call(rbind, fork_lapply(seq_len(nrow(jobs)), one, workers))
}

#' @describeIn model_options Seed of a taxon's spatial blocks: from the
#'   concept id alone, so the blocks are the same in every run.
block_seed <- function(concept_id) taxon_seed(0L, concept_id)

#' @describeIn model_options Mean spatial-block AUC: the mean over the
#'   partitions of each partition's mean over its blocks.
spatial_auc_mean <- function(spatial) {
  mean(tapply(spatial$auc, spatial$partition, mean, na.rm = TRUE), na.rm = TRUE)
}

#' @describeIn model_options Choose the regularisation multiplier and
#'   feature classes for a taxon by spatial-block AUC, over the grid in
#'   `model$tune`. A feature class is offered only from Maxent's own minimum
#'   number of presences. Among settings within 0.005 of the best mean AUC,
#'   the strongest regularisation, then the fewest classes, is taken. The
#'   blocks are drawn once (`partitions`), to keep the grid affordable.
#' @return List: `features`, `regmult`, `table` (the grid with its AUC).
#'   `NULL` when blocks cannot be made.
tune_sdm <- function(data, variables, cfg, seed, partitions = 1) {
  if (is.null(spatial_blocks(data, seed))) return(NULL)
  n <- sum(data$presence == 1)
  allowed <- c(l = 0, q = 10, h = 15, p = 80)
  offered <- Filter(function(f) all(n >= allowed[strsplit(f, "")[[1]]]), unlist(cfg$model$tune$features))
  if (!length(offered)) offered <- "l"
  grid <- expand.grid(features = offered, regmult = unlist(cfg$model$tune$regmult),
                      stringsAsFactors = FALSE)
  grid$auc <- vapply(seq_len(nrow(grid)), function(i) {
    blocks <- spatial_block_auc(data, variables, cfg, seed, grid$features[i], grid$regmult[i],
                                partitions = partitions)
    mean(blocks$auc, na.rm = TRUE)
  }, numeric(1))
  grid$auc[is.nan(grid$auc)] <- NA_real_
  if (all(is.na(grid$auc))) return(NULL)
  near <- grid[!is.na(grid$auc) & grid$auc >= max(grid$auc, na.rm = TRUE) - 0.005, ]
  best <- near[order(-near$regmult, nchar(near$features)), ][1, ]
  list(features = best$features, regmult = best$regmult, table = grid)
}

#' @describeIn model_options Seed of replicate `r` of a taxon (the first is
#'   the taxon's own seed).
replicate_seed <- function(seed, r) as.integer(seed + (r - 1L) * 7919L)

#' @describeIn model_options Select, tune, fit and test one taxon's model.
#'
#' `data` is a list of model-data tables, one per replicate
#' (`model$replicates`): the same presences with a background drawn afresh
#' for each. The background draw moves a small taxon's distribution more
#' than any other random step, and the folds are next
#' (`docs/method_tests.md`), so each replicate gets its own folds and the
#' fit returned holds the fold models of all of them: the map is then the
#' median over every fold of every replicate and the threshold the mean of
#' theirs. Predictors are selected, and settings tuned, once, on the first
#' replicate (the selection's own seed changes little).
#' @param data List of model-data tables.
#' @param selection A selection made earlier, to reuse.
#' @return List: `selection`, `tuned`, `fit` (as `fit_sdm()`, with
#'   `replicate` in the evaluation when there are several), `spatial`
#'   (`NULL` unless `model$spatial_cv`).
fit_taxon <- function(data, predictor_names, cfg, seed, blocks_seed, selection = NULL) {
  first <- data[[1]]
  if (is.null(selection)) selection <- select_variables(first, predictor_names, cfg, seed)
  variables <- selection$variables
  tuned <- if (isTRUE(cfg$model$tune$enabled)) tune_sdm(first, variables, cfg, blocks_seed)
  fits <- lapply(seq_along(data), function(r) {
    fit_sdm(data[[r]], variables, cfg, replicate_seed(seed, r), tuned$features, tuned$regmult)
  })
  fit <- fits[[1]]
  if (length(fits) > 1) {
    if (!is.null(fit$full)) {
      stop("model$threshold: full_model cannot be combined with model$replicates.", call. = FALSE)
    }
    fit$models <- unlist(lapply(fits, `[[`, "models"), recursive = FALSE)
    fit$evaluation <- do.call(rbind, lapply(seq_along(fits), function(r) {
      cbind(replicate = r, fits[[r]]$evaluation)
    }))
  }
  spatial <- if (isTRUE(cfg$model$spatial_cv)) {
    spatial_block_auc(first, variables, cfg, blocks_seed, fit$features, fit$regmult, others = data[-1])
  }
  list(selection = selection, tuned = tuned, fit = fit, spatial = spatial)
}

#' @describeIn model_options Weights for drawing background where the genus
#'   has been recorded (`model$background$method: target_group`), so that the
#'   background shares the collecting bias of the presences. The records of
#'   every taxon of the project are counted on a coarse grid (cells of about
#'   `cell_km`), smoothed, and a floor of 1 % of the highest value is added
#'   so that no cell is impossible.
#' @param target Data frame of every taxon's usable points (`longitude`,
#'   `latitude`).
#' @param grid One-layer raster of the natural area's cells.
#' @return Raster on `grid`: relative sampling weight.
target_group_weights <- function(target, grid, cell_km = 10) {
  factor <- max(1, round(cell_km / (mean(terra::res(grid)) * 111)))
  coarse <- if (factor > 1) terra::aggregate(terra::rast(grid), factor) else terra::rast(grid)
  xy <- as.matrix(target[c("longitude", "latitude")])
  count <- terra::rasterize(xy, coarse, fun = "count", background = 0)
  smooth <- terra::focal(count, w = terra::focalMat(count, 2 * mean(terra::res(count)), "Gauss"),
                         fun = "sum", na.rm = TRUE, na.policy = "all")
  smooth <- smooth + 0.01 * terra::global(smooth, "max", na.rm = TRUE)[[1]]
  terra::resample(smooth, grid, method = "near")
}
