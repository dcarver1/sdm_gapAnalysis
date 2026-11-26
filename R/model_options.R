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
#'   hinge from 15, product from 80).
sdm_features <- function(n, rule = "published") {
  if (identical(rule, "maxent")) {
    return(paste0("l", if (n >= 10) "q", if (n >= 80) "p", if (n >= 15) "h"))
  }
  if (n <= 12) "lp" else "lqph"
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
#' @return Data frame, one row per block: `block`, `n_test_presence`,
#'   `n_test_background`, `auc` (`NA` where a block cannot be tested).
#'   `NULL` when blocks cannot be made.
spatial_block_auc <- function(data, variables, cfg, seed, features, regmult = cfg$model$regmult) {
  loadNamespace("maxnet")
  block <- spatial_blocks(data, seed)
  if (is.null(block)) return(NULL)
  one <- function(b) {
    train <- data[block != b, ]
    test <- data[block == b, ]
    auc <- NA_real_
    if (sum(train$presence == 1) >= 2 && any(test$presence == 1) && any(test$presence == 0)) {
      auc <- tryCatch({
        model <- fit_maxnet(train, variables, features, regmult)$model
        p <- as.numeric(stats::predict(model, test[variables], type = "logistic"))
        as.numeric(pROC::roc(test$presence, p, levels = c(0, 1), direction = "<", quiet = TRUE)$auc)
      }, error = function(e) NA_real_)
    }
    data.frame(block = b, n_test_presence = sum(test$presence == 1),
               n_test_background = sum(test$presence == 0), auc = auc)
  }
  blocks <- sort(unique(block))
  workers <- min(length(blocks), cfg$model$fold_workers)
  rows <- if (workers > 1) parallel::mclapply(blocks, one, mc.cores = workers) else lapply(blocks, one)
  do.call(rbind, rows)
}

#' @describeIn model_options Choose the regularisation multiplier and
#'   feature classes for a taxon by spatial-block AUC, over the grid in
#'   `model$tune`. A feature class is offered only from Maxent's own minimum
#'   number of presences. Among settings within 0.005 of the best mean AUC,
#'   the strongest regularisation, then the fewest classes, is taken.
#' @return List: `features`, `regmult`, `table` (the grid with its AUC).
#'   `NULL` when blocks cannot be made.
tune_sdm <- function(data, variables, cfg, seed) {
  if (is.null(spatial_blocks(data, seed))) return(NULL)
  n <- sum(data$presence == 1)
  allowed <- c(l = 0, q = 10, h = 15, p = 80)
  offered <- Filter(function(f) all(n >= allowed[strsplit(f, "")[[1]]]), unlist(cfg$model$tune$features))
  if (!length(offered)) offered <- "l"
  grid <- expand.grid(features = offered, regmult = unlist(cfg$model$tune$regmult),
                      stringsAsFactors = FALSE)
  grid$auc <- vapply(seq_len(nrow(grid)), function(i) {
    blocks <- spatial_block_auc(data, variables, cfg, seed, grid$features[i], grid$regmult[i])
    mean(blocks$auc, na.rm = TRUE)
  }, numeric(1))
  grid$auc[is.nan(grid$auc)] <- NA_real_
  if (all(is.na(grid$auc))) return(NULL)
  near <- grid[!is.na(grid$auc) & grid$auc >= max(grid$auc, na.rm = TRUE) - 0.005, ]
  best <- near[order(-near$regmult, nchar(near$features)), ][1, ]
  list(features = best$features, regmult = best$regmult, table = grid)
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
