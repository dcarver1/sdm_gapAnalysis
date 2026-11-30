# The optional modelling steps: each off by default, each doing what it says.

options_data <- function() {
  w <- toy_world()
  area <- natural_area(terra::vect(w$presence, geom = c("longitude", "latitude"), crs = "EPSG:4326"),
                       w$ecoregions, "ECO_ID", terra::ext(0, 6, 0, 6))
  background <- background_points(area, w$predictors, max_points = 600, seed = 1)
  list(world = w, area = area, data = model_data(w$presence, background, w$predictors))
}

test_that("feature classes follow the rule asked for", {
  expect_equal(sdm_features(10), "lp")
  expect_equal(sdm_features(13), "lqph")
  expect_equal(vapply(c(9, 10, 15, 80), sdm_features, "", rule = "maxent"), c("l", "lq", "lqh", "lqph"))
})

test_that("presences can be limited to one per cell and to the natural area", {
  o <- options_data()
  points <- rbind(o$world$presence[1:3, ], o$world$presence[1, ],
                  data.frame(longitude = 1, latitude = 1, type = "H"))
  cfg <- model_cfg()
  expect_equal(nrow(model_presences(points, o$world$predictors, o$area, cfg)), 5)
  cfg$model$one_per_cell <- TRUE
  expect_equal(nrow(model_presences(points, o$world$predictors, o$area, cfg)), 4)
  cfg$model$natural_area$min_points <- 3
  expect_equal(nrow(model_presences(points, o$world$predictors, o$area, cfg)), 3)   # the western point is outside
})

test_that("an ecoregion joins the natural area only with enough points", {
  w <- toy_world()
  points <- terra::vect(rbind(w$presence[c("longitude", "latitude")], data.frame(longitude = 1, latitude = 1)),
                        geom = c("longitude", "latitude"), crs = "EPSG:4326")
  expect_equal(nrow(natural_area(points, w$ecoregions, "ECO_ID", terra::ext(0, 6, 0, 6))), 2)
  expect_equal(nrow(natural_area(points, w$ecoregions, "ECO_ID", terra::ext(0, 6, 0, 6), 3)), 1)
  one <- points[nrow(points), ]
  expect_equal(nrow(natural_area(one, w$ecoregions, "ECO_ID", terra::ext(0, 6, 0, 6), 3)), 1)   # fallback
})

test_that("spatial blocks hold out places together and give an AUC per block", {
  o <- options_data()
  block <- spatial_blocks(o$data, 1)
  expect_equal(sort(unique(block)), 1:5)
  place <- paste(o$data$longitude, o$data$latitude)
  expect_true(all(tapply(block, place, function(b) length(unique(b))) == 1))
  auc <- spatial_block_auc(o$data, c("warm", "wet"), model_cfg(), 1, "lq")
  expect_equal(nrow(auc), 5)
  expect_true(all(auc$auc > 0.5, na.rm = TRUE))
  cfg <- model_cfg()
  cfg$model$spatial_blocks$partitions <- 3
  three <- spatial_block_auc(o$data, c("warm", "wet"), cfg, 1, "lq")
  expect_equal(as.vector(table(three$partition)), c(5, 5, 5))
  expect_equal(three$auc[three$partition == 1], auc$auc)
  expect_equal(spatial_auc_mean(three), mean(tapply(three$auc, three$partition, mean)))
  expect_equal(block_seed("vitis_a"), block_seed("vitis_a"))
  expect_null(spatial_blocks(o$data[c(1:3, 200:300), ], 1))
})

test_that("tuning picks from the grid, and only feature classes the data allow", {
  o <- options_data()
  cfg <- model_cfg()
  cfg$model$tune <- list(regmult = list(1, 4), features = list("l", "lq", "lqph"))
  t <- tune_sdm(o$data, c("warm", "wet"), cfg, 1)
  expect_equal(nrow(t$table), 6)
  expect_true(t$regmult %in% c(1, 4))
  small <- suppressWarnings(tune_sdm(o$data[c(1:12, 200:500), ], c("warm", "wet"), cfg, 1))
  expect_setequal(small$table$features, c("l", "lq"))   # 12 presences: no product features
})

test_that("a fixed predictor set, a cap, and a full-model threshold are honoured", {
  o <- options_data()
  cfg <- model_cfg()
  cfg$model$corr_pruning <- list(threshold = 0.7, full = FALSE)
  cfg$model$variable_selection <- list(method = "fixed", fixed = list("wet", "warm", "warm_copy"))
  s <- select_variables(o$data, names(o$world$predictors), cfg, 1)
  expect_equal(s$variables, c("wet", "warm"))   # warm_copy is correlated with warm
  expect_equal(cap_predictors(c("a", "b", "c", "d"), data.frame(presence = rep(1, 30)),
                              list(model = list(presences_per_predictor = 10))), c("a", "b", "c"))
  expect_equal(cap_predictors(c("a", "b", "c"), data.frame(presence = rep(1, 9)),
                              list(model = list(presences_per_predictor = 10))), c("a", "b"))
  cfg$model$threshold <- "full_model"
  fit <- fit_sdm(o$data, c("warm", "wet"), cfg, 7)
  expect_true(fit$full$threshold > 0 && fit$full$threshold < 1)
  dir <- withr::local_tempdir()
  p <- project_sdm(fit, o$world$predictors, o$area, dir)
  expect_equal(p$threshold, fit$full$threshold)
  expect_true(file.exists(file.path(dir, "sdm_full.tif")))
  cfg$model$threshold <- NULL
  expect_null(fit_sdm(o$data, c("warm", "wet"), cfg, 7)$full)
})

test_that("feature classes can be stated for every taxon", {
  expect_equal(sdm_features(10, "lq"), "lq")
  expect_equal(sdm_features(500, "lq"), "lq")
  expect_error(sdm_features(10, "simple"), "feature classes")
})

test_that("replicates draw their own background and folds, and share the predictors", {
  o <- options_data()
  cfg <- model_cfg()
  cfg$model$spatial_cv <- TRUE
  cfg$model$variable_selection <- list(method = "fixed", fixed = list("warm", "wet"))
  cfg$model$corr_pruning <- list(threshold = 0.7)
  data <- lapply(1:3, function(r) {
    model_data(o$world$presence, background_points(o$area, o$world$predictors, 600, replicate_seed(1, r)),
               o$world$predictors)
  })
  one <- fit_taxon(data[1], names(o$world$predictors), cfg, 1, 5)
  expect_equal(one$fit$evaluation, fit_sdm(data[[1]], c("warm", "wet"), cfg, 1)$evaluation)
  expect_false("replicate" %in% names(one$fit$evaluation))
  three <- fit_taxon(data, names(o$world$predictors), cfg, 1, 5)
  expect_length(three$fit$models, 30)
  expect_equal(as.vector(table(three$fit$evaluation$replicate)), c(10, 10, 10))
  expect_equal(three$fit$evaluation[1:10, -1], one$fit$evaluation)
  expect_equal(nrow(three$spatial), 5)
  expect_true(all(three$spatial$auc > 0.5))
  dir <- withr::local_tempdir()
  p <- project_sdm(three$fit, o$world$predictors, o$area, dir)
  expect_equal(p$threshold, mean(three$fit$evaluation$threshold))
  cfg$model$threshold <- "full_model"
  expect_error(fit_taxon(data, names(o$world$predictors), cfg, 1, 5), "replicates")
})

test_that("an ensemble of small models weights pairs by held-out skill and projects", {
  o <- options_data()
  cfg <- model_cfg()
  cfg$model$small_models <- list(enabled = TRUE, features = "lq", inner_folds = 3)
  set.seed(3)
  o$data$noise <- runif(nrow(o$data))
  small <- fit_model(o$data, c("warm", "wet", "noise"), "lqph", 1, cfg)
  expect_s3_class(small$model, "small_models")
  expect_equal(small$features, "lq")
  expect_equal(sum(small$model$weights), 1)
  expect_equal(small$model$pairs_offered, 3)
  with_warm <- vapply(small$model$pairs, function(p) "warm" %in% p, logical(1))
  expect_gt(min(small$model$weights[with_warm]), max(c(0, small$model$weights[!with_warm])))
  p <- stats::predict(small$model, o$data, type = "logistic")
  expect_true(all(p >= 0 & p <= 1))
  expect_gt(mean(p[o$data$presence == 1]), mean(p[o$data$presence == 0]))
  expect_equal(fit_model(o$data, c("warm", "wet", "noise"), "lqph", 1, cfg)$model$weights,
               small$model$weights)   # the inner folds do not use the session's random numbers
  fit <- fit_sdm(o$data, c("warm", "wet"), cfg, 7)
  dir <- withr::local_tempdir()
  projection <- project_sdm(fit, o$world$predictors, o$area, dir, workers = 2)
  expect_true(file.exists(projection$files[["distribution"]]))
  expect_equal(nrow(spatial_block_auc(o$data, c("warm", "wet"), cfg, 1, "lq")), 5)
})

test_that("a target-group background follows where records are", {
  o <- options_data()
  target <- data.frame(longitude = runif(300, 5, 5.9), latitude = runif(300, 0.2, 5.8))
  plain <- background_points(o$area, o$world$predictors, 300, seed = 1)
  biased <- background_points(o$area, o$world$predictors, 300, seed = 1, target = target)
  expect_gt(mean(biased$longitude), mean(plain$longitude) + 0.3)
  expect_equal(nrow(biased), 300)
})

test_that("validity can be judged on the spatial blocks", {
  cfg <- model_cfg()
  evaluation <- data.frame(auc_test = c(0.95, 0.96, 0.97))
  spatial <- data.frame(auc = c(0.6, 0.65, NA))
  expect_true(assess_validity(evaluation, 0, cfg, spatial)$valid)
  cfg$model$validity$basis <- "spatial"
  v <- assess_validity(evaluation, 0, cfg, spatial)
  expect_false(v$valid)
  expect_equal(v$mean_test_auc, 0.625)
})

test_that("a remembered checksum is reused until the file changes", {
  root <- withr::local_tempdir()
  withr::local_envvar(SDM_GAP_DATA_ROOT = root)
  file <- file.path(root, "a.txt")
  writeLines("one", file)
  first <- file_sha256(file)
  expect_equal(file_sha256(file), first)
  expect_equal(nrow(utils::read.csv(file.path(root, ".checksums.csv"))), 1)
  writeLines("two, and longer", file)
  expect_false(file_sha256(file) == first)
})

test_that("fork_lapply recomputes what a dead worker lost", {
  parent <- Sys.getpid()
  f <- function(i) {
    if (i == 2 && Sys.getpid() != parent) tools::pskill(Sys.getpid(), tools::SIGKILL)
    i * 10
  }
  expect_equal(fork_lapply(1:4, f, workers = 2), list(10, 20, 30, 40))
  expect_true(dir.exists(tempdir()))
})
