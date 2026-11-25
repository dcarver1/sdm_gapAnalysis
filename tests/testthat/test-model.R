test_that("correlated predictors are dropped in order of importance", {
  set.seed(1)
  a <- rnorm(200); b <- rnorm(200)
  x <- data.frame(v1 = a, v2 = a + rnorm(200, sd = 0.1), v3 = b, v4 = b + rnorm(200, sd = 0.1),
                  v5 = rnorm(200), v6 = rnorm(200), v7 = a + rnorm(200, sd = 0.1))
  x$v8 <- x$v6 + rnorm(200, sd = 0.1)
  expect_equal(prune_correlated(x, 0.7, full = TRUE), c("v1", "v3", "v5", "v6"))
  # the published rule tests only the top five, so v6 and v8 are both kept
  expect_equal(prune_correlated(x, 0.7, full = FALSE), c("v1", "v3", "v5", "v6", "v8"))
})

test_that("a taxon's seed is fixed by the run seed and its id", {
  expect_equal(taxon_seed(1234, "vitis_californica"), taxon_seed(1234, "vitis_californica"))
  expect_false(taxon_seed(1234, "vitis_californica") == taxon_seed(1234, "vitis_arizonica"))
})

test_that("the model stage fits, projects and validates on a toy world", {
  w <- toy_world()
  cfg <- model_cfg()
  points <- terra::vect(w$presence, geom = c("longitude", "latitude"), crs = "EPSG:4326")
  area <- natural_area(points, w$ecoregions, "ECO_ID", terra::ext(0, 6, 0, 6))
  expect_equal(area$ECO_ID, 2)   # only the eastern ecoregion holds points

  whole <- natural_area(rbind(points, terra::vect(cbind(1, 1), crs = "EPSG:4326")),
                        w$ecoregions, "ECO_ID", terra::ext(0, 6, 0, 6))
  background <- background_points(whole, w$predictors, max_points = 800, seed = 1)
  expect_equal(nrow(background), 800)
  expect_equal(anyDuplicated(background), 0)   # distinct cells
  expect_equal(background, background_points(whole, w$predictors, max_points = 800, seed = 1))
  # a cell missing any predictor is never drawn, and a small area caps the count
  holed <- w$predictors
  holed[["wet"]][1:1800] <- NA
  some <- background_points(whole, holed, max_points = 10000, seed = 1)
  expect_equal(nrow(some), 1800)
  expect_true(all(some$latitude < 3))
  data <- model_data(w$presence, background, w$predictors)
  expect_equal(sum(data$presence), 120)

  fit <- fit_sdm(data, c("warm", "wet"), cfg, seed = 7)
  expect_equal(nrow(fit$evaluation), 10)
  expect_true(all(fit$evaluation$n_test_presence == 12))   # 120 presences, 10 folds, stratified
  small <- fit_sdm(data[c(1:16, 200:700), ], c("warm", "wet"), cfg, seed = 7)
  expect_true(all(small$evaluation$n_test_presence %in% 2:3))  # 16 presences, 6 folds
  expect_gt(mean(fit$evaluation$auc_test), 0.8)
  expect_equal(fit_sdm(data, c("warm", "wet"), cfg, seed = 7)$evaluation, fit$evaluation)
  expect_null(fit_sdm(data[c(1:5, 200:400), ], c("warm", "wet"), cfg, seed = 7))

  dir <- withr::local_tempdir()
  projection <- project_sdm(fit, w$predictors, whole, dir)
  distribution <- terra::rast(projection$files[["distribution"]])
  expect_setequal(stats::na.omit(unique(terra::values(distribution))[, 1]), 1)
  suitable <- terra::as.data.frame(distribution, xy = TRUE)
  expect_gt(mean(suitable$x), 4)   # the distribution sits in the warm east
  validity <- assess_validity(fit$evaluation, projection$asd15, cfg)
  expect_true(validity$valid)
  expect_false(assess_validity(transform(fit$evaluation, auc_test = 0.6), 0, cfg)$valid)
  expect_match(assess_validity(fit$evaluation, 40, cfg)$reason, "ASD15")

  # gap scores from GapAnalysis on the same toy world
  protected <- terra::ifel(terra::init(distribution, "y") > 3, 1, NA)
  gap <- gap_scores("Toy taxon", rbind(w$presence, data.frame(longitude = NA, latitude = NA, type = "H")),
                    w$presence, distribution, w$ecoregions, protected, cfg)
  m <- gap_metrics(gap)
  value <- function(metric) m$value[m$metric == metric]
  expect_equal(value("SRSex"), 4 / 117 * 100)   # the record without coordinates counts
  expect_true(all(m$value[m$metric %in% c("GRSex", "ERSex", "SRSin", "GRSin", "ERSin")] >= 0 &
                    m$value[m$metric %in% c("GRSex", "ERSex", "SRSin", "GRSin", "ERSin")] <= 100))
  expect_equal(value("FCSc_mean"), mean(c(value("FCSex"), value("FCSin"))))
  expect_true(m$class[m$metric == "FCSc_mean"] %in% c("UP", "HP", "MP", "LP"))

  # the map layers agree with what GapAnalysis counted
  pts <- cbind(record_id = paste0("r", seq_len(nrow(w$presence))), w$presence)
  eco_named <- w$ecoregions
  eco_named$ECO_NAME <- c("West", "East")
  write_gap_layers(dir, gap, pts, distribution, eco_named, protected, "ECO_ID")
  eco <- terra::vect(file.path(dir, "ecoregions.gpkg"))
  expect_equal(nrow(eco), value("ecoregions_in_distribution"))
  expect_equal(sum(!eco$ex_situ_gap), value("ecoregions_in_g_buffer"))
  expect_equal(sum(!eco$in_situ_gap), value("ecoregions_protected"))
  mp <- utils::read.csv(file.path(dir, "model_points.csv"))
  expect_equal(sum(mp$in_distribution), value("points_in_distribution"))
  expect_equal(sum(mp$in_distribution & mp$protected), value("points_protected"))
  expect_true(all(mp$in_g_buffer[mp$type == "G"]))

  buffer <- terra::rast(buffer_distribution(points[1:3], whole, w$predictors[[1]], 50,
                                            file.path(dir, "buffer.tif")))
  expect_gt(terra::global(buffer, "sum", na.rm = TRUE)[[1]], 0)
})

test_that("records are collected per concept, with roll-up and run fates", {
  index <- test_index()
  occ <- data.frame(
    record_id = paste0("r", 1:5),
    concept_id = c("vitis_aestivalis", "vitis_aestivalis_var_bicolor", "vitis_aestivalis",
                   "vitis_aestivalis", "vitis_californica"),
    type = "H", fate = c("kept", "kept", "no_coordinates", "kept", "kept"),
    longitude = c(1, 2, NA, 50, 1), latitude = c(1, 2, NA, 1, 1)
  )
  expect_equal(concept_records(occ, index, "vitis_aestivalis")$record_id, c("r1", "r3", "r4"))
  rolled <- concept_records(occ, index, "vitis_aestivalis", rollup = "vitis_aestivalis")
  expect_equal(rolled$direct, c(TRUE, FALSE, TRUE, TRUE))
  fates <- run_fates(record_sets(rolled), terra::ext(0, 10, 0, 10), list(enabled = FALSE), 1)
  expect_equal(fates$run_fate, c("model", "model", "not_spatial", "outside_region"))
  expect_equal(fates$counted, rep(TRUE, 4))
})

test_that("two runs compare by taxon and metric", {
  a <- data.frame(concept_id = "c", taxon = "T", metric = c("FCSc_mean", "GRSex"), method = "sdm",
                  value = c(20, 10), class = c("UP", NA))
  b <- transform(a, value = c(30, 10), class = c("HP", NA))
  cmp <- compare_runs(a, b)
  expect_equal(cmp$difference, c(10, 0))
  expect_equal(cmp$class_changed, c(TRUE, FALSE))
})
