# End-to-end runs of one taxon on the toy world, through the failure paths the
# test species does not exercise.

repo <- normalizePath(test_path("..", ".."))

toy_run <- function(env = parent.frame()) {
  cfg <- utils::modifyList(read_run_config(file.path(repo, "config", "test_californica.yml"),
                                           file.path(repo, "config", "default.yml")),
                           list(run_id = "toy", model = list(fold_workers = 1,
                                                             variable_selection = list(workers = 1))))
  root <- withr::local_tempdir(.local_envir = env)
  withr::local_envvar(SDM_GAP_DATA_ROOT = root, .local_envir = env)
  withr::local_dir(root, .local_envir = env)
  dir.create("manifest")
  writeLines(paste(names(schema_manifest), collapse = ","), "manifest/inputs.csv")
  dir.create("inputs")
  w <- toy_world()
  # a coastal strip with no predictor values
  predictors <- w$predictors
  predictors[terra::cellFromXY(predictors, cbind(5.95, 0.05))] <- NA
  terra::writeRaster(predictors, "inputs/predictors.tif")
  eco <- w$ecoregions
  eco$ECO_NAME <- c("West", "East")
  terra::writeVector(eco, "inputs/ecoregions.gpkg")
  terra::writeVector(square(4, 6, 0, 6, "PA"), "inputs/protected.gpkg")
  for (id in c("predictors", "ecoregions", "protected")) {
    ext <- if (id == "predictors") ".tif" else ".gpkg"
    manifest_add(file.path("inputs", paste0(id, ext)), id, "raster", "toy")
  }
  project <- list(name = "toy", dir = root, region = list(extent = c(0, 6, 0, 6)),
                  layers = list(predictors = "predictors", ecoregions = "ecoregions",
                                protected_areas = "protected"))
  list(cfg = cfg, project = project, protected = protected_area_raster(project), world = w)
}

run_one <- function(occ, project, cfg, protected) {
  run_taxon(taxon_input("vitis_californica", occ, test_index()), project, cfg, protected)
}

toy_occurrence <- function(xy, type = "H", concept = "vitis_californica") {
  n <- nrow(xy)
  data.frame(record_id = sprintf("gbif:%d", seq_len(n)), concept_id = rep(concept, n),
             type = rep(type, length.out = n), fate = rep("kept", n),
             longitude = xy[, 1], latitude = xy[, 2], verbatim_name = rep("Vitis californica", n),
             year = rep(NA_integer_, n), locality = rep(NA_character_, n))
}

test_that("a taxon with no records scores SRSex 0 and its report renders", {
  t <- toy_run()
  occ <- toy_occurrence(cbind(numeric(0), numeric(0)))
  r <- run_one(occ, t$project, t$cfg, t$protected)
  expect_equal(r$status, "ok")
  expect_equal(r$metrics$method[1], "none")
  expect_equal(r$metrics$value[r$metrics$metric == "SRSex"], 0)
  expect_equal(nrow(r$record_fates), 0)
  write.csv(occ, "occurrence.csv", row.names = FALSE)
  write_run(t$cfg, t$project, list(r), normalizePath("occurrence.csv"))
  skip_if_not(rmarkdown::pandoc_available())
  expect_true(file.exists(render_taxon_report("toy", "vitis_californica", "Vitis californica",
                                              file.path(repo, "reports", "taxon.Rmd"))))
})

test_that("fewer than 8 points, or 8 with one off the predictor grid, use the buffer method", {
  t <- toy_run()
  five <- toy_occurrence(cbind(c(4, 4.5, 5, 5.5, 4.2), c(1, 2, 3, 4, 5)), type = c("G", "H"))
  r <- run_one(five, t$project, t$cfg, t$protected)
  expect_equal(r$status, "ok")
  expect_equal(r$metrics$method[1], "buffer")
  expect_true(all(c("GRSex", "FCSc_mean") %in% r$metrics$metric))

  eight <- toy_occurrence(cbind(c(4, 4.5, 5, 5.5, 4.2, 4.8, 5.2, 5.95),
                                c(1, 2, 3, 4, 5, 1.5, 2.5, 0.05)))
  r <- run_one(eight, t$project, t$cfg, t$protected)
  expect_equal(r$status, "ok")
  expect_equal(r$metrics$method[1], "buffer")
  expect_match(r$message, "predictor values")
  expect_equal(r$metrics$value[r$metrics$metric == "GRSex"], 0)   # no germplasm
})

test_that("an invalid model falls back to the buffer when the run says so", {
  t <- toy_run()
  t$cfg$model$validity$auc_min <- 0.999
  t$cfg$model$validity$on_fail <- "buffer"
  occ <- toy_occurrence(as.matrix(t$world$presence[c("longitude", "latitude")]),
                        type = t$world$presence$type)
  r <- run_one(occ, t$project, t$cfg, t$protected)
  expect_equal(r$status, "ok")
  expect_equal(r$metrics$method[1], "buffer")
  expect_match(r$message, "model not valid")
  expect_true(file.exists(file.path(run_dir("toy"), "taxa", "vitis_californica", "evaluation.csv")))
  # its report renders without the model sections failing
  occ$fate <- "kept"
  write.csv(occ, "occurrence.csv", row.names = FALSE)
  write_run(t$cfg, t$project, list(r), normalizePath("occurrence.csv"))
  skip_if_not(rmarkdown::pandoc_available())
  expect_true(file.exists(render_taxon_report("toy", "vitis_californica", "Vitis californica",
                                              file.path(repo, "reports", "taxon.Rmd"))))
})

test_that("a failure, or a taxon dropped from a run, leaves no earlier results behind", {
  t <- toy_run()
  old <- file.path(run_dir("toy"), "taxa", c("vitis_californica", "vitis_dropped"))
  for (d in old) {
    dir.create(d, recursive = TRUE)
    writeLines("old", file.path(d, "metrics.csv"))
  }
  broken <- t$project
  broken$layers$ecoregions <- "not_registered"
  r <- run_one(toy_occurrence(cbind(4, 1)), broken, t$cfg, t$protected)
  expect_equal(r$status, "error")
  expect_false(dir.exists(old[1]))
  write.csv(toy_occurrence(cbind(4, 1)), "occurrence.csv", row.names = FALSE)
  write_run(t$cfg, t$project, list(r), "occurrence.csv")
  expect_false(dir.exists(old[2]))
  expect_equal(utils::read.csv(file.path(run_dir("toy"), "failures.csv"))$concept_id, "vitis_californica")
})

test_that("the ASD15 standard deviation is the sample SD", {
  folds <- terra::rast(nrows = 1, ncols = 1, nlyrs = 3, vals = c(0, 1, 2))
  expect_equal(terra::values(fold_sd(folds))[1], sd(0:2))
})

test_that("SRSin with no point in the distribution follows the run's choice", {
  w <- toy_world()
  west <- terra::ifel(terra::init(w$predictors[[1]], "x") < 2, 1, NA)
  cfg <- model_cfg()
  gap <- gap_scores("Toy", w$presence, w$presence, west, w$ecoregions, west, cfg)
  expect_true(is.nan(gap$srs_in$results$`SRS insitu`))
  expect_equal(gap$fcs_in$`FCS insitu`, mean(c(gap$grs_in$results$`GRS insitu`,
                                               gap$ers_in$results$`ERS insitu`)))
  cfg$gap$srs_in_without_points <- "zero"
  gap <- gap_scores("Toy", w$presence, w$presence, west, w$ecoregions, west, cfg)
  expect_equal(gap$srs_in$results$`SRS insitu`, 0)
  expect_equal(gap$fcs_in$`FCS insitu`, mean(c(0, gap$grs_in$results$`GRS insitu`,
                                               gap$ers_in$results$`ERS insitu`)))
})

test_that("curation: a stale reassignment keeps the removal; a restore cannot invent coordinates", {
  r <- match_taxonomy(test_records(rep("Vitis californica", 2)), test_index())
  r$latitude[2] <- NA
  log <- rbind(
    data.frame(record_id = "gbif:1", action = c("reassign", "remove"),
               concept_id = c("vitis_retired", NA), reason = "t", curator = "c",
               decision_date = "2026-10-02"),
    data.frame(record_id = "gbif:2", action = "restore", concept_id = NA, reason = "t",
               curator = "c", decision_date = "2026-10-02")
  )
  cur <- apply_curation(r, log, test_index())
  expect_equal(cur$stale$record_id, "gbif:1")
  q <- assign_fate(flag_duplicates(flag_coordinates(cur$records, square(-130, -110, 30, 45, "USA"),
                                                    tests = "seas")))
  expect_equal(q$fate, c("curator_removed", "no_coordinates"))
  fates <- run_fates(record_sets(transform(q, direct = TRUE)), terra::ext(-130, -110, 30, 45),
                     list(enabled = FALSE), 1)
  expect_equal(fates$run_fate, c("not_spatial", "not_spatial"))
})

test_that("a missing decision log is tracked as absent; tables round-trip", {
  expect_equal(file_state(tempfile()), "absent")
  root <- withr::local_tempdir()
  withr::local_envvar(SDM_GAP_DATA_ROOT = root)
  withr::local_dir(root)
  dir.create("manifest")
  writeLines(paste(names(schema_manifest), collapse = ","), "manifest/inputs.csv")
  q <- match_taxonomy(test_records("Vitis californica"), test_index()) |>
    flag_coordinates(square(-130, -110, 30, 45, "USA"), tests = "seas") |>
    flag_duplicates() |>
    assign_fate()
  path <- write_occurrence_table(q, list(taxonomy_index = test_index()), list(name = "p"), "v1")
  back <- read_occurrence_table(path)
  expect_equal(back$record_id, q$record_id)
  expect_equal(read_occurrence_index(path)$concept_id, test_index()$concept_id)
  expect_equal(occurrence_path(list(name = "p"), "v1"), path)
})

test_that("a project with choices left unmade is refused", {
  root <- withr::local_tempdir()
  dir.create(file.path(root, "projects", "_template"), recursive = TRUE)
  file.copy(file.path(repo, "projects", "_template", "project.yml"),
            file.path(root, "projects", "_template", "project.yml"))
  suppressMessages(create_project("new", root))
  expect_error(read_project("new", root), "record_rules.grin_wild_status")
  expect_true(file.exists(file.path(root, "projects", "new", "curation.csv")))
})

test_that("protected areas already rasterised on the predictor grid are used as they are", {
  t <- toy_run()
  terra::writeRaster(terra::rast(t$protected), "inputs/protected_grid.tif")
  manifest_add("inputs/protected_grid.tif", "protected_grid", "raster", "toy")
  project <- t$project
  project$layers$protected_areas <- "protected_grid"
  expect_equal(protected_area_raster(project), input_path("protected_grid"))
  terra::writeRaster(terra::aggregate(terra::rast(t$protected), 2), "inputs/protected_coarse.tif")
  manifest_add("inputs/protected_coarse.tif", "protected_coarse", "raster", "toy")
  project$layers$protected_areas <- "protected_coarse"
  expect_error(protected_area_raster(project))
})
