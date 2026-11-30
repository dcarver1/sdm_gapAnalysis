#' Run folders
#'
#' Layout under the data root:
#'
#' ```
#' runs/<run_id>/
#'   run.yml                resolved config, as used
#'   provenance.yml         code commit, occurrence table, inputs + checksums
#'   metrics.csv            long metrics table, all taxa
#'   record_fates.csv       how each record of each taxon was used
#'   failures.csv           taxa that errored, with the message
#'   taxa/<concept_id>/     rasters, natural area, evaluation, gap layers
#' ```
#' @name run_io
NULL

run_dir <- function(run_id) file.path(data_root(), "runs", run_id)

#' @describeIn run_io The concepts a run models: every modelled, accepted
#'   concept of the index, or only those named in `taxonomy$only`.
run_concepts <- function(index, only = NULL) {
  concepts <- unique(index$concept_id[index$model & index$relationship == "accepted"])
  only <- unlist(only)
  if (is.null(only)) return(concepts)
  if (length(setdiff(only, concepts))) {
    stop("taxonomy$only names concepts the index does not model: ",
         paste(setdiff(only, concepts), collapse = ", "), call. = FALSE)
  }
  concepts[concepts %in% only]
}

#' @describeIn run_io The taxa of this pass: `SDM_GAP_ONLY` (set by
#'   `run_pipeline()` for a tiered run), else `taxonomy$only`.
run_only <- function(cfg) {
  env <- Sys.getenv("SDM_GAP_ONLY", "")
  if (nzchar(env)) strsplit(env, ",", fixed = TRUE)[[1]] else cfg$taxonomy$only
}

#' @describeIn run_io One taxon's inputs: its name and its records (with
#'   roll-up applied). The pipeline builds one per taxon, so a taxon is rerun
#'   only when its own records change.
taxon_input <- function(concept_id, occurrence, index, rollup = FALSE, target_group = FALSE) {
  input <- list(
    concept_id = concept_id,
    taxon = index$concept_name[match(concept_id, index$concept_id)],
    records = concept_records(occurrence, index, concept_id, rollup)
  )
  # for a target-group background: the usable points of every taxon
  if (isTRUE(target_group)) {
    input$target <- occurrence[occurrence$fate %in% "kept", c("longitude", "latitude")]
  }
  input
}

#' @describeIn run_io The settings a taxon's result depends on: the run
#'   config without what only decides how the run is carried out (workers,
#'   which taxa), so that changing those refits nothing.
run_settings <- function(cfg) {
  cfg$compute <- NULL
  cfg$taxonomy$only <- NULL
  cfg
}

#' @describeIn run_io Model and score one taxon, writing its folder.
#'
#' The folder is built in a staging directory and renamed into place only
#' when complete, so it is never part-written or mixed between runs. An error
#' is caught and returned, so one taxon failing does not stop the others.
#'
#' @param input From `taxon_input()`.
#' @param project Project list.
#' @param cfg Run config.
#' @param protected_file Path from `protected_area_raster()`.
#' @return List: `concept_id`, `status` (`ok` | `error`), `message`,
#'   `metrics` (`schema_metrics` rows), `record_fates`, `seconds`.
run_taxon <- function(input, project, cfg, protected_file) {
  concept_id <- input$concept_id
  started <- Sys.time()
  dir <- file.path(run_dir(cfg$run_id), "taxa", concept_id)
  staging <- paste0(dir, ".writing")
  unlink(staging, recursive = TRUE)
  dir.create(staging, recursive = TRUE)
  result <- tryCatch(
    run_taxon_steps(concept_id, input$taxon, input$records, project, cfg, protected_file, staging,
                    input$target),
    error = function(e) list(status = "error", message = conditionMessage(e))
  )
  seconds <- round(as.numeric(difftime(Sys.time(), started, units = "secs")))
  if (result$status == "error") {
    # no earlier result may stand beside this run's failure
    unlink(c(staging, dir), recursive = TRUE)
    return(list(concept_id = concept_id, status = "error", message = result$message,
                metrics = NULL, record_fates = NULL, seconds = seconds))
  }
  unlink(dir, recursive = TRUE)
  file.rename(staging, dir)
  result$concept_id <- concept_id
  result$seconds <- seconds
  result
}

run_taxon_steps <- function(concept_id, taxon, records, project, cfg, protected_file, dir,
                            target = NULL) {
  tempdir(check = TRUE)   # terra writes large intermediates here
  seed <- taxon_seed(cfg$seed, concept_id)
  predictors <- terra::rast(input_path(project$layers$predictors))
  ecoregions <- read_vector(project$layers$ecoregions)
  protected <- terra::rast(protected_file)
  extent <- project_extent(project)
  id_column <- cfg$gap$ecoregion_id

  records <- run_fates(record_sets(records), extent, cfg$model$thin, seed)
  counted <- records[records$counted, ]
  points <- records[records$run_fate == "model", ]
  count_rows <- data.frame(
    metric = c("records_counted", "records_G", "records_H", "records_rolled_up",
               "model_points", "model_points_G", "model_points_H"),
    value = c(nrow(counted), sum(counted$type == "G"), sum(counted$type == "H"),
              sum(!counted$direct), nrow(points), sum(points$type == "G"),
              sum(points$type == "H")),
    class = NA_character_
  )
  finish <- function(method, rows, message = "") {
    metrics <- cbind(run_id = cfg$run_id, concept_id = concept_id, taxon = taxon,
                     method = method, rbind(count_rows, rows))
    readr::write_csv(metrics, file.path(dir, "metrics.csv"), na = "")
    fates <- data.frame(run_id = rep(cfg$run_id, nrow(records)),
                        records[c("record_id", "concept_id", "type", "fate")],
                        modelled_as = rep(concept_id, nrow(records)),
                        records[c("direct", "counted", "run_fate")])
    readr::write_csv(fates, file.path(dir, "record_fates.csv"), na = "")
    list(status = "ok", message = message, metrics = metrics, record_fates = fates)
  }
  if (!nrow(points)) {
    srs <- GapAnalysis::SRSex(taxon, as_gapanalysis_occurrences(counted, taxon))
    return(finish("none", data.frame(metric = "SRSex", value = srs$`SRS exsitu`,
                                     class = NA_character_),
                  "no points with usable coordinates in the region"))
  }

  point_vect <- terra::vect(points, geom = c("longitude", "latitude"), crs = "EPSG:4326")
  area <- natural_area(point_vect, ecoregions, id_column, extent, cfg$model$natural_area$min_points)
  terra::writeVector(area, file.path(dir, "natural_area.gpkg"), overwrite = TRUE)

  model_rows <- NULL
  method <- "buffer"
  reason <- "fewer model points than model$min_points"
  predictor_names <- setdiff(names(predictors), unlist(cfg$model$exclude_predictors))
  presences <- model_presences(points, predictors, area, cfg)
  replicates <- if (is.null(cfg$model$replicates)) 1L else as.integer(cfg$model$replicates)
  draw <- function(r) {
    model_data(presences, background_points(area, predictors, cfg$model$background_max,
                                            replicate_seed(seed, r), target), predictors)
  }
  data <- if (nrow(presences) >= cfg$model$min_points) draw(1L)
  # points in cells without predictor values drop out of the model data
  if (!is.null(data) && sum(data$presence == 1) < cfg$model$min_points) {
    reason <- "fewer points with predictor values than model$min_points"
    data <- NULL
  }
  if (!is.null(data)) {
    fitted <- fit_taxon(c(list(data), lapply(seq_len(replicates)[-1], draw)), predictor_names, cfg,
                        seed, block_seed(concept_id))
    selection <- fitted$selection
    tuned <- fitted$tuned
    fit <- fitted$fit
    spatial <- fitted$spatial
    projection <- project_sdm(fit, predictors, area, dir, cfg$model$fold_workers)
    validity <- assess_validity(fit$evaluation, projection$asd15, cfg, spatial)
    readr::write_csv(selection$table, file.path(dir, "variables.csv"))
    readr::write_csv(fit$evaluation, file.path(dir, "evaluation.csv"))
    readr::write_csv(validity, file.path(dir, "validity.csv"))
    if (!is.null(tuned)) readr::write_csv(tuned$table, file.path(dir, "tuning.csv"))
    model_rows <- data.frame(
      metric = c("presences_in_model", "background_points", "variables_selected", "folds",
                 "threshold", "mean_test_auc", "sd_test_auc", "asd15", "model_valid"),
      value = c(sum(data$presence == 1), sum(data$presence == 0), length(selection$variables),
                nrow(fit$evaluation), projection$threshold, validity$mean_test_auc,
                validity$sd_test_auc, validity$asd15, as.numeric(validity$valid)),
      class = NA_character_
    )
    if (!is.null(spatial)) {
      readr::write_csv(spatial, file.path(dir, "spatial_blocks.csv"))
      cells <- terra::cellFromXY(predictors, as.matrix(data[data$presence == 1, c("longitude", "latitude")]))
      model_rows <- rbind(model_rows, data.frame(
        metric = c("spatial_blocks", "spatial_auc_mean", "spatial_auc_min", "spatial_auc_sd",
                   "random_auc_mean", "threshold_fold_min", "threshold_fold_max",
                   "presence_cells", "regmult"),
        value = c(sum(!is.na(spatial$auc[spatial$partition == 1])), spatial_auc_mean(spatial),
                  suppressWarnings(min(spatial$auc, na.rm = TRUE)), stats::sd(spatial$auc, na.rm = TRUE),
                  mean(fit$evaluation$auc_test), min(fit$evaluation$threshold),
                  max(fit$evaluation$threshold), length(unique(cells)), fit$regmult),
        class = c(rep(NA_character_, 8), fit$features)
      ))
    }
    method <- "sdm"
    reason <- validity$reason
    if (!validity$valid && identical(cfg$model$validity$on_fail, "buffer")) {
      method <- "buffer"
      reason <- paste("model not valid:", validity$reason)
    }
  }
  distribution_file <- file.path(dir, "distribution.tif")
  is_empty <- function() {
    is.na(terra::global(terra::rast(distribution_file), "max", na.rm = TRUE)[[1]])
  }
  if (method == "sdm" && is_empty()) {
    method <- "buffer"
    reason <- "the model's distribution map was empty"
  }
  if (method == "buffer") {
    buffer_distribution(point_vect, area, predictors[[1]], cfg$model$buffer_km, distribution_file)
    if (is_empty()) stop("The buffer distribution is empty.", call. = FALSE)
  }
  distribution <- terra::rast(distribution_file)

  gap <- gap_scores(taxon, counted, points, distribution, ecoregions, protected, cfg)
  if (!is.character(gap$g_buffer$data)) {
    terra::writeVector(gap$g_buffer$data, file.path(dir, "g_buffer.gpkg"), overwrite = TRUE)
  }
  terra::writeRaster(gap$grs_ex$gGaps, file.path(dir, "grs_ex_gaps.tif"), overwrite = TRUE,
                     gdal = "COMPRESS=DEFLATE")
  terra::writeRaster(gap$grs_in$protectAreaMask, file.path(dir, "protected_in_distribution.tif"),
                     overwrite = TRUE, gdal = "COMPRESS=DEFLATE")
  write_gap_layers(dir, gap, points, distribution, ecoregions, protected, id_column)
  finish(method, rbind(model_rows, data.frame(metric = "method_reason", value = NA_real_, class = reason),
                       gap_metrics(gap)), reason)
}

#' @describeIn run_io Collect what identifies the inputs and code of a run.
run_provenance <- function(cfg, project, occurrence_file) {
  manifest <- read_manifest()
  inputs <- manifest[manifest$input_id %in% unlist(project$layers), ]
  list(
    run_id = cfg$run_id, project = project$name,
    created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    code = code_state(),
    occurrence_table = occurrence_file,
    occurrence_sha256 = digest::digest(occurrence_file, algo = "sha256", file = TRUE),
    layers = lapply(seq_len(nrow(inputs)), function(i) {
      as.list(inputs[i, c("input_id", "sha256", "version")])
    }),
    packages = package_versions()
  )
}

#' @describeIn run_io Write the run-level files from the per-taxon results.
#' @param results List of `run_taxon()` results.
#' @return Path of the run's metrics table.
write_run <- function(cfg, project, results, occurrence_file) {
  dir <- run_dir(cfg$run_id)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ok <- vapply(results, function(r) identical(r$status, "ok"), logical(1))
  bind <- function(name) do.call(rbind, lapply(results[ok], `[[`, name))
  metrics <- bind("metrics")
  if (!is.null(metrics)) validate_schema(metrics, schema_metrics, "metrics table")
  readr::write_csv(if (is.null(metrics)) data.frame() else metrics, file.path(dir, "metrics.csv"), na = "")
  fates <- bind("record_fates")
  readr::write_csv(if (is.null(fates)) data.frame() else fates, file.path(dir, "record_fates.csv"), na = "")
  readr::write_csv(data.frame(
    concept_id = vapply(results[!ok], function(r) r$concept_id, character(1)),
    message = vapply(results[!ok], function(r) r$message, character(1))
  ), file.path(dir, "failures.csv"))
  readr::write_csv(data.frame(
    concept_id = vapply(results, function(r) r$concept_id, character(1)),
    status = vapply(results, function(r) r$status, character(1)),
    seconds = vapply(results, function(r) as.numeric(r$seconds), numeric(1))
  ), file.path(dir, "timing.csv"))
  # folders of taxa this run did not produce (dropped from scope, or failed)
  # would otherwise sit beside its results
  kept <- vapply(results[ok], function(r) r$concept_id, character(1))
  folders <- list.dirs(file.path(dir, "taxa"), recursive = FALSE)
  unlink(folders[!basename(folders) %in% kept], recursive = TRUE)
  yaml::write_yaml(cfg, file.path(dir, "run.yml"))
  yaml::write_yaml(run_provenance(cfg, project, occurrence_file), file.path(dir, "provenance.yml"))
  file.path(dir, "metrics.csv")
}

#' The state of the code a result was produced with
#'
#' The commit, and whether the code that runs (`R/`, `_targets.R`, `config/`,
#' `reports/`, `apps/`) differs from it.
#' @return List: `commit`, `modified` (logical), `modified_files`.
code_state <- function() {
  git <- function(...) {
    tryCatch(suppressWarnings(system2("git", c(...), stdout = TRUE, stderr = FALSE)),
             error = function(e) character(0))
  }
  commit <- git("rev-parse", "HEAD")
  changed <- git("status", "--porcelain", "--", "R", "_targets.R", "config", "reports", "apps")
  list(commit = if (length(commit)) commit else NA_character_,
       modified = length(changed) > 0,
       modified_files = trimws(substring(changed, 4)))
}

#' Versions of the packages that shape the results
package_versions <- function() {
  packages <- c("GapAnalysis", "terra", "sf", "maxnet", "glmnet", "VSURF", "randomForest",
                "pROC", "spThin", "CoordinateCleaner", "rgbif", "genesysr", "targets")
  as.list(vapply(packages, function(p) {
    tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  }, character(1)))
}
