# Wiring only: every step is a function in R/.
#
#   SDM_GAP_RUN=config/test_californica.yml Rscript -e 'targets::tar_make(occurrence_file)'
#       preprocessing only: builds and writes the occurrence table
#   SDM_GAP_RUN=config/test_californica.yml Rscript -e 'targets::tar_make()'
#       full run: occurrence table, then model and gap scores per taxon

library(targets)

tar_source("R")
run_file <- Sys.getenv("SDM_GAP_RUN", "config/default.yml")
# read once here to shape the pipeline: how many taxa run at once, and whether
# the occurrence table is built from the sources or read as already written
cfg_now <- read_run_config(run_file)
read_version <- cfg_now$occurrence$read_version
# run_pipeline() may override, for one pass, how many taxa run at once and
# which taxa are run (large taxa are run fewer at a time)
workers_now <- as.integer(Sys.getenv("SDM_GAP_WORKERS", cfg_now$compute$taxon_workers))

# Seeds are derived from cfg$seed and the concept id, not from targets, so a
# taxon's result does not depend on which worker ran it or in what order.
# run_taxon() catches its own errors, so one taxon failing does not stop the
# others; any other error stops the pipeline. Only the per-taxon steps go to
# the parallel workers; everything else runs in the main process.
tar_option_set(
  seed = NULL,
  deployment = "main",
  controller = crew::crew_controller_local(workers = workers_now,
                                           seconds_idle = 60)
)

config_targets <- list(
  # ---- configuration --------------------------------------------------
  tar_target(run_file_tracked, run_config_files(run_file), format = "file", error = "stop"),
  tar_target(default_file, "config/default.yml", format = "file", error = "stop"),
  tar_target(cfg, read_run_config(run_file_tracked[1], default_file), error = "stop"),
  tar_target(project_file, file.path("projects", cfg$project, "project.yml"),
             format = "file", error = "stop"),
  tar_target(project, {project_file; read_project(cfg$project)}, error = "stop"),
  tar_target(manifest_file, "manifest/inputs.csv", format = "file", error = "stop")
)

# An existing occurrence table and the index it was built with.
read_targets <- list(
  tar_target(occurrence_file, occurrence_path(project, read_version), format = "file",
             error = "stop"),
  tar_target(occurrence_table, read_occurrence_table(occurrence_file), error = "stop"),
  tar_target(index, read_occurrence_index(occurrence_file), error = "stop")
)

build_targets <- list(
  # ---- taxonomy -------------------------------------------------------
  tar_target(draft, {manifest_file; reference_draft(project)}, error = "stop"),
  tar_target(overrides_file, file.path(project$dir, project$taxonomy$overrides),
             format = "file", error = "stop"),
  tar_target(overrides, {overrides_file; read_overrides(project)}, error = "stop"),
  tar_target(taxonomy, build_taxonomy_index(draft, overrides), error = "stop"),
  tar_target(index, validate_taxonomy_index(taxonomy$index), error = "stop"),
  tar_target(range_table, {manifest_file; expected_range(project, index)}, error = "stop",
             cue = tar_cue(mode = "always")),

  # ---- preprocessing: one occurrence table ----------------------------
  tar_target(src_gbif, {manifest_file
                        ingest_gbif(project$sources$gbif$input_id,
                                    project$record_rules$gbif_living_specimen_type)},
             error = "stop"),
  tar_target(src_genesys, {manifest_file; ingest_genesys(project$sources$genesys$input_id)},
             error = "stop"),
  tar_target(src_grin, {manifest_file; ingest_grin(project$sources$grin$input_id)},
             error = "stop"),
  tar_target(records, combine_sources(src_gbif, src_genesys, src_grin), error = "stop"),
  tar_target(matched, match_taxonomy(records, index, cfg$occurrence$fuzzy_threshold),
             error = "stop"),
  # the decision logs may not exist yet; their state is checked every run and
  # downstream steps rerun only when it changes
  tar_target(curation_log, file_state(curation_file(project)), cue = tar_cue(mode = "always"),
             error = "stop"),
  tar_target(reviewed_log, file_state(reviewed_file(project)), cue = tar_cue(mode = "always"),
             error = "stop"),
  tar_target(curated, {curation_log; reviewed_log
                       apply_curation(matched, read_curation(project), index,
                                      read_reviewed(project))},
             error = "stop"),
  tar_target(unmatched_names, report_unmatched_names(curated$records, index), error = "stop"),
  tar_target(empty_concepts, report_concepts_without_records(curated$records, index),
             error = "stop"),
  tar_target(
    occurrence_table,
    curated$records |>
      flag_record_status(project$record_rules) |>
      flag_coordinates(read_vector(project$layers$countries),
                       tests = unlist(cfg$occurrence$coordinate_tests),
                       uncertainty_bands_km = unlist(cfg$occurrence$uncertainty_bands_km)) |>
      flag_duplicates(project$record_rules) |>
      assign_fate(),
    error = "stop"
  ),
  tar_target(
    occurrence_file,
    write_occurrence_table(
      occurrence_table,
      reports = list(taxonomy_index = index,
                     record_counts = record_counts(occurrence_table, index),
                     expected_range = range_table,
                     unmatched_names = unmatched_names,
                     concepts_without_records = empty_concepts,
                     fate_summary = fate_summary(occurrence_table),
                     flag_summary = flag_summary(occurrence_table),
                     overrides_applied = taxonomy$applied,
                     overrides_stale = taxonomy$stale,
                     curation_applied = curated$applied,
                     curation_stale = curated$stale,
                     review_summary = review_summary(occurrence_table, index,
                                                     read_reviewed(project))),
      project = project,
      version = if (is.null(cfg$occurrence$version)) format(Sys.Date(), "%Y%m%d") else cfg$occurrence$version,
      provenance = list(
        taxonomy_reference = project$taxonomy$reference,
        run_config = run_file,
        input_ids = c(project$taxonomy$input_id, project$layers$countries)
      ),
      overwrite = isTRUE(cfg$occurrence$overwrite)
    ),
    format = "file", error = "stop"
  )
)

run_targets <- list(
  # ---- per-taxon run -------------------------------------------------
  # checksums of the layers the models use: a new download of something
  # else (an occurrence source, say) does not refit any taxon by itself
  tar_target(layer_state, {manifest_file; layer_checksums(project)}, error = "stop"),
  tar_target(protected_file, {layer_state; protected_area_raster(project)},
             format = "file", error = "stop"),
  tar_target(concepts, run_concepts(index, run_only(cfg)), error = "stop",
             cue = tar_cue(mode = "always")),
  tar_target(settings, run_settings(cfg), error = "stop"),
  # one taxon's records: a taxon is refitted only when these change
  tar_target(taxon_records,
             taxon_input(concepts, occurrence_table, index, settings$taxonomy$rollup,
                         identical(settings$model$background$method, "target_group")),
             pattern = map(concepts), iteration = "list", error = "stop"),
  tar_target(
    taxon_result,
    {layer_state; protected_file
     run_taxon(taxon_records, project, settings, protected_file)},
    pattern = map(taxon_records), iteration = "list", error = "stop", deployment = "worker"
  ),

  # ---- run outputs ----------------------------------------------------
  tar_target(run_metrics, write_run(cfg, project, taxon_result, occurrence_file),
             format = "file", error = "stop"),
  tar_target(report_template, c("reports/taxon.Rmd", "reports/report.css"), format = "file",
             error = "stop"),
  # a separate step, so changing the report does not refit any model
  tar_target(
    taxon_report,
    {report_template; run_metrics
     if (taxon_result$status == "ok") {
       render_taxon_report(cfg$run_id, taxon_result$concept_id, taxon_result$metrics$taxon[1])
     } else {
       file.path(run_dir(cfg$run_id), "failures.csv")
     }},
    pattern = map(taxon_result), format = "file", error = "stop", deployment = "worker"
  )
)

c(config_targets, if (is.null(read_version)) build_targets else read_targets, run_targets)
