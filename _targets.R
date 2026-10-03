# Wiring only: every step is a function in R/.
#
#   SDM_GAP_RUN=config/test_californica.yml Rscript -e 'targets::tar_make(occurrence_file)'
#       preprocessing only: builds and writes the occurrence table
#   SDM_GAP_RUN=config/test_californica.yml Rscript -e 'targets::tar_make()'
#       full run: occurrence table, then model and gap scores per taxon

library(targets)

tar_source("R")
# Seeds are derived from cfg$seed and the concept id, not from targets.
# run_taxon() catches its own errors, so one taxon failing does not stop the
# others; any other error stops the pipeline.
tar_option_set(seed = NULL)

run_file <- Sys.getenv("SDM_GAP_RUN", "config/default.yml")
# read once here to choose the shape of the pipeline: build the occurrence
# table from the sources, or read one already written
read_version <- read_run_config(run_file)$occurrence$read_version

config_targets <- list(
  # ---- configuration --------------------------------------------------
  tar_target(run_file_tracked, run_file, format = "file", error = "stop"),
  tar_target(default_file, "config/default.yml", format = "file", error = "stop"),
  tar_target(cfg, read_run_config(run_file_tracked, default_file), error = "stop"),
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
  tar_target(protected_file, {manifest_file; protected_area_raster(project)},
             format = "file", error = "stop"),
  tar_target(concepts, unique(index$concept_id[index$model & index$relationship == "accepted"]),
             error = "stop"),
  tar_target(
    taxon_result,
    {manifest_file; protected_file
     run_taxon(concepts, occurrence_table, index, project, cfg, protected_file)},
    pattern = map(concepts), iteration = "list", error = "stop"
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
    pattern = map(taxon_result), format = "file", error = "stop"
  )
)

c(config_targets, if (is.null(read_version)) build_targets else read_targets, run_targets)
