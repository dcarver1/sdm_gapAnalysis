# Wiring only: every step is a function in R/.
#
#   SDM_GAP_RUN=config/test_californica.yml Rscript -e 'targets::tar_make(occurrence_file)'
#       preprocessing only: builds and writes the occurrence table
#   targets::tar_make()
#       full run (the per-taxon stage is not implemented yet)

library(targets)

tar_source("R")
tar_option_set(
  seed = NULL,   # seeds are derived from cfg$seed and the concept id
  error = "null" # one taxon failing does not stop the others
)

run_file <- Sys.getenv("SDM_GAP_RUN", "config/default.yml")

list(
  # ---- configuration --------------------------------------------------
  tar_target(run_file_tracked, run_file, format = "file", error = "stop"),
  tar_target(default_file, "config/default.yml", format = "file", error = "stop"),
  tar_target(cfg, read_run_config(run_file_tracked, default_file), error = "stop"),
  tar_target(project_file, file.path("projects", cfg$project, "project.yml"),
             format = "file", error = "stop"),
  tar_target(project, {project_file; read_project(cfg$project)}, error = "stop"),
  tar_target(manifest_file, "manifest/inputs.csv", format = "file", error = "stop"),

  # ---- taxonomy -------------------------------------------------------
  tar_target(draft, {manifest_file; reference_draft(project)}, error = "stop"),
  tar_target(overrides_file, file.path(project$dir, project$taxonomy$overrides),
             format = "file", error = "stop"),
  tar_target(overrides, {overrides_file; read_overrides(project)}, error = "stop"),
  tar_target(taxonomy, build_taxonomy_index(draft, overrides), error = "stop"),
  tar_target(index, validate_taxonomy_index(taxonomy$index), error = "stop"),
  tar_target(native_range, {manifest_file; native_range_draft(project, index)}, error = "stop"),

  # ---- preprocessing: one occurrence table ----------------------------
  tar_target(src_gbif, {manifest_file; ingest_gbif(project$sources$gbif$input_id,
                                                  project$sources$gbif$living_specimen_type)},
             error = "stop"),
  tar_target(src_genesys, {manifest_file; ingest_genesys(project$sources$genesys$input_id)},
             error = "stop"),
  tar_target(src_grin, {manifest_file; ingest_grin(project$sources$grin$input_id)},
             error = "stop"),
  tar_target(records, combine_sources(src_gbif, src_genesys, src_grin), error = "stop"),
  tar_target(matched, match_taxonomy(records, index, cfg$occurrence$fuzzy_threshold),
             error = "stop"),
  tar_target(curation_log, curation_file(project), format = "file", error = "stop"),
  tar_target(reviewed_log, reviewed_file(project), format = "file", error = "stop"),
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
      flag_record_status() |>
      flag_coordinates(read_vector(project$layers$countries),
                       tests = unlist(cfg$occurrence$coordinate_tests),
                       uncertainty_bands_km = unlist(cfg$occurrence$uncertainty_bands_km)) |>
      flag_duplicates(priority = unlist(cfg$occurrence$duplicate_priority)) |>
      assign_fate(),
    error = "stop"
  ),
  tar_target(
    occurrence_file,
    write_occurrence_table(
      occurrence_table,
      reports = list(taxonomy_index = index,
                     record_counts = record_counts(occurrence_table, index),
                     native_range_draft = native_range,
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
  ),

  # ---- per-taxon run (not implemented yet) ----------------------------
  tar_target(concept_records,
             apply_rollup(occurrence_table, index, cfg$taxonomy$rollup)),
  tar_target(concepts, unique(index$concept_id[index$model & index$relationship == "accepted"])),
  tar_target(
    taxon_result,
    run_taxon(concepts, concept_records, occurrence_table, project, cfg),
    pattern = map(concepts),
    iteration = "list"
  ),

  # ---- run outputs ----------------------------------------------------
  tar_target(metrics, dplyr::bind_rows(lapply(taxon_result, `[[`, "metrics"))),
  tar_target(run_written, write_run(cfg$run_id, cfg, metrics,
                                    record_fates = NULL, failures = NULL))
)

# run_taxon() will compose, for one concept: apply_extent -> thin_points ->
# natural_area -> background_points -> model_data -> select_variables ->
# fit_sdm -> project_sdm -> assess_validity -> buffer_distribution ->
# choose_distribution -> gap_scores -> metrics_long -> write_taxon_outputs.
