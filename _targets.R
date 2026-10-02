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
  tar_target(range_table, {manifest_file; expected_range(project, index)}, error = "stop",
             cue = tar_cue(mode = "always")),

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
  ),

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
             format = "file", error = "stop")
)
