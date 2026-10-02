# Wiring only: every step is a function in R/.
# Sketch for review; it will not run until the functions are implemented.
#
#   targets::tar_make(occurrence_table)   # preprocessing only
#   targets::tar_make()                   # full run
#   SDM_GAP_RUN=config/published.yml      # choose the run config

library(targets)

tar_source("R")
tar_option_set(
  seed = NULL, # seeds are derived from cfg$seed and the concept id
  error = "null" # one taxon failing does not stop the others
)

run_file <- Sys.getenv("SDM_GAP_RUN", "config/default.yml")

list(
  # ---- configuration --------------------------------------------------
  tar_target(run_file_tracked, run_file, format = "file"),
  tar_target(cfg, read_run_config(run_file_tracked)),
  tar_target(project, read_project(cfg$project)),
  tar_target(manifest_file, "manifest/inputs.csv", format = "file"),
  tar_target(manifest_ok, manifest_verify(path = manifest_file)),

  # ---- taxonomy -------------------------------------------------------
  tar_target(draft, reference_draft(project)),
  tar_target(overrides, read_overrides(project)),
  tar_target(taxonomy, build_taxonomy_index(draft, overrides)),
  tar_target(index, validate_taxonomy_index(taxonomy$index)),

  # ---- preprocessing: one occurrence table ----------------------------
  tar_target(src_gbif, ingest_gbif(project$sources$gbif$input_id)),
  tar_target(src_genesys, ingest_genesys(project$sources$genesys$input_id)),
  tar_target(src_grin, ingest_grin(project$sources$grin$input_id)),
  tar_target(records, combine_sources(src_gbif, src_genesys, src_grin)),
  tar_target(matched, match_taxonomy(records, index)),
  tar_target(unmatched_names, report_unmatched_names(matched, index)),
  tar_target(empty_concepts, report_concepts_without_records(matched, index)),
  tar_target(
    occurrence_table,
    matched |>
      flag_record_status() |>
      flag_coordinates(land = project$layers$land,
                       countries = project$layers$countries) |>
      flag_duplicates() |>
      assign_fate()
  ),

  # ---- per-taxon run --------------------------------------------------
  tar_target(concept_records,
             apply_rollup(occurrence_table, index, cfg$taxonomy$rollup)),
  tar_target(concepts, index$concept_id[index$model & index$relationship == "accepted"]),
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

# run_taxon() composes, for one concept: apply_extent -> thin_points ->
# natural_area -> background_points -> model_data -> select_variables ->
# fit_sdm -> project_sdm -> assess_validity -> buffer_distribution ->
# choose_distribution -> gap_scores -> metrics_long -> write_taxon_outputs.
# It is one target per taxon to begin with; splitting it into several targets
# per taxon (so a scoring change does not refit the SDM) comes once the steps
# are stable.
