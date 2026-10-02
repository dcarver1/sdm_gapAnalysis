#' Run folders
#'
#' Layout under the data root:
#'
#' ```
#' runs/<run_id>/
#'   run.yml                resolved config, as used
#'   provenance.yml         git commit, package versions, occurrence-table
#'                          version, taxonomy snapshot, manifest ids + checksums
#'   metrics.csv            long metrics table, all taxa
#'   record_fates.csv       run-level fates (outside_extent, thinned) per record
#'   failures.csv           taxa that errored, with the message
#'   taxa/<concept_id>/     rasters, natural area, model objects, report
#' ```
#' @name run_io
NULL

#' @describeIn run_io Write one taxon's outputs to a temporary folder and
#'   rename into place only when complete, so a folder is never part-written
#'   or mixed between runs.
write_taxon_outputs <- function(run_id, concept_id, outputs) {
  not_implemented()
}

#' @describeIn run_io Write the run-level files. Refuses to write into an
#'   existing run id whose config differs.
write_run <- function(run_id, cfg, metrics, record_fates, failures) {
  not_implemented()
}

#' @describeIn run_io Collect what identifies the inputs and code of a run.
run_provenance <- function(cfg, project) {
  not_implemented()
}
