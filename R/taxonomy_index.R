#' Read a project's overrides
#' @return Data frame matching `schema_overrides`. Every row must have a
#'   reason, decider and date.
read_overrides <- function(project) {
  not_implemented()
}

#' Build the taxonomy index: draft plus overrides
#'
#' Actions: `add` a name the reference lacks; `reassign` a name to another
#' concept (lumping, project-defined concepts, hybrids); `exclude` a name;
#' `set_parent`; `set_model`. Overridden rows get `origin = "override"` and
#' keep the reference's original assignment visible in the applied-overrides
#' report.
#'
#' @param draft From `reference_draft()`.
#' @param overrides From `read_overrides()`.
#' @return List: `index` (`schema_taxonomy_index`), `applied` (one row per
#'   override with what it changed), `stale` (overrides that no longer apply,
#'   e.g. after a checklist update).
build_taxonomy_index <- function(draft, overrides) {
  not_implemented()
}

#' Validate an index
#'
#' Checks: schema; a name plus authorship maps to one concept; every concept
#' has exactly one accepted name; parents exist and do not cycle.
validate_taxonomy_index <- function(index) {
  not_implemented()
}

#' Write a dated snapshot to `projects/<genus>/taxonomy/`
#'
#' A run config names a snapshot, tying the run to a taxonomy state.
#' @return Path of the snapshot.
snapshot_taxonomy_index <- function(index, project, date = Sys.Date()) {
  not_implemented()
}
