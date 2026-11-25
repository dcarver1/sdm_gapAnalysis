#' Run the pipeline for one run config
#'
#' Each run config keeps its own `targets` store (`_targets_<run_id>/`), so
#' switching between projects or runs does not invalidate the others.
#'
#' @param config Path of a run config.
#' @param targets Target names to build; default all. `"occurrence_file"`
#'   builds the occurrence table only.
#' @return The store path, invisibly.
run_pipeline <- function(config, targets = NULL) {
  run_id <- read_run_config(config)$run_id
  store <- paste0("_targets_", run_id)
  withr::local_envvar(SDM_GAP_RUN = config)
  if (is.null(targets)) {
    targets::tar_make(store = store)
  } else {
    targets::tar_make(names = tidyselect::any_of(targets), store = store)
  }
  invisible(store)
}
