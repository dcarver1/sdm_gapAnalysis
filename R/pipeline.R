#' Run the pipeline for one run config
#'
#' Each run config keeps its own `targets` store (`_targets_<run_id>/`), so
#' switching between projects or runs does not invalidate the others.
#'
#' With `compute$tiers` in the config and an occurrence table already
#' written (`occurrence$read_version`), the taxa are run in passes by size,
#' the smallest first and many at a time, the largest last and few at a
#' time, so that memory is not exhausted. Each tier is `max_points` (model
#' points, the last tier unbounded) and `workers`. Results do not depend on
#' the tiers.
#'
#' @param config Path of a run config.
#' @param targets Target names to build; default all. `"occurrence_file"`
#'   builds the occurrence table only.
#' @return The store path, invisibly.
run_pipeline <- function(config, targets = NULL) {
  cfg <- read_run_config(config)
  store <- paste0("_targets_", cfg$run_id)
  make <- function() {
    if (is.null(targets)) {
      targets::tar_make(store = store)
    } else {
      targets::tar_make(names = tidyselect::any_of(targets), store = store)
    }
  }
  withr::local_envvar(SDM_GAP_RUN = config)
  tiers <- cfg$compute$tiers
  if (is.null(tiers) || is.null(cfg$occurrence$read_version) || !is.null(targets)) {
    make()
    return(invisible(store))
  }
  size <- taxon_sizes(cfg)
  limits <- vapply(tiers, function(t) if (is.null(t$max_points)) Inf else as.numeric(t$max_points), numeric(1))
  for (i in order(limits)) {
    only <- names(size)[size <= limits[i]]
    if (!length(only)) next
    message("Pass: ", length(only), " taxa with up to ", limits[i], " model points, ",
            tiers[[i]]$workers, " at a time")
    withr::with_envvar(c(SDM_GAP_ONLY = paste(only, collapse = ","),
                         SDM_GAP_WORKERS = as.character(tiers[[i]]$workers)), make())
  }
  invisible(store)
}

#' Model points per concept of a run that reads an existing occurrence table
#' (roll-up applied), for the concepts the run covers.
taxon_sizes <- function(cfg) {
  file <- occurrence_path(read_project(cfg$project), cfg$occurrence$read_version)
  occurrence <- read_occurrence_table(file)
  index <- read_occurrence_index(file)
  concepts <- run_concepts(index, cfg$taxonomy$only)
  vapply(stats::setNames(concepts, concepts), function(id) {
    sum(concept_records(occurrence, index, id, cfg$taxonomy$rollup)$fate %in% "kept")
  }, numeric(1))
}
