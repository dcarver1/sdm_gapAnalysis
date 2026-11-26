#' Read a project definition
#'
#' Refuses a project that leaves any choice unmade: a value still `CHOOSE`
#' (from the template), or a missing `record_rules` entry.
#'
#' @param project Folder name under `projects/`.
#' @return List: the project file's settings, plus `name` and `dir`.
read_project <- function(project, root = ".") {
  file <- file.path(root, "projects", project, "project.yml")
  if (!file.exists(file)) stop("No project file: ", file, call. = FALSE)
  p <- yaml::read_yaml(file)
  required <- c("genus", "taxonomy", "sources", "record_rules", "region", "layers")
  missing <- setdiff(required, names(p))
  rules <- setdiff(names(default_record_rules), names(p$record_rules))
  unmade <- names(which(unlist(p) == "CHOOSE"))
  problems <- c(
    if (length(missing)) paste("missing sections:", paste(missing, collapse = ", ")),
    if (length(rules)) paste("record_rules not stated:", paste(rules, collapse = ", ")),
    if (length(unmade)) paste("choices still CHOOSE:", paste(unique(unmade), collapse = ", "))
  )
  if (length(problems)) {
    stop(file, " is not ready:\n  ", paste(problems, collapse = "\n  "), call. = FALSE)
  }
  p$name <- project
  p$dir <- file.path(root, "projects", project)
  p
}

#' Start a new project from the template
#'
#' Creates `projects/<name>/` with the template `project.yml` and empty
#' `overrides.csv` and `curation.csv`, and lists the choices to make.
#' @return Path of the new `project.yml`.
create_project <- function(name, root = ".") {
  dir <- file.path(root, "projects", name)
  if (dir.exists(dir)) stop("Project already exists: ", dir, call. = FALSE)
  if (startsWith(name, "_")) stop("Project names may not start with '_'.", call. = FALSE)
  dir.create(dir, recursive = TRUE)
  file.copy(file.path(root, "projects", "_template", "project.yml"), file.path(dir, "project.yml"))
  writeLines(paste(names(schema_overrides), collapse = ","), file.path(dir, "overrides.csv"))
  writeLines(paste(names(schema_curation), collapse = ","), file.path(dir, "curation.csv"))
  template <- yaml::read_yaml(file.path(dir, "project.yml"))
  message("Created ", dir, ". Choices to make in project.yml:\n  ",
          paste(unique(names(which(unlist(template) == "CHOOSE"))), collapse = "\n  "),
          "\nAlso review the method settings in config/default.yml (see docs/choices.md).")
  file.path(dir, "project.yml")
}

#' Read a run config
#'
#' Run configs are layered on `config/default.yml`, so a run file states only
#' what differs. A run file may name one other file with `extends`.
#'
#' @param path Path to a run config YAML.
#' @return List of settings with defaults filled and validated.
read_run_config <- function(path, default = "config/default.yml") {
  run <- yaml::read_yaml(path)
  cfg <- yaml::read_yaml(default)
  # `extends: other.yml` (a file beside this one) is layered between the
  # defaults and this file, so a family of runs states its shared settings once
  if (!is.null(run$extends)) {
    cfg <- utils::modifyList(cfg, yaml::read_yaml(file.path(dirname(path), run$extends)), keep.null = TRUE)
    run$extends <- NULL
  }
  cfg <- utils::modifyList(cfg, run, keep.null = TRUE)
  missing <- c("run_id", "project")[vapply(cfg[c("run_id", "project")], is.null, logical(1))]
  if (length(missing)) {
    stop(path, " must set: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  cfg
}

#' The files a run config is read from: the file itself and the one it
#' `extends`, if any. The pipeline tracks both.
run_config_files <- function(path) {
  parent <- yaml::read_yaml(path)$extends
  c(path, if (!is.null(parent)) file.path(dirname(path), parent))
}

#' Root of the external data folder
#'
#' @return Path from the `SDM_GAP_DATA_ROOT` environment variable, or `data/`
#'   in the repo (git-ignored) when it is unset.
data_root <- function() {
  root <- Sys.getenv("SDM_GAP_DATA_ROOT", unset = "data")
  if (!dir.exists(root)) {
    stop("Data root does not exist: ", root, call. = FALSE)
  }
  root
}
