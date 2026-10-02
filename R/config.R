#' Read a project definition
#'
#' @param project Folder name under `projects/`.
#' @return List: name, taxonomy reference choice, sources, study region,
#'   layer input ids.
read_project <- function(project, root = ".") {
  file <- file.path(root, "projects", project, "project.yml")
  if (!file.exists(file)) stop("No project file: ", file, call. = FALSE)
  p <- yaml::read_yaml(file)
  required <- c("genus", "taxonomy", "sources")
  missing <- setdiff(required, names(p))
  if (length(missing)) {
    stop(file, " is missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  p$name <- project
  p$dir <- file.path(root, "projects", project)
  p
}

#' Read a run config
#'
#' Run configs are layered on `config/default.yml`, so a run file states only
#' what differs.
#'
#' @param path Path to a run config YAML.
#' @return List of settings with defaults filled and validated.
read_run_config <- function(path, default = "config/default.yml") {
  cfg <- utils::modifyList(yaml::read_yaml(default), yaml::read_yaml(path),
                           keep.null = TRUE)
  missing <- c("run_id", "project")[vapply(cfg[c("run_id", "project")], is.null, logical(1))]
  if (length(missing)) {
    stop(path, " must set: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  cfg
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
