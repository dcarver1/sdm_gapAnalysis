#' Read the input manifest
#' @return Data frame matching `schema_manifest`.
read_manifest <- function(path = "manifest/inputs.csv") {
  m <- readr::read_csv(
    path,
    col_types = readr::cols(bytes = readr::col_double(), .default = readr::col_character())
  )
  validate_schema(m, schema_manifest, "manifest")
  as.data.frame(m)
}

#' Register a file in the manifest
#'
#' Computes the checksum and size and appends a row. Used by the `fetch_*`
#' functions and by hand for manually supplied files (GRIN, checklists,
#' rasters).
#'
#' @param file Path relative to the data root.
#' @param input_id Unique id other config refers to.
#' @param kind,source,version,doi,retrieved_by,query,notes See `schema_manifest`.
#' @param retrieved ISO date the file was obtained.
#' @return The new manifest row.
manifest_add <- function(file, input_id, kind, source, version = NA, doi = NA,
                         retrieved = as.character(Sys.Date()),
                         retrieved_by = "manual", query = NA, notes = NA,
                         path = "manifest/inputs.csv") {
  full <- file.path(data_root(), file)
  if (!file.exists(full)) stop("No such file under the data root: ", file, call. = FALSE)
  manifest <- read_manifest(path)
  if (input_id %in% manifest$input_id) {
    stop("input_id already in the manifest: ", input_id, call. = FALSE)
  }
  row <- data.frame(
    input_id = input_id,
    path = file,
    sha256 = digest::digest(full, algo = "sha256", file = TRUE),
    bytes = file.size(full),
    kind = kind,
    source = source,
    version = as.character(version),
    doi = as.character(doi),
    retrieved = as.character(retrieved),
    retrieved_by = retrieved_by,
    query = as.character(query),
    notes = as.character(notes)
  )
  readr::write_csv(rbind(manifest, row), path, na = "")
  row
}

#' Verify files against the manifest
#'
#' @param input_ids Ids to check; default all.
#' @param full Read every file again instead of trusting a remembered
#'   checksum (see `file_sha256()`).
#' @return Data frame of input_id, status (ok | missing | changed). The
#'   pipeline stops on anything but `ok`.
manifest_verify <- function(input_ids = NULL, path = "manifest/inputs.csv", full = FALSE) {
  manifest <- read_manifest(path)
  if (!is.null(input_ids)) {
    unknown <- setdiff(input_ids, manifest$input_id)
    if (length(unknown)) {
      stop("Not in the manifest: ", paste(unknown, collapse = ", "), call. = FALSE)
    }
    manifest <- manifest[manifest$input_id %in% input_ids, ]
  }
  files <- file.path(data_root(), manifest$path)
  status <- vapply(seq_along(files), function(i) {
    if (!file.exists(files[i])) return("missing")
    sha <- file_sha256(files[i], full)
    if (identical(sha, manifest$sha256[i])) "ok" else "changed"
  }, character(1))
  data.frame(input_id = manifest$input_id, status = status)
}

# Checksum of a file. Reading a large raster to hash it takes over a minute,
# and inputs are resolved many times in a run, so a checksum is remembered
# (in `.checksums.csv` in the data root) for as long as the file's size and
# modification time stay the same. `full = TRUE` always reads the file.
file_sha256 <- function(file, full = FALSE) {
  cache <- file.path(data_root(), ".checksums.csv")
  info <- file.info(file)
  key <- paste(normalizePath(file), info$size, format(info$mtime, "%Y-%m-%d %H:%M:%OS3"), sep = "|")
  known <- if (file.exists(cache)) {
    tryCatch(utils::read.csv(cache, colClasses = "character"), error = function(e) NULL)
  }
  if (!full && !is.null(known) && key %in% known$key) return(known$sha256[match(key, known$key)])
  sha <- digest::digest(file, algo = "sha256", file = TRUE)
  row <- data.frame(key = key, sha256 = sha)
  tryCatch(utils::write.table(row, cache, sep = ",", row.names = FALSE, append = file.exists(cache),
                              col.names = !file.exists(cache), qmethod = "double"),
           error = function(e) NULL)
  sha
}

#' Resolve an input id to a file path, verifying its checksum
input_path <- function(input_id, path = "manifest/inputs.csv") {
  check <- manifest_verify(input_id, path)
  if (check$status != "ok") {
    stop("Input ", input_id, " is ", check$status, call. = FALSE)
  }
  manifest <- read_manifest(path)
  file.path(data_root(), manifest$path[manifest$input_id == input_id])
}

#' Checksums of a project's spatial layers, as registered
layer_checksums <- function(project, path = "manifest/inputs.csv") {
  manifest <- read_manifest(path)
  ids <- unlist(project$layers)
  stats::setNames(manifest$sha256[match(ids, manifest$input_id)], ids)
}
