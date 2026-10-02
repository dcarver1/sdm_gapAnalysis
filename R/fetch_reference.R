#' Download a file into the data root and register it
#'
#' @param url Source address.
#' @param file Destination, relative to the data root.
#' @param ... Passed to `manifest_add()`.
#' @return The manifest row.
fetch_url <- function(url, file, ...) {
  dest <- file.path(data_root(), file)
  if (file.exists(dest)) stop("Already downloaded: ", file, call. = FALSE)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  old <- options(timeout = 3600)
  on.exit(options(old))
  utils::download.file(url, dest, mode = "wb", quiet = TRUE)
  manifest_add(file = file, ..., notes = url)
}

#' Download the current World Checklist of Vascular Plants
#'
#' The static release Kew publishes (names and distributions, all plants).
#' The version is the date of the names table inside the archive.
#' @return The manifest row.
fetch_wcvp <- function(url = "https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip") {
  tmp <- file.path("inputs", "reference", "wcvp", "wcvp_download.zip")
  dest <- file.path(data_root(), tmp)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  old <- options(timeout = 3600)
  on.exit(options(old))
  utils::download.file(url, dest, mode = "wb", quiet = TRUE)
  wcvp_register(tmp, url)
}

# Rename a downloaded WCVP archive to its version and add it to the manifest.
wcvp_register <- function(file, url) {
  listing <- utils::unzip(file.path(data_root(), file), list = TRUE)
  version <- format(as.Date(listing$Date[listing$Name == "wcvp_names.csv"]), "%Y-%m-%d")
  final <- file.path(dirname(file), paste0("wcvp_", version, ".zip"))
  file.rename(file.path(data_root(), file), file.path(data_root(), final))
  manifest_add(
    file = final, input_id = paste0("wcvp_", version), kind = "reference",
    source = "wcvp", version = version, retrieved_by = "fetch_wcvp", notes = url
  )
}

#' Download Natural Earth country boundaries (1:10m)
#'
#' Used for the coordinate checks.
#' @return The manifest row.
fetch_countries <- function(
    url = "https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_0_countries.zip",
    version = "5.1.1") {
  fetch_url(
    url,
    file = file.path("inputs", "vector", "natural_earth",
                     paste0("ne_10m_admin_0_countries_", version, ".zip")),
    input_id = paste0("ne_countries_10m_", version), kind = "vector",
    source = "natural_earth", version = version, retrieved_by = "fetch_countries"
  )
}

#' Download the terrestrial ecoregions layer
#'
#' The Nature Conservancy ecoregions as published for the `GapAnalysis`
#' package on Harvard Dataverse (doi:10.7910/DVN/WTLNRG), so both use the same
#' layer.
#' @return The manifest row.
fetch_ecoregions <- function(file_id = "11514933", version = "2.0") {
  fetch_url(
    paste0("https://dataverse.harvard.edu/api/access/datafile/", file_id),
    file = file.path("inputs", "vector", "ecoregions", paste0("tnc_terr_ecoregions_", version, ".gpkg")),
    input_id = paste0("tnc_ecoregions_", version), kind = "vector", source = "tnc_ecoregions",
    version = version, doi = "10.7910/DVN/WTLNRG", retrieved_by = "fetch_ecoregions"
  )
}

#' Read a zipped vector layer registered in the manifest
read_vector <- function(input_id) {
  path <- input_path(input_id)
  if (grepl("\\.zip$", path)) path <- paste0("/vsizip/", path)
  terra::vect(path)
}
