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
#' RESOLVE Ecoregions 2017 (Dinerstein et al. 2017, BioScience 67:534), the
#' current revision of the WWF terrestrial ecoregions; 846 ecoregions, global,
#' CC-BY 4.0. The ecoregion id field is `ECO_ID`.
#' @return The manifest row.
fetch_ecoregions <- function(
    url = "https://storage.googleapis.com/teow2016/Ecoregions2017.zip",
    version = "2017") {
  fetch_url(
    url,
    file = file.path("inputs", "vector", "ecoregions", paste0("resolve_ecoregions_", version, ".zip")),
    input_id = paste0("resolve_ecoregions_", version), kind = "vector",
    source = "resolve_ecoregions", version = version, doi = "10.1093/biosci/bix014",
    retrieved_by = "fetch_ecoregions"
  )
}

# The project's region as a terra extent; every regional layer is cut to it.
project_extent <- function(project) {
  e <- unlist(project$region$extent)
  if (length(e) != 4) {
    stop("Set region$extent in project.yml as [xmin, xmax, ymin, ymax].", call. = FALSE)
  }
  terra::ext(e)
}

#' Download WorldClim predictors for the project's region
#'
#' WorldClim 2.1 (Fick & Hijmans 2017): the 19 bioclimatic variables, annual
#' means of solar radiation, vapour pressure and wind speed, elevation, and
#' slope and aspect derived from elevation (with the sea taken as elevation 0,
#' so coastal cells keep a value). The global files are downloaded
#' to the temporary folder, cut to `region$extent`, and only the regional
#' stack is kept and registered.
#'
#' @param project Project list; needs `region$extent`.
#' @param res Resolution in arc-minutes: 10, 5, 2.5 (about 5 km) or 0.5
#'   (about 1 km; the global files are about 12 GB).
#' @return The manifest row.
fetch_worldclim <- function(project, res = 2.5,
                            base = "https://geodata.ucdavis.edu/climate/worldclim/2_1/base") {
  # the way the stack is built; part of its identity, so a stack built by an
  # earlier rule is never mistaken for this one
  build <- "b2"
  extent <- project_extent(project)
  label <- if (res == 0.5) "30s" else paste0(res, "m")
  old <- options(timeout = 7200)
  on.exit(options(old))
  layers <- function(var, pad = 0) {
    zip <- file.path(tempdir(), paste0("wc2.1_", label, "_", var, ".zip"))
    if (!file.exists(zip)) {
      utils::download.file(paste0(base, "/", basename(zip)), zip, mode = "wb", quiet = TRUE)
    }
    files <- utils::unzip(zip, list = TRUE)$Name
    files <- files[grepl("\\.tif$", files)]
    if (length(files) > 1) {
      files <- files[order(as.integer(sub(".*_(\\d+)\\.tif$", "\\1", files)))]
    }
    terra::crop(terra::rast(paste0("/vsizip/", zip, "/", files)), extent + pad)
  }
  bio <- layers("bio")
  names(bio) <- paste0("bio_", seq_len(terra::nlyr(bio)))
  monthly <- lapply(c("srad", "vapr", "wind"), function(var) terra::mean(layers(var)))
  # Slope and aspect need every neighbour of a cell. Elevation is therefore
  # read a few cells beyond the region, and the sea is taken as elevation 0,
  # so that coastal and edge cells keep a value; terrain is then cut back to
  # land inside the region.
  wide <- layers("elev", pad = 5 * terra::res(bio)[1])
  terrain <- terra::terrain(terra::subst(wide, NA, 0), c("slope", "aspect"), unit = "radians")
  elevation <- terra::crop(wide, extent)
  terrain <- terra::mask(terra::crop(terrain, extent), elevation)
  # aspect is circular, so it enters as its north-south and east-west parts
  stack <- c(bio, terra::rast(monthly), elevation,
             terrain[["slope"]] * 180 / pi, cos(terrain[["aspect"]]), sin(terrain[["aspect"]]))
  names(stack) <- c(names(bio), "srad", "vapr", "wind", "elevation", "slope",
                    "aspect_ns", "aspect_ew")

  file <- file.path("inputs", "raster", "worldclim",
                    paste0(project$name, "_wc2.1_", label, "_", build, ".tif"))
  dir.create(dirname(file.path(data_root(), file)), recursive = TRUE, showWarnings = FALSE)
  # elevation is stored as integers; without an explicit type the whole
  # stack is written as integers and the decimals are lost
  terra::writeRaster(stack, file.path(data_root(), file), overwrite = FALSE,
                     datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
  manifest_add(
    file = file, input_id = paste0("worldclim_2.1_", label, "_", project$name, "_", build),
    kind = "raster",
    source = "worldclim", version = "2.1", doi = "10.1002/joc.5086",
    retrieved_by = "fetch_worldclim",
    query = jsonlite::toJSON(list(res_arcmin = res, extent = as.vector(extent), build = build),
                             auto_unbox = TRUE),
    notes = paste0(terra::nlyr(stack), " layers cut from ", base)
  )
}

#' Download protected areas for the project's region
#'
#' Polygons from the World Database on Protected Areas, queried from
#' UNEP-WCMC's live web service for `region$extent`, so the result is the
#' database as of the retrieval date. Kept: status Designated, Inscribed or
#' Established, and realm Terrestrial or Coastal. Sites the database holds
#' only as points are not included.
#'
#' @param simplify_deg Simplify outlines to this tolerance in degrees before
#'   download. Use for large regions: a tolerance well below the predictor
#'   cell size (0.005 for a 2.5 arc-minute grid) does not change which cell
#'   centres are protected to any degree that matters, and cuts the download
#'   many times over. `NULL` keeps full detail.
#' @return The manifest row.
fetch_protected_areas <- function(
    project,
    service = paste0("https://data-gis.unep-wcmc.org/server/rest/services/ProtectedSites/",
                     "The_World_Database_of_Protected_Areas/FeatureServer/1/query"),
    where = paste("status IN ('Designated','Inscribed','Established')",
                  "AND realm IN ('Terrestrial','Coastal')"),
    simplify_deg = NULL, page_size = if (is.null(simplify_deg)) 500 else 2000) {
  extent <- as.vector(project_extent(project))
  fields <- "site_id,site_pid,name_eng,desig_eng,desig_type,iucn_cat,realm,status,status_yr,iso3,gis_area"
  query <- list(
    where = where, geometry = paste(extent[c(1, 3, 2, 4)], collapse = ","),
    geometryType = "esriGeometryEnvelope", inSR = 4326,
    spatialRel = "esriSpatialRelIntersects", outFields = fields, outSR = 4326,
    orderByFields = "objectid", resultRecordCount = page_size, f = "geojson"
  )
  if (!is.null(simplify_deg)) query$maxAllowableOffset <- simplify_deg
  pages <- list()
  offset <- 0
  repeat {
    tmp <- tempfile(fileext = ".geojson")
    response <- httr2::request(service) |>
      httr2::req_body_form(!!!query, resultOffset = offset) |>
      httr2::req_retry(max_tries = 4) |>
      httr2::req_timeout(600) |>
      httr2::req_perform(path = tmp)
    page <- sf::st_read(tmp, quiet = TRUE)
    unlink(tmp)
    if (!nrow(page)) break
    offset <- offset + nrow(page)
    full <- nrow(page) == page_size
    # simplifying can leave slivers with no area
    pages[[length(pages) + 1]] <- page[!sf::st_is_empty(page), ]
    if (!full) break
  }
  if (!length(pages)) stop("The WDPA service returned no polygons for the region.", call. = FALSE)
  polygons <- do.call(rbind, pages)

  date <- format(Sys.Date(), "%Y%m%d")
  file <- file.path("inputs", "vector", "wdpa", paste0(project$name, "_wdpa_", date, ".gpkg"))
  dir.create(dirname(file.path(data_root(), file)), recursive = TRUE, showWarnings = FALSE)
  sf::st_write(polygons, file.path(data_root(), file), quiet = TRUE)
  manifest_add(
    file = file, input_id = paste0("wdpa_", project$name, "_", date), kind = "vector",
    source = "wdpa", version = date, retrieved_by = "fetch_protected_areas",
    query = jsonlite::toJSON(list(where = where, extent = extent, simplify_deg = simplify_deg),
                             auto_unbox = TRUE, null = "null"),
    notes = paste(nrow(polygons), "polygons from the UNEP-WCMC WDPA feature service")
  )
}

#' Read a zipped vector layer registered in the manifest
read_vector <- function(input_id) {
  path <- input_path(input_id)
  if (grepl("\\.zip$", path)) path <- paste0("/vsizip/", path)
  terra::vect(path)
}
