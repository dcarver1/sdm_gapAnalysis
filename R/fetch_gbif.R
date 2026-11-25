#' Build the GBIF download predicate for a project
#'
#' Records are requested by backbone taxon key OR by verbatim name, so names
#' the backbone has moved to another taxon are still returned.
#'
#' @param query `project$sources$gbif$query`: `names` (resolved to backbone
#'   keys) and optional `extra_verbatim_names` (patterns, `*` wildcard).
#' @return List: `predicate`, `taxon_keys` (data frame of name, key, status).
gbif_predicate <- function(query) {
  keys <- do.call(rbind, lapply(query$names, function(n) {
    nb <- rgbif::name_backbone(n, kingdom = "Plantae")
    if (!nrow(nb) || is.null(nb$usageKey)) {
      stop("GBIF backbone has no match for: ", n, call. = FALSE)
    }
    # a name GBIF does not hold is matched to its genus or family, which
    # would request every record of that group
    if (identical(nb$matchType[1], "HIGHERRANK")) {
      stop("GBIF has no taxon for '", n, "' (it matched only ", nb$scientificName[1],
           "). List it under extra_verbatim_names instead.", call. = FALSE)
    }
    data.frame(name = n, key = as.character(nb$usageKey[1]),
               matched = nb$scientificName[1], status = nb$status[1])
  }))
  verbatim <- c(paste0(query$names, "*"), unlist(query$extra_verbatim_names))
  preds <- c(
    list(rgbif::pred_in("taxonKey", keys$key)),
    lapply(verbatim, function(v) rgbif::pred_like("verbatimScientificName", v))
  )
  list(predicate = do.call(rgbif::pred_or, preds), taxon_keys = keys,
       verbatim = verbatim)
}

#' Request and download GBIF occurrences for a project
#'
#' Run deliberately, outside the pipeline. Uses `rgbif::occ_download()` in
#' Darwin Core Archive format, which carries `verbatimScientificName` and
#' `taxonomicStatus` (the simple format does not). Records the download key,
#' DOI and request in the manifest.
#'
#' Credentials: `GBIF_USER`, `GBIF_PWD`, `GBIF_EMAIL` environment variables.
#'
#' @param project Project list from `read_project()`.
#' @return The manifest row for the downloaded archive.
fetch_gbif <- function(project) {
  creds <- Sys.getenv(c("GBIF_USER", "GBIF_PWD", "GBIF_EMAIL"))
  if (any(!nzchar(creds))) {
    stop("Set GBIF_USER, GBIF_PWD and GBIF_EMAIL (e.g. in ~/.Renviron).", call. = FALSE)
  }
  q <- gbif_predicate(project$sources$gbif$query)
  request <- rgbif::occ_download(q$predicate, format = "DWCA")
  meta <- rgbif::occ_download_wait(request)

  dir <- file.path("inputs", "occurrence", "gbif")
  dir.create(file.path(data_root(), dir), recursive = TRUE, showWarnings = FALSE)
  rgbif::occ_download_get(meta$key, path = file.path(data_root(), dir))

  manifest_add(
    file = file.path(dir, paste0(meta$key, ".zip")),
    input_id = paste0("gbif_", project$name, "_", meta$key),
    kind = "occurrence",
    source = "gbif",
    version = meta$key,
    doi = meta$doi,
    retrieved_by = "fetch_gbif",
    query = jsonlite::toJSON(list(taxon_keys = q$taxon_keys, verbatim = q$verbatim),
                             auto_unbox = TRUE),
    notes = paste(meta$totalRecords, "records, Darwin Core Archive")
  )
}
