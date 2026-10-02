#' Taxonomic references
#'
#' Each generator turns one static checklist into a draft taxonomy index for a
#' genus: every accepted name and synonym, in `schema_taxonomy_index`. The
#' project chooses one. The checklist copy is a manifested input, so its
#' version is recorded.
#'
#' @param genus Genus name.
#' @param input_id Manifest id of the checklist copy.
#' @return Data frame matching `schema_taxonomy_index`, `origin` set to the
#'   reference name.
#' @name reference
NULL

#' @describeIn reference World Checklist of Vascular Plants (Kew), via
#'   `rWCVP`. Also the only reference carrying native distributions; see
#'   `reference_wcvp_distribution()`.
reference_wcvp <- function(genus, input_id) {
  not_implemented()
}

#' @describeIn reference World Flora Online taxonomic backbone, via
#'   `WorldFlora`.
reference_wfo <- function(genus, input_id) {
  not_implemented()
}

#' @describeIn reference An independently built index supplied as a file in
#'   `schema_taxonomy_index`. Validated, not generated.
reference_file <- function(genus, input_id) {
  not_implemented()
}

#' Native regions per accepted name from WCVP
#'
#' Seeds a study-extent table. Independent of which reference defines the
#' taxonomy.
#' @return Data frame: concept_name, region code, region name, native/introduced.
reference_wcvp_distribution <- function(genus, input_id) {
  not_implemented()
}

#' Dispatch on the project's reference choice
#' @param project Project list; `project$taxonomy$reference` is
#'   `wcvp`, `wfo` or `file`.
reference_draft <- function(project) {
  not_implemented()
}
