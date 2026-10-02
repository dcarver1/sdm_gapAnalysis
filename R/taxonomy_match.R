#' Assign records to concepts
#'
#' Matches each record's parsed verbatim name (with authorship where it
#' disambiguates) against the index. Order: exact, synonym, fuzzy above a
#' threshold. A record is assigned to its most specific concept; roll-up to a
#' parent is a run decision (see `apply_rollup()`). The source's own
#' interpreted name is never used for matching.
#'
#' @param records Combined source records.
#' @param index Taxonomy index.
#' @param fuzzy_threshold Minimum similarity for a fuzzy match.
#' @return `records` with `concept_id`, `match_type`, `match_score` filled.
#'   Unmatched and excluded records are retained and flagged.
match_taxonomy <- function(records, index, fuzzy_threshold = 0.9) {
  not_implemented()
}

#' Names in the data that the index did not capture
#'
#' The review list for researchers: resolve a name by adding an override row.
#'
#' @param references Named list of drafts from other references, so the
#'   nearest candidate in each can be shown.
#' @return One row per unmatched verbatim name: record count, count by source
#'   and type, the source's interpreted name, nearest index candidates with
#'   scores.
report_unmatched_names <- function(matched, index, references = list()) {
  not_implemented()
}

#' Concepts in the index that no source returned records for
#' @return One row per concept with zero records, and concepts with records
#'   but none with coordinates.
report_concepts_without_records <- function(matched, index) {
  not_implemented()
}
