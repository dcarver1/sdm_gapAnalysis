# Choose among index rows sharing one name. Returns the row number, or NA
# when the name is a homonym that authorship cannot settle.
resolve_homonym <- function(candidates, authorship) {
  if (length(unique(paste(candidates$concept_id, candidates$relationship))) == 1) return(1L)
  by_author <- which(authorship_matches(candidates$authorship, authorship))
  if (length(unique(candidates$concept_id[by_author])) == 1) return(by_author[1])
  # an unauthored or mis-cited name is read as the accepted one
  accepted <- which(candidates$relationship == "accepted")
  if (length(accepted) == 1) return(accepted)
  NA_integer_
}

#' Assign records to concepts
#'
#' Matches each record's parsed verbatim name against the index: exact first,
#' then fuzzy above a threshold. Homonyms are settled by authorship, then by
#' preferring the accepted name. A record is assigned to its most specific
#' concept; roll-up to a parent is a run decision (see `concept_records()`). The
#' source's own interpreted name is never used for matching. Names qualified
#' by `aff.` or `cf.` are flagged `uncertain_identification` and counted
#' toward no concept (unless the index holds that exact name). A
#' hybrid formula (`A × B`) the index does not hold is flagged `hybrid` and
#' counts toward neither parent; a named hybrid (`Vitis × champinii`) is an
#' ordinary concept.
#'
#' `match_type`: `exact` (an accepted name), `synonym`, `autonym` (an autonym
#' the reference does not list, assigned to its species), `fuzzy`, `override`
#' (assigned by an override row), `excluded`, `hybrid_formula`, `uncertain_id`, `unplaced` (in the reference
#' without an accepted name), `ambiguous` (unresolved homonym), `unmatched`.
#'
#' @param records Combined source records.
#' @param index Taxonomy index.
#' @param fuzzy_threshold Minimum similarity (0-1) for a fuzzy match.
#' @return `records` with `concept_id`, `match_type`, `match_score` filled and
#'   `unresolved_name` / `excluded_name` flags added. No record is removed.
match_taxonomy <- function(records, index, fuzzy_threshold = 0.9) {
  index_names <- tolower(index$name)
  unique_names <- unique(index_names)
  keys <- unique(records[c("parsed_name", "authorship", "name_qualifier")])

  matched <- lapply(seq_len(nrow(keys)), function(i) {
    name <- keys$parsed_name[i]
    result <- list(concept_id = NA_character_, match_type = "unmatched", match_score = NA_real_)
    if (is.na(name)) return(result)
    target <- tolower(name)
    score <- 1
    fuzzy <- FALSE
    autonym <- FALSE
    # an autonym the reference does not list is read as its species
    species <- tolower(autonym_species(name))
    if (!target %in% unique_names && species %in% unique_names) {
      target <- species
      autonym <- TRUE
    }
    if (!target %in% unique_names) {
      if (keys$name_qualifier[i] %in% "hybrid_formula") {
        result$match_type <- "hybrid_formula"
        return(result)
      }
      if (keys$name_qualifier[i] %in% c("aff", "cf")) {
        result$match_type <- "uncertain_id"
        return(result)
      }
      plain <- is.na(keys$name_qualifier[i]) || keys$name_qualifier[i] == "cultivar"
      if (!plain || !grepl(" ", target)) return(result)
      sim <- stringdist::stringsim(target, unique_names, method = "osa")
      best <- which(sim == max(sim))
      if (max(sim) < fuzzy_threshold || length(best) != 1) return(result)
      target <- unique_names[best]
      score <- max(sim)
      fuzzy <- TRUE
    }
    candidates <- index[index_names == target, ]
    row <- resolve_homonym(candidates, keys$authorship[i])
    if (is.na(row)) {
      result$match_type <- "ambiguous"
      return(result)
    }
    hit <- candidates[row, ]
    result$match_score <- score
    if (hit$relationship %in% c("excluded", "unplaced")) {
      result$match_type <- hit$relationship
      return(result)
    }
    result$concept_id <- hit$concept_id
    result$match_type <- if (fuzzy) "fuzzy" else if (autonym) "autonym"
                         else if (hit$origin == "override") "override"
                         else if (hit$relationship == "accepted") "exact" else "synonym"
    result
  })
  matched <- do.call(rbind, lapply(matched, as.data.frame))

  key <- function(d) paste(d$parsed_name, d$authorship, d$name_qualifier, sep = "\r")
  at <- match(key(records), key(keys))
  records$concept_id <- matched$concept_id[at]
  records$match_type <- matched$match_type[at]
  records$match_score <- matched$match_score[at]
  records <- add_flag(records, records$match_type %in% c("unmatched", "ambiguous", "unplaced"),
                      "unresolved_name")
  records <- add_flag(records, records$match_type == "excluded", "excluded_name")
  records <- add_flag(records, records$match_type == "hybrid_formula", "hybrid")
  add_flag(records, records$match_type == "uncertain_id", "uncertain_identification")
}

#' Names in the data that the index did not capture
#'
#' The review list for researchers: resolve a name by adding an override row.
#'
#' @param matched Records from `match_taxonomy()`.
#' @param index Taxonomy index.
#' @return One row per unresolved or excluded verbatim name: why, record
#'   counts by source and type, the source's own interpretation, and the three
#'   nearest index names with similarity.
report_unmatched_names <- function(matched, index) {
  u <- matched[matched$match_type %in% c("unmatched", "ambiguous", "unplaced", "excluded"), ]
  if (!nrow(u)) {
    return(data.frame(verbatim_name = character(0), parsed_name = character(0),
                      match_type = character(0), n_records = integer(0)))
  }
  u$verbatim_name[is.na(u$verbatim_name)] <- "(no name)"
  index_names <- unique(index$name)
  rows <- lapply(split(u, u$verbatim_name), function(d) {
    sim <- stringdist::stringsim(tolower(d$parsed_name[1]), tolower(index_names), method = "osa")
    top <- if (is.na(d$parsed_name[1])) integer(0) else order(sim, decreasing = TRUE)[1:3]
    interpreted <- sort(table(d$source_interpreted_name), decreasing = TRUE)
    data.frame(
      verbatim_name = d$verbatim_name[1],
      parsed_name = d$parsed_name[1],
      name_qualifier = d$name_qualifier[1],
      match_type = d$match_type[1],
      n_records = nrow(d),
      n_with_coordinates = sum(!is.na(d$latitude) & !is.na(d$longitude)),
      n_G = sum(d$type == "G"),
      sources = paste(names(table(d$source)), table(d$source), sep = "=", collapse = "; "),
      source_interpreted_name = if (length(interpreted)) names(interpreted)[1] else NA_character_,
      nearest_index_names = if (!length(top)) NA_character_ else {
        paste0(index_names[top], " (", round(sim[top], 2), ")", collapse = "; ")
      }
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out[order(-out$n_records), ]
}

#' Modelled concepts with no usable records
#'
#' @return One row per modelled concept that no source returned records for,
#'   or that has records but none with coordinates.
report_concepts_without_records <- function(matched, index) {
  concepts <- unique(index[index$model & index$relationship == "accepted",
                           c("concept_id", "concept_name")])
  has_xy <- !is.na(matched$latitude) & !is.na(matched$longitude)
  concepts$n_records <- vapply(concepts$concept_id, function(id) {
    sum(matched$concept_id %in% id)
  }, integer(1))
  concepts$n_with_coordinates <- vapply(concepts$concept_id, function(id) {
    sum(matched$concept_id %in% id & has_xy)
  }, integer(1))
  out <- concepts[concepts$n_with_coordinates == 0, ]
  rownames(out) <- NULL
  out
}
