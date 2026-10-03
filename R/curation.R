#' Curator decisions
#'
#' Decisions on individual records live in `projects/<name>/curation.csv`, an
#' append-only log written by the curation app (or by hand). The pipeline
#' applies them as flags; the occurrence table is never edited directly.
#'
#' Actions:
#' - `remove`: exclude the record (`curator_removed`).
#' - `restore`: keep a record the automated checks excluded
#'   (`curator_restored` overrides every automated excluding flag).
#' - `reassign`: move the record to another concept (`concept_id`).
#' - `clear`: withdraw the earlier decisions on the record.
#'
#' The latest `remove`/`restore` and the latest `reassign` for a record are
#' the ones in force; earlier rows remain as history.
#'
#' Review is tracked separately in `projects/<name>/reviewed.csv`: the records
#' a curator has looked at and accepted, per concept. A record with a decision
#' is `decided`; one signed off under its current concept is `reviewed`;
#' anything else is `unreviewed`. Curator time is therefore spent only on
#' records that are new, or that have moved to a different concept, since the
#' last review.
#' @name curation
NULL

curation_actions <- c("remove", "restore", "reassign", "clear")

curation_file <- function(project) file.path(project$dir, "curation.csv")

#' @describeIn curation Read a project's decision log (empty if none yet).
read_curation <- function(project) {
  file <- curation_file(project)
  if (!file.exists(file)) {
    empty <- as.data.frame(lapply(schema_curation, function(type) character(0)))
    return(empty)
  }
  cur <- utils::read.csv(file, colClasses = "character", na.strings = "", encoding = "UTF-8")
  validate_schema(cur, schema_curation, "curation log")
  bad <- which(!cur$action %in% curation_actions)
  if (length(bad)) {
    stop("Unknown curation action in row ", bad[1], ": ", cur$action[bad[1]], call. = FALSE)
  }
  undocumented <- which(is.na(cur$curator) | is.na(cur$decision_date) |
                          (is.na(cur$reason) & cur$action != "clear"))
  if (length(undocumented)) {
    stop("Curation rows need a reason, curator and decision_date: row ",
         paste(undocumented, collapse = ", "), call. = FALSE)
  }
  no_target <- which(cur$action == "reassign" & is.na(cur$concept_id))
  if (length(no_target)) {
    stop("Reassign rows need a concept_id: row ", paste(no_target, collapse = ", "), call. = FALSE)
  }
  cur
}

#' @describeIn curation Append decisions to the log.
#' @param record_ids Records the decision applies to.
#' @param action One of `remove`, `restore`, `reassign`, `clear`.
#' @param reason,curator Who decided and why.
#' @param concept_id Target concept, for `reassign`.
append_curation <- function(project, record_ids, action, reason, curator,
                            concept_id = NA_character_, date = Sys.Date()) {
  stopifnot(action %in% curation_actions, length(record_ids) > 0)
  rows <- data.frame(
    record_id = record_ids, action = action, concept_id = concept_id,
    reason = reason, curator = curator, decision_date = format(date, "%Y-%m-%d")
  )
  file <- curation_file(project)
  readr::write_csv(rows, file, na = "", append = file.exists(file))
  invisible(rows)
}

reviewed_file <- function(project) file.path(project$dir, "reviewed.csv")

#' @describeIn curation Read a project's review log (empty if none yet).
read_reviewed <- function(project) {
  file <- reviewed_file(project)
  if (!file.exists(file)) {
    return(as.data.frame(lapply(schema_reviewed, function(type) character(0))))
  }
  rev <- utils::read.csv(file, colClasses = "character", na.strings = "", encoding = "UTF-8")
  validate_schema(rev, schema_reviewed, "review log")
  rev
}

#' @describeIn curation Record that a curator has reviewed these records
#'   under a concept.
append_reviewed <- function(project, record_ids, concept_id, curator, date = Sys.Date()) {
  stopifnot(length(record_ids) > 0)
  rows <- data.frame(record_id = record_ids, concept_id = concept_id, curator = curator,
                     review_date = format(date, "%Y-%m-%d"))
  file <- reviewed_file(project)
  readr::write_csv(rows, file, na = "", append = file.exists(file))
  invisible(rows)
}

#' @describeIn curation Review status of each record: `decided`, `reviewed`
#'   (signed off under its current concept) or `unreviewed`.
review_status <- function(record_id, concept_id, curation, reviewed) {
  key <- function(id, concept) paste(id, concept, sep = "\r")
  status <- rep("unreviewed", length(record_id))
  status[key(record_id, concept_id) %in% key(reviewed$record_id, reviewed$concept_id)] <- "reviewed"
  status[record_id %in% effective_curation(curation)$record_id] <- "decided"
  status
}

#' @describeIn curation Review progress per modelled concept, over records
#'   with coordinates (the ones the app shows).
review_summary <- function(occurrence, index, reviewed) {
  concepts <- unique(index[index$model & index$relationship == "accepted",
                           c("concept_id", "concept_name")])
  mappable <- occurrence[!is.na(occurrence$latitude) & !is.na(occurrence$longitude), ]
  count <- function(id, status) sum(mappable$concept_id %in% id & mappable$review_status == status)
  concepts$n_points <- vapply(concepts$concept_id, function(id) sum(mappable$concept_id %in% id), integer(1))
  for (status in c("decided", "reviewed", "unreviewed")) {
    concepts[[paste0("n_", status)]] <- vapply(concepts$concept_id, count, integer(1), status = status)
  }
  last <- function(id, column) {
    r <- reviewed[reviewed$concept_id %in% id, ]
    if (nrow(r)) r[[column]][which.max(as.Date(r$review_date))] else NA_character_
  }
  concepts$last_review_date <- vapply(concepts$concept_id, last, character(1), column = "review_date")
  concepts$last_reviewed_by <- vapply(concepts$concept_id, last, character(1), column = "curator")
  rownames(concepts) <- NULL
  concepts
}

#' @describeIn curation The decisions in force: one row per record, with
#'   `status` (`remove`, `restore` or `NA`) and `concept_id` (reassignment
#'   target or `NA`).
effective_curation <- function(curation) {
  ids <- unique(curation$record_id)
  out <- data.frame(record_id = ids, status = rep(NA_character_, length(ids)),
                    concept_id = rep(NA_character_, length(ids)))
  at <- match(curation$record_id, out$record_id)
  for (i in seq_len(nrow(curation))) {
    action <- curation$action[i]
    if (action == "clear") {
      out$status[at[i]] <- NA_character_
      out$concept_id[at[i]] <- NA_character_
    } else if (action == "reassign") {
      out$concept_id[at[i]] <- curation$concept_id[i]
    } else {
      out$status[at[i]] <- action
    }
  }
  out[!is.na(out$status) | !is.na(out$concept_id), ]
}

# Drop the named codes from each record's flags.
remove_flags <- function(flags, codes) {
  flags <- as.character(flags)
  flags[is.na(flags)] <- ""
  vapply(strsplit(flags, ";", fixed = TRUE), function(f) {
    f <- setdiff(f, codes)
    if (length(f)) paste(f, collapse = ";") else NA_character_
  }, character(1))
}

curator_flags <- c("curator_removed", "curator_restored", "curator_reassigned")
name_flags <- c("unresolved_name", "excluded_name", "hybrid", "uncertain_identification")

#' @describeIn curation Apply the decisions in force to matched records.
#'   Run after name matching and before the quality flags, so a reassigned
#'   record is tested within its new concept.
#' @param records Records from `match_taxonomy()`.
#' @param index Taxonomy index, to validate reassignment targets.
#' @param reviewed Review log, for `review_status`.
#' @return List: `records`; `applied` and `stale` (decisions whose record is
#'   absent from the data or whose target concept is not in the index).
apply_curation <- function(records, curation, index, reviewed = NULL) {
  eff <- effective_curation(curation)
  # a decision is stale when its record has gone, or (for a reassignment)
  # its target concept has; a stale reassignment does not cancel a removal or
  # restore made on the same record
  known <- eff$record_id %in% records$record_id
  bad_target <- !is.na(eff$concept_id) & !eff$concept_id %in% index$concept_id
  gone <- eff[!known, ]
  gone$reason <- rep("record not in the data", nrow(gone))
  moved <- eff[known & bad_target, ]
  moved$status <- rep(NA_character_, nrow(moved))
  moved$reason <- rep("reassignment target not in the taxonomy index", nrow(moved))
  stale <- rbind(gone, moved)
  eff <- eff[known, ]
  eff$concept_id[eff$concept_id %in% stale$concept_id & !eff$concept_id %in% index$concept_id] <- NA
  eff <- eff[!is.na(eff$status) | !is.na(eff$concept_id), ]

  at <- match(records$record_id, eff$record_id)
  target <- eff$concept_id[at]
  moved <- !is.na(target) & (is.na(records$concept_id) | records$concept_id != target)
  records$concept_id[moved] <- target[moved]
  records$match_type[moved] <- "curator"
  records$match_score[moved] <- NA_real_
  records$flags[moved] <- remove_flags(records$flags[moved], name_flags)
  records <- add_flag(records, moved, "curator_reassigned")
  records <- add_flag(records, eff$status[at] == "remove", "curator_removed")
  records <- add_flag(records, eff$status[at] == "restore", "curator_restored")
  if (is.null(reviewed)) reviewed <- data.frame(record_id = character(0), concept_id = character(0))
  records$review_status <- review_status(records$record_id, records$concept_id,
                                         curation[curation$record_id %in% eff$record_id, ], reviewed)
  list(records = records, applied = eff, stale = stale)
}

#' @describeIn curation Overlay the current decision log on an occurrence
#'   table already written, so the app shows decisions made since the table
#'   was built. Adds `concept_effective`, `auto_fate` (what the automated
#'   checks alone decide), `fate_effective` and `status` (`kept`, `restored`,
#'   `excluded`, `removed`).
curation_view <- function(occurrence, curation, reviewed = NULL) {
  eff <- effective_curation(curation)
  at <- match(occurrence$record_id, eff$record_id)
  automated <- remove_flags(occurrence$flags, curator_flags)
  occurrence$auto_fate <- fate_from_flags(automated)
  flags <- automated
  add <- function(flags, condition, code) {
    condition <- condition %in% TRUE
    flags[condition] <- ifelse(is.na(flags[condition]), code, paste(flags[condition], code, sep = ";"))
    flags
  }
  target <- eff$concept_id[at]
  occurrence$concept_effective <- ifelse(is.na(target), occurrence$concept_id, target)
  flags[!is.na(target)] <- remove_flags(flags[!is.na(target)], name_flags)
  flags <- add(flags, eff$status[at] == "remove", "curator_removed")
  flags <- add(flags, eff$status[at] == "restore", "curator_restored")
  occurrence$fate_effective <- fate_from_flags(flags)
  occurrence$status <- ifelse(
    occurrence$fate_effective == "curator_removed", "removed",
    ifelse(occurrence$fate_effective != "kept", "excluded",
           ifelse(grepl("curator_restored", flags), "restored", "kept"))
  )
  occurrence$advisory <- grepl("coord_outlier|coord_uncertainty_over", flags)
  if (is.null(reviewed)) reviewed <- data.frame(record_id = character(0), concept_id = character(0))
  occurrence$review_status <- review_status(occurrence$record_id, occurrence$concept_effective,
                                            curation, reviewed)
  occurrence
}
