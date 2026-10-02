#' Read a project's overrides
#' @return Data frame matching `schema_overrides`. Every row must have a
#'   reason, decider and date.
read_overrides <- function(project) {
  file <- file.path(project$dir, project$taxonomy$overrides)
  o <- utils::read.csv(file, colClasses = "character", na.strings = "",
                       encoding = "UTF-8")
  o$model <- as.logical(o$model)
  validate_schema(o, schema_overrides, "overrides")
  actions <- c("add", "reassign", "exclude", "set_parent", "set_model")
  bad <- which(!o$action %in% actions)
  if (length(bad)) {
    stop("Unknown override action in row ", bad[1], ": ", o$action[bad[1]], call. = FALSE)
  }
  undocumented <- which(is.na(o$reason) | is.na(o$decider) | is.na(o$decision_date))
  if (length(undocumented)) {
    stop("Override rows need a reason, decider and decision_date: row ",
         paste(undocumented, collapse = ", "), call. = FALSE)
  }
  o
}

# Rows of the index an override's name (and authorship, when given) refers to.
override_rows <- function(index, name, authorship) {
  hit <- tolower(index$name) == tolower(name)
  if (!is.na(authorship)) hit <- hit & authorship_matches(index$authorship, authorship)
  which(hit)
}

#' Build the taxonomy index: draft plus overrides
#'
#' Actions, applied in file order:
#' - `add`: a name the reference lacks, assigned to `concept_id` (an existing
#'   concept, or a new project concept when `concept_name` is given).
#' - `reassign`: move an existing name to another concept (lumping,
#'   project-defined concepts).
#' - `exclude`: records carrying this name are flagged `excluded_name`. The
#'   name need not be in the reference (e.g. a hybrid formula).
#' - `set_parent`, `set_model`: change a concept's parent or whether it is
#'   modelled.
#'
#' @param draft From `reference_draft()`.
#' @param overrides From `read_overrides()`.
#' @return List: `index` (`schema_taxonomy_index`), `applied` (one row per
#'   override with what it changed), `stale` (overrides that changed nothing,
#'   e.g. after a checklist update).
build_taxonomy_index <- function(draft, overrides) {
  index <- draft
  log <- overrides[0, ]
  log$effect <- character(0)
  note <- function(o, effect) {
    o$effect <- effect
    log <<- rbind(log, o)
  }
  new_row <- function(o, name, relationship) {
    data.frame(
      name = name, authorship = o$authorship, concept_id = o$concept_id,
      concept_name = o$concept_name, relationship = relationship,
      parent_concept_id = o$parent_concept_id, rank = NA_character_,
      hybrid = grepl("×", name), model = isTRUE(o$model),
      origin = "override", reference_version = NA_character_,
      reference_taxon_id = NA_character_, reference_status = NA_character_,
      reason = o$reason, decider = o$decider, decision_date = o$decision_date
    )
  }
  stamp <- function(rows, o) {
    index$origin[rows] <<- "override"
    index$reason[rows] <<- o$reason
    index$decider[rows] <<- o$decider
    index$decision_date[rows] <<- o$decision_date
  }

  for (i in seq_len(nrow(overrides))) {
    o <- overrides[i, ]
    name <- if (is.na(o$name)) NA_character_ else parse_name(o$name)$parsed_name
    rows <- if (is.na(name)) integer(0) else override_rows(index, name, o$authorship)
    concept_rows <- which(index$concept_id %in% o$concept_id)

    if (o$action %in% c("add", "reassign")) {
      if (is.na(o$concept_name)) {
        if (!length(concept_rows)) {
          note(o, "stale: concept_id not in the index and no concept_name given")
          next
        }
        o$concept_name <- index$concept_name[concept_rows[1]]
        if (is.na(o$parent_concept_id)) o$parent_concept_id <- index$parent_concept_id[concept_rows[1]]
        if (is.na(o$model)) o$model <- index$model[concept_rows[1]]
      } else if (is.na(o$model)) {
        o$model <- TRUE
      }
      relationship <- if (identical(concept_slug(name), o$concept_id)) "accepted" else "synonym"
    }

    if (o$action == "add") {
      if (length(rows)) {
        note(o, "stale: name already in the index; use reassign")
      } else {
        index <- rbind(index, new_row(o, name, relationship))
        note(o, paste("added name to", o$concept_id))
      }
    } else if (o$action == "reassign") {
      if (!length(rows)) {
        note(o, "stale: name not in the index; use add")
      } else if (all(index$concept_id[rows] %in% o$concept_id)) {
        note(o, "stale: name already assigned to this concept")
      } else {
        was <- paste(unique(index$concept_id[rows]), collapse = "|")
        index$concept_id[rows] <- o$concept_id
        index$concept_name[rows] <- o$concept_name
        index$relationship[rows] <- relationship
        index$parent_concept_id[rows] <- o$parent_concept_id
        index$model[rows] <- o$model
        stamp(rows, o)
        note(o, paste("reassigned from", was, "to", o$concept_id))
      }
    } else if (o$action == "exclude") {
      if (length(rows)) {
        was <- paste(unique(index$concept_id[rows]), collapse = "|")
        index$relationship[rows] <- "excluded"
        stamp(rows, o)
        note(o, paste("excluded; reference assigned it to", was))
      } else {
        index <- rbind(index, new_row(o, name, "excluded"))
        note(o, "excluded a name absent from the reference")
      }
    } else if (!length(concept_rows)) {
      note(o, "stale: concept_id not in the index")
    } else if (o$action == "set_parent") {
      index$parent_concept_id[concept_rows] <- o$parent_concept_id
      note(o, paste("parent set to", o$parent_concept_id))
    } else if (o$action == "set_model") {
      index$model[concept_rows] <- o$model
      note(o, paste("model set to", o$model))
    }
  }
  rownames(index) <- NULL
  stale <- startsWith(log$effect, "stale")
  list(index = index, applied = log[!stale, ], stale = log[stale, ])
}

#' Validate an index
#'
#' Errors on: schema mismatch; a concept with more or fewer than one accepted
#' name among modelled concepts; a parent that is not a concept. Homonyms
#' (one name, several concepts) are legitimate and are resolved by authorship
#' at matching.
#' @return `index`, invisibly.
validate_taxonomy_index <- function(index) {
  validate_schema(index, schema_taxonomy_index, "taxonomy index")
  problems <- character(0)
  modelled <- unique(index$concept_id[index$model & !is.na(index$concept_id)])
  n_accepted <- vapply(modelled, function(id) {
    sum(index$concept_id == id & index$relationship == "accepted", na.rm = TRUE)
  }, integer(1))
  if (any(n_accepted != 1)) {
    problems <- c(problems, paste(
      "modelled concepts without exactly one accepted name:",
      paste(modelled[n_accepted != 1], collapse = ", ")
    ))
  }
  parents <- unique(stats::na.omit(index$parent_concept_id))
  orphan <- setdiff(parents, index$concept_id)
  if (length(orphan)) {
    problems <- c(problems, paste("parents that are not concepts:",
                                  paste(orphan, collapse = ", ")))
  }
  if (length(problems)) {
    stop("Taxonomy index failed validation:\n  ", paste(problems, collapse = "\n  "),
         call. = FALSE)
  }
  invisible(index)
}
