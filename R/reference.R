#' Taxonomic references
#'
#' Each generator turns one static checklist into a draft taxonomy index for a
#' genus: every name the checklist holds in that genus, in
#' `schema_taxonomy_index`. The project chooses one. The checklist copy is a
#' manifested input, so its version is recorded.
#'
#' @param genus Genus name.
#' @param input_id Manifest id of the checklist copy.
#' @return Data frame matching `schema_taxonomy_index`, `origin` set to the
#'   reference name.
#' @name reference
NULL

# Read one table from the WCVP archive, keeping the rows `keep` selects.
read_wcvp <- function(input_id, table = "wcvp_names.csv") {
  data.table::fread(
    cmd = paste("unzip -p", shQuote(input_path(input_id)), table),
    sep = "|", quote = "", colClasses = "character", na.strings = "",
    encoding = "UTF-8", data.table = FALSE
  )
}

# Canonical name from the checklist's own columns (no authors, no hybrid sign).
wcvp_canonical <- function(d) {
  infra <- ifelse(is.na(d$infraspecies), "",
                  paste0(" ", ifelse(is.na(d$infraspecific_rank), "", d$infraspecific_rank),
                         " ", d$infraspecies))
  trimws(gsub("\\s+", " ", paste0(d$genus, " ", ifelse(is.na(d$species), "", d$species), infra)))
}

#' @describeIn reference World Checklist of Vascular Plants (Kew), read from
#'   the static release. A name is `accepted` when it is its own accepted
#'   name, `synonym` when it points to another (in any genus), and `unplaced`
#'   when the checklist gives it no accepted name. Concepts outside the genus
#'   are kept, so their records are assigned, but are not modelled.
reference_wcvp <- function(genus, input_id) {
  all_names <- read_wcvp(input_id)
  d <- all_names[all_names$genus %in% genus & !all_names$taxon_rank %in% "Genus", ]
  if (!nrow(d)) stop("WCVP has no names in genus ", genus, call. = FALSE)
  lookup <- all_names[all_names$plant_name_id %in%
                        c(d$accepted_plant_name_id, d$parent_plant_name_id), ]
  lookup$canonical <- wcvp_canonical(lookup)
  accepted <- lookup[match(d$accepted_plant_name_id, lookup$plant_name_id), ]

  concept_id <- concept_slug(accepted$canonical)
  # a concept's parent is the accepted species of an accepted infraspecific taxon
  concept_parent <- lookup[match(accepted$parent_plant_name_id, lookup$plant_name_id), ]
  parent_id <- ifelse(
    accepted$taxon_rank %in% c("Species", "Genus") | concept_parent$taxon_rank %in% "Genus",
    NA_character_, concept_slug(concept_parent$canonical)
  )
  manifest <- read_manifest()

  index <- data.frame(
    name = wcvp_canonical(d),
    authorship = d$taxon_authors,
    concept_id = concept_id,
    concept_name = accepted$taxon_name,
    relationship = ifelse(is.na(d$accepted_plant_name_id), "unplaced",
                          ifelse(d$plant_name_id == d$accepted_plant_name_id,
                                 "accepted", "synonym")),
    parent_concept_id = parent_id,
    rank = d$taxon_rank,
    hybrid = !is.na(d$species_hybrid) | !is.na(d$genus_hybrid),
    model = accepted$genus %in% genus,
    origin = "wcvp",
    reference_version = manifest$version[manifest$input_id == input_id],
    reference_taxon_id = d$plant_name_id,
    reference_status = d$taxon_status,
    reason = NA_character_,
    decider = NA_character_,
    decision_date = NA_character_
  )
  index[order(index$name, index$authorship), ]
}

#' @describeIn reference World Flora Online taxonomic backbone.
reference_wfo <- function(genus, input_id) {
  not_implemented()
}

#' @describeIn reference An independently built index supplied as a file in
#'   `schema_taxonomy_index`. Validated, not generated.
reference_file <- function(genus, input_id) {
  index <- utils::read.csv(input_path(input_id), colClasses = "character",
                           na.strings = "", encoding = "UTF-8")
  index$hybrid <- as.logical(index$hybrid)
  index$model <- as.logical(index$model)
  validate_schema(index, schema_taxonomy_index, "supplied taxonomy index")
  index
}

#' Regions the Kew checklist records each accepted name in
#'
#' WCVP gives distributions by botanical region (the TDWG level-3 units:
#' countries, or states and provinces of large countries). Independent of
#' which reference defines the taxonomy.
#' @return Data frame: one row per accepted name and region, with the
#'   checklist's `introduced`, `extinct` and `location_doubtful` marks.
reference_wcvp_distribution <- function(genus, input_id) {
  names <- read_wcvp(input_id)
  names <- names[names$genus %in% genus & names$plant_name_id == names$accepted_plant_name_id &
                   !is.na(names$accepted_plant_name_id), ]
  names$canonical <- wcvp_canonical(names)
  dist <- read_wcvp(input_id, "wcvp_distribution.csv")
  dist <- dist[dist$plant_name_id %in% names$plant_name_id, ]
  at <- match(dist$plant_name_id, names$plant_name_id)
  data.frame(
    concept_id = concept_slug(names$canonical[at]),
    concept_name = names$taxon_name[at],
    continent = dist$continent, region = dist$region,
    area_code = dist$area_code_l3, area = dist$area,
    introduced = dist$introduced == "1", extinct = dist$extinct == "1",
    location_doubtful = dist$location_doubtful == "1"
  )
}

expected_range_file <- function(project) file.path(project$dir, "expected_range.csv")

#' Expected range of a project's modelled concepts
#'
#' The regions each taxon is expected in. If the project has an
#' `expected_range.csv`, that is the table: the curated version. Otherwise it
#' is drafted from the Kew checklist's distributions, with `include` set
#' where the checklist records the taxon as native, extant and not doubtful.
#' A modelled concept the table says nothing about gets one row with no area
#' and `origin = "missing"`: its range is for the user to supply.
#'
#' Nothing in the pipeline acts on the table yet; modelling is bounded by the
#' ecoregions a taxon's points fall in.
#'
#' @return Data frame: concept_id, concept_name, continent, region,
#'   area_code, area, include, origin (`project`, `wcvp <version>`, `missing`).
expected_range <- function(project, index) {
  concepts <- unique(index[index$model & index$relationship == "accepted",
                           c("concept_id", "concept_name")])
  columns <- c("concept_id", "concept_name", "continent", "region", "area_code", "area",
               "include", "origin")
  if (file.exists(expected_range_file(project))) {
    table <- utils::read.csv(expected_range_file(project), na.strings = "", encoding = "UTF-8")
    table$origin <- "project"
  } else {
    manifest <- read_manifest()
    wcvp <- manifest[manifest$source == "wcvp", ]
    if (nrow(wcvp)) {
      at <- if (project$taxonomy$reference == "wcvp") {
        match(project$taxonomy$input_id, wcvp$input_id)
      } else nrow(wcvp)
      table <- reference_wcvp_distribution(project$genus, wcvp$input_id[at])
      table$include <- !table$introduced & !table$extinct & !table$location_doubtful
      table$origin <- paste("wcvp", wcvp$version[at])
    } else {
      table <- as.data.frame(stats::setNames(rep(list(character(0)), length(columns)), columns))
    }
  }
  for (col in setdiff(columns, names(table))) table[[col]] <- NA
  table <- table[table$concept_id %in% concepts$concept_id, columns]
  missing <- concepts[!concepts$concept_id %in% table$concept_id, ]
  if (nrow(missing)) {
    blank <- table[rep(NA_integer_, nrow(missing)), ]
    blank$concept_id <- missing$concept_id
    blank$concept_name <- missing$concept_name
    blank$origin <- "missing"
    table <- rbind(table, blank)
  }
  table <- table[order(table$concept_id, table$area), ]
  rownames(table) <- NULL
  table
}

#' Start a project's own expected-range table from the current one
#'
#' Writes `expected_range.csv` to the project folder for editing: set
#' `include`, delete rows, or add rows for taxa the checklist does not cover.
write_expected_range <- function(project, index) {
  file <- expected_range_file(project)
  if (file.exists(file)) stop("Already exists: ", file, call. = FALSE)
  table <- expected_range(project, index)
  readr::write_csv(table[setdiff(names(table), "origin")], file, na = "")
  file
}

#' Dispatch on the project's reference choice
#'
#' @param project Project list; `project$taxonomy$reference` is
#'   `wcvp`, `wfo` or `file`. `project$taxonomy$scope`, when given, lists the
#'   accepted names to model; every other concept is kept for matching but
#'   not modelled.
reference_draft <- function(project) {
  generator <- switch(
    project$taxonomy$reference,
    wcvp = reference_wcvp, wfo = reference_wfo, file = reference_file,
    stop("Unknown taxonomy reference: ", project$taxonomy$reference, call. = FALSE)
  )
  draft <- generator(project$genus, project$taxonomy$input_id)
  scope <- unlist(project$taxonomy$scope)
  if (length(scope)) {
    scope_ids <- concept_slug(parse_name(scope)$parsed_name)
    missing <- setdiff(scope_ids, draft$concept_id)
    if (length(missing)) {
      stop("Scope names not accepted in the reference: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
    draft$model <- draft$concept_id %in% scope_ids
  }
  draft
}
