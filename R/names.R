#' Name parsing
#'
#' One parser for every source, the reference checklists and the overrides
#' file, so all names are compared in the same canonical form.
#' @name names
NULL

rank_markers <- c(
  "var." = "var.", "var" = "var.",
  "subsp." = "subsp.", "subsp" = "subsp.", "ssp." = "subsp.", "ssp" = "subsp.",
  "f." = "f.", "fo." = "f.", "forma" = "f.",
  "subvar." = "subvar.", "subf." = "subf.", "convar." = "convar.",
  "nothovar." = "nothovar.", "nothosubsp." = "nothosubsp.",
  "proles" = "proles", "lusus" = "lusus"
)

is_epithet <- function(x) grepl("^[a-z][a-z-]+$", x)

parse_one <- function(x, genus_default = NA_character_) {
  out <- list(parsed_name = NA_character_, authorship = NA_character_,
              name_qualifier = NA_character_, hybrid = FALSE,
              cultivar = NA_character_)
  s <- gsub("[][]", "", x)
  s <- gsub("×", " × ", s)
  # any Unicode space (no-break, thin, ...) separates tokens
  tok <- strsplit(trimws(gsub("[\\s\\p{Z}]+", " ", s, perl = TRUE)), " ")[[1]]
  tok <- tok[nzchar(tok)]
  if (!length(tok)) return(out)
  # a wholly upper-case name is a transcription style, not a different name
  # its authors are given capitals back once the name is parsed
  caps <- identical(s, toupper(s)) && grepl("[A-Z]", s)
  if (caps) tok <- tolower(tok)
  tok[tok %in% c("x", "X")] <- "×"

  # hybrid formula: a cross sign after the first epithet separates two parents
  cross <- which(tok == "×")
  if (any(cross > 2)) {
    at <- cross[cross > 2][1]
    left <- parse_one(paste(tok[seq_len(at - 1)], collapse = " "))
    right_tok <- tok[-seq_len(at)]
    if (length(right_tok) && is_epithet(right_tok[1])) {
      right_tok <- c(strsplit(left$parsed_name, " ")[[1]][1], right_tok)
    }
    right <- parse_one(paste(right_tok, collapse = " "))
    out$parsed_name <- paste(left$parsed_name, "×", right$parsed_name)
    out$name_qualifier <- "hybrid_formula"
    out$hybrid <- TRUE
    return(out)
  }
  if (tok[1] == "×") {
    out$hybrid <- TRUE
    tok <- tok[-1]
  }
  if (!length(tok)) return(out)
  genus <- if (is_epithet(tok[1]) && !is.na(genus_default)) genus_default else {
    paste0(toupper(substr(tok[1], 1, 1)), tolower(substring(tok[1], 2)))
  }
  rest <- tok[-1]

  qual <- match(tolower(rest), c("aff.", "aff", "cf.", "cf"))
  if (any(!is.na(qual))) {
    out$name_qualifier <- c("aff", "aff", "cf", "cf")[qual[!is.na(qual)][1]]
    out$parsed_name <- paste(c(genus, rest), collapse = " ")
    return(out)
  }

  cv <- which(tolower(rest) %in% c("cv.", "cv"))
  if (length(cv)) {
    out$cultivar <- paste(rest[-seq_len(cv[1])], collapse = " ")
    out$name_qualifier <- "cultivar"
    rest <- rest[seq_len(cv[1] - 1)]
  }
  if (length(rest) && rest[1] == "×") {
    out$hybrid <- TRUE
    rest <- rest[-1]
  }
  if (!length(rest) || !is_epithet(rest[1]) || rest[1] %in% c("sp", "spp")) {
    out$parsed_name <- genus
    return(out)
  }
  species <- rest[1]
  after <- rest[-1]
  name <- paste(genus, species)

  # a rank marker must be followed by an epithet; "f." followed by a
  # connecting word is the author abbreviation filius ("Hook. f. ex Bar")
  connectors <- c("ex", "in", "et", "and")
  marker <- which(tolower(after) %in% names(rank_markers))
  marker <- marker[marker < length(after)]
  marker <- marker[is_epithet(after[marker + 1]) & !after[marker + 1] %in% connectors]
  if (length(marker)) {
    m <- marker[1]
    name <- paste(name, rank_markers[[tolower(after[m])]], after[m + 1])
    trailing <- after[-seq_len(m + 1)]
    # an autonym carries its authors after the species epithet
    after <- if (length(trailing)) trailing else after[seq_len(m - 1)]
  }
  out$parsed_name <- name
  if (length(after)) {
    if (caps) after <- paste0(toupper(substr(after, 1, 1)), substring(after, 2))
    out$authorship <- paste(after, collapse = " ")
  }
  out
}

#' Split an authored name into canonical name, authorship and qualifiers
#'
#' Generic replacement for the old repo's `parseVitisName()`. Handles
#' authorship, infraspecific ranks, nothospecies (`Vitis × champinii` ->
#' `Vitis champinii`, `hybrid = TRUE`), hybrid formulae, cultivars, `aff.` /
#' `cf.`, bracketed authors and upper-case names. Names qualified by `aff.`,
#' `cf.` or a hybrid formula keep the qualifier in `parsed_name`, so they
#' never match the plain species.
#'
#' @param x Character vector of verbatim names.
#' @return Data frame: parsed_name, authorship, name_qualifier, hybrid,
#'   cultivar.
parse_name <- function(x) {
  x <- as.character(x)
  u <- unique(x)
  parsed <- lapply(u, function(n) if (is.na(n)) parse_one("") else parse_one(n))
  parsed <- do.call(rbind, lapply(parsed, as.data.frame))
  out <- parsed[match(x, u), ]
  rownames(out) <- NULL
  out
}

#' Identifier for a concept from its canonical name
concept_slug <- function(name) {
  slug <- gsub("[^a-z0-9]+", "_", tolower(name))
  slug <- gsub("^_|_$", "", slug)
  ifelse(is.na(name), NA_character_, slug)
}

# The species name of an autonym ("Vitis aestivalis var. aestivalis" ->
# "Vitis aestivalis"); NA for any other name.
autonym_species <- function(name) {
  tok <- strsplit(name, " ", fixed = TRUE)
  vapply(tok, function(t) {
    if (length(t) == 4 && t[2] == t[4]) paste(t[1], t[2]) else NA_character_
  }, character(1))
}

# Authors compare equal when one normalised form is a prefix of the other
# ("Benth." and "Bentham").
authorship_matches <- function(a, b) {
  norm <- function(z) gsub("[^a-z]", "", tolower(z))
  a <- norm(a)
  b <- norm(b)
  ok <- !is.na(a) & !is.na(b) & nchar(a) >= 3 & nchar(b) >= 3
  ok & (startsWith(a, b) | startsWith(b, a))
}
