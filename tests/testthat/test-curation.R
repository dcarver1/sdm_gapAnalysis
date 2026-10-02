curation_rows <- function(...) {
  rows <- list(...)
  do.call(rbind, lapply(rows, function(r) {
    data.frame(record_id = r[1], action = r[2], concept_id = if (length(r) > 2) r[3] else NA_character_,
               reason = "test", curator = "tester", decision_date = "2026-10-02")
  }))
}

test_that("the latest decision per record is the one in force", {
  log <- curation_rows(c("gbif:1", "remove"), c("gbif:2", "remove"), c("gbif:2", "restore"),
                       c("gbif:3", "reassign", "vitis_arizonica"), c("gbif:3", "remove"),
                       c("gbif:4", "remove"), c("gbif:4", "clear"))
  eff <- effective_curation(log)
  expect_equal(eff$record_id, c("gbif:1", "gbif:2", "gbif:3"))
  expect_equal(eff$status, c("remove", "restore", "remove"))
  expect_equal(eff$concept_id, c(NA, NA, "vitis_arizonica"))
})

test_that("decisions become flags: remove excludes, restore overrides checks, reassign moves", {
  r <- test_records(c("Vitis californica", "Vitis californica", "Vitis californica",
                      "Vitis spp.", "Vitis californica"))
  r$latitude[2] <- 0; r$longitude[2] <- 0
  log <- curation_rows(c("gbif:1", "remove"), c("gbif:2", "restore"),
                       c("gbif:3", "reassign", "vitis_arizonica"),
                       c("gbif:4", "reassign", "vitis_californica"),
                       c("gbif:99", "remove"), c("gbif:5", "reassign", "vitis_missing"))
  cur <- apply_curation(match_taxonomy(r, test_index()), log, test_index())
  expect_setequal(cur$stale$record_id, c("gbif:99", "gbif:5"))
  q <- cur$records |>
    flag_coordinates(square(-130, -110, 30, 45, "USA"), tests = c("zeros", "seas")) |>
    flag_duplicates() |>
    assign_fate()
  expect_equal(nrow(q), 5)
  expect_equal(q$fate, c("curator_removed", "kept", "kept", "kept", "kept"))
  expect_match(q$flags[2], "curator_restored;.*coord_zero")
  expect_equal(q$concept_id[3:4], c("vitis_arizonica", "vitis_californica"))
  expect_equal(q$match_type[3:4], c("curator", "curator"))
  expect_equal(q$flags[4], "curator_reassigned")

  # the app's overlay gives the same answer from an already-written table
  view <- curation_view(transform(q, flags = remove_flags(flags, curator_flags),
                                  concept_id = c(rep("vitis_californica", 3), NA, "vitis_californica")),
                        log[log$record_id != "gbif:5", ])
  expect_equal(view$status, c("removed", "restored", "kept", "kept", "kept"))
  expect_equal(view$auto_fate[2], "coord_zero")
  expect_equal(view$concept_effective[3:4], c("vitis_arizonica", "vitis_californica"))
})

test_that("the log is append-only and validated", {
  dir <- withr::local_tempdir()
  project <- list(name = "p", dir = dir)
  expect_equal(nrow(read_curation(project)), 0)
  expect_equal(nrow(effective_curation(read_curation(project))), 0)
  append_curation(project, c("gbif:1", "gbif:2"), "remove", "wrong continent", "A. Curator")
  append_curation(project, "gbif:1", "clear", NA, "A. Curator")
  log <- read_curation(project)
  expect_equal(log$action, c("remove", "remove", "clear"))
  expect_equal(effective_curation(log)$record_id, "gbif:2")
  cat("gbif:3,remove,,,,2026-10-02\n", file = curation_file(project), append = TRUE)
  expect_error(read_curation(project), "reason, curator")
})

test_that("review status: decided, reviewed under the current concept, else unreviewed", {
  r <- match_taxonomy(test_records(rep("Vitis californica", 4)), test_index())
  log <- curation_rows(c("gbif:1", "remove"), c("gbif:4", "reassign", "vitis_arizonica"))
  reviewed <- data.frame(record_id = c("gbif:2", "gbif:4"), concept_id = "vitis_californica",
                         curator = "tester", review_date = c("2026-09-01", "2026-10-02"))
  cur <- apply_curation(r, log, test_index(), reviewed)
  # gbif:4 was signed off as californica, then moved: its decision stands
  expect_equal(cur$records$review_status, c("decided", "reviewed", "unreviewed", "decided"))
  # a record signed off under another concept is proposed again
  moved <- transform(reviewed, concept_id = "vitis_arizonica")
  expect_equal(review_status("gbif:2", "vitis_californica", log, moved), "unreviewed")

  q <- assign_fate(flag_duplicates(flag_coordinates(cur$records, square(-130, -110, 30, 45, "USA"),
                                                    tests = "seas")))
  s <- review_summary(q, test_index(), reviewed)
  cal <- s[s$concept_id == "vitis_californica", ]
  expect_equal(c(cal$n_points, cal$n_decided, cal$n_reviewed, cal$n_unreviewed), c(3, 1, 1, 1))
  expect_equal(cal$last_review_date, "2026-10-02")
})

test_that("the review log round-trips", {
  project <- list(name = "p", dir = withr::local_tempdir())
  expect_equal(nrow(read_reviewed(project)), 0)
  append_reviewed(project, c("gbif:1", "gbif:2"), "vitis_californica", "A. Curator")
  expect_equal(read_reviewed(project)$record_id, c("gbif:1", "gbif:2"))
})
