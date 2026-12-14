# Background fixed by the seed: generateModelData() of the old pipeline
# (cwr_wildgrapes, R2/modeling/generateModelData.R) with one change, for the
# test in docs/method_tests.md, finding 7. Sourced over the pipeline's own
# function by background_fixed_driver.R; the old repo is not edited.
#
# The published function draws the background from the random stream as the
# thinning call above it leaves it. spThin::thin() uses a number of random
# values that depends on the points, and its result is discarded, so removing
# a point that never reaches the model still moves the background.
#
# Here the background is a pool of `backgroundMax` points drawn in the natural
# area from `backgroundSeed` alone, and the taxon takes the first b_Number of
# them (all of them unless its natural area is under 10,000 km2).
#
#   backgroundMode "seeded"            the stream carries on from the draw, so
#                                      everything after it is fixed as well
#                  "seededKeepStream"  the stream is put back to where the
#                                      published code would have drawn from:
#                                      the background is fixed, what follows
#                                      (folds) still depends on the thinning
if (!exists("backgroundMode")) backgroundMode <- "seeded"
if (!exists("backgroundSeed")) backgroundSeed <- 1234
if (!exists("backgroundMax")) backgroundMax <- 10000
stopifnot(backgroundMode %in% c("seeded", "seededKeepStream"))
message("generateModelData(): background fixed by the seed (", backgroundMode, ")")

generateModelData <- function(speciesPoints, natArea, bioVars, b_Number) {
  # as published: the thinning runs and its result is not used
  sg <- speciesPoints[speciesPoints$type == "G", ]
  sh <- speciesPoints[speciesPoints$type == "H", ]
  if (nrow(sh) > 50) {
    thin1 <- spThin::thin(loc.data = sh,
                          lat.col = "latitude",
                          long.col = "longitude",
                          spec.col = "taxon",
                          thin.par = 5,
                          reps = 5,
                          locs.thinned.list.return = TRUE,
                          write.files = FALSE,
                          write.log.file = FALSE)[[1]] |> row.names()
    shThin <- sh[as.numeric(thin1), ]
    sp1 <- bind_rows(sg, shThin)
  } else {
    sp1 <- speciesPoints
  }
  sp1 <- speciesPoints |>
    mutate("presence" = 1) |>
    dplyr::select(presence, type)

  # the change: a pool from the seed, then the taxon's share of it
  stream <- get(".Random.seed", envir = globalenv())
  set.seed(backgroundSeed)
  pool <- sf::st_sample(x = natArea, size = backgroundMax)
  if (backgroundMode == "seededKeepStream") assign(".Random.seed", stream, envir = globalenv())
  pool <- pool[seq_len(min(length(pool), floor(b_Number)))]

  bg1 <- pool |>
    sf::st_as_sf() |>
    mutate("presence" = 0) |>
    dplyr::select(presence, "geometry" = x) |>
    filter(!geometry %in% sp1$geometry)

  # as published from here
  d2 <- terra::extract(x = bioVars, y = vect(bg1), bind = TRUE) |>
    st_as_sf()
  drop2 <- st_drop_geometry(d2) |>
    complete.cases()
  d2 <- d2[drop2, ]
  d3 <- terra::extract(x = bioVars, y = vect(sp1), bind = TRUE) |>
    st_as_sf()
  drop3 <- st_drop_geometry(d3) |>
    complete.cases()
  d3 <- d3[drop3, ]
  bind_rows(d3, d2)
}
