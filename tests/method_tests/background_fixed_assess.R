# Fixed-background test: tables for docs/method_tests.md, finding 7.
#
#   Rscript ~/work/sdm_gapAnalysis/tests/method_tests/background_fixed_assess.R <out dir>
# from the cwr_wildgrapes root (it reads that pipeline's run folders), after
# background_fixed_queue.sh and the ocean-rule trial runs.
#
# 1. pairs.csv       with / without the ocean rule, per taxon and method:
#                    background shared, predictors, scores
# 2. draws.csv       draw only, the 11 ocean-trial taxa: is the natural area
#                    the same with and without the rule, and is a draw from
#                    the seed then the same
# 3. area_change.csv draw only, a taxon whose natural area changed between two
#                    runs: how much of the background survives, for a draw
#                    from the seed within the taxon's own area and for one
#                    regional stream of points that every taxon reads from
# 4. regional_pool.csv what a single pool of 10,000 for the whole region
#                    would leave each taxon
suppressPackageStartupMessages({library(sf); library(dplyr); library(readr)})
options(width = 200)
out <- commandArgs(trailingOnly = TRUE)[1]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("R2/summarize/aggregateRuns.R")
current <- taxonomyUpdateStatus$updatedRun
published <- "run08282025_1k"
seed <- 1234; n_max <- 10000

path <- function(taxon, run, file) file.path("data/Vitis", taxon, run, file)
rd <- function(taxon, run, file) {
  f <- path(taxon, run, file)
  if (file.exists(f)) suppressWarnings(read_csv(f, show_col_types = FALSE)) else NULL
}
scores <- function(taxon, run) {
  ex <- rd(taxon, run, "gap_analysis/fcs_ex.csv"); ins <- rd(taxon, run, "gap_analysis/fcs_in.csv")
  cb <- rd(taxon, run, "gap_analysis/fcs_combined.csv"); gi <- rd(taxon, run, "gap_analysis/grs_in.csv")
  auc <- rd(taxon, run, "results/aucMetrics.csv"); top <- rd(taxon, run, "occurances/topVariablesData.csv")
  list(FCSex = ex$FCS, FCSin = ins$FCS, FCSc = cb$FCSc_mean, range_km2 = gi$SPP_AREA_km2,
       ATAUC = auc$ATAUC, category = cb$FCSc_mean_class,
       predictors = paste(sort(setdiff(names(top), c("presence", "geometry"))), collapse = " "))
}
pair <- function(taxon, method, without, with) {
  if (!file.exists(path(taxon, without, "gap_analysis/fcs_combined.csv")) ||
      !file.exists(path(taxon, with, "gap_analysis/fcs_combined.csv"))) return(NULL)
  a <- rd(taxon, without, "occurances/allmodelData.csv"); b <- rd(taxon, with, "occurances/allmodelData.csv")
  sa <- scores(taxon, without); sb <- scores(taxon, with)
  bga <- a$geometry[a$presence == 0]; bgb <- b$geometry[b$presence == 0]
  tibble(taxon, method, run_without = without, run_with = with,
         presences_without = sum(a$presence == 1), presences_with = sum(b$presence == 1),
         same_presences = setequal(a$geometry[a$presence == 1], b$geometry[b$presence == 1]),
         background_without = length(bga), background_with = length(bgb),
         background_shared = length(intersect(bga, bgb)),
         same_predictors = identical(sa$predictors, sb$predictors),
         FCSex_without = sa$FCSex, FCSex_with = sb$FCSex,
         FCSin_without = sa$FCSin, FCSin_with = sb$FCSin,
         FCSc_without = sa$FCSc, FCSc_with = sb$FCSc,
         range_km2_without = sa$range_km2, range_km2_with = sb$range_km2,
         ATAUC_without = sa$ATAUC, ATAUC_with = sb$ATAUC,
         # identical to the last decimal written (a range area can differ in its
         # last binary digit between two runs of the same model)
         identical_scores = isTRUE(all.equal(unlist(sa[1:5]), unlist(sb[1:5]), tolerance = 1e-9)))
}

## 1. with / without the rule, by method
ocean <- "run12012026_ocean_1k"
ocean_taxa <- basename(dirname(Sys.glob(file.path("data/Vitis", "*", ocean))))
ocean_taxa <- ocean_taxa[file.exists(path(ocean_taxa, ocean, "results/naturalArea.gpkg"))]
reference <- function(t) if (t %in% names(current)) current[[t]] else "run12012026_base_1k"
pairs <- bind_rows(
  lapply(ocean_taxa, function(t) pair(t, "published code", reference(t), ocean)),
  lapply(c("Vitis shuttleworthii", "Vitis labrusca"), function(t)
    pair(t, "background from the seed", "run12022026_exp_bgSeed", "run12022026_exp_bgSeedOcean")),
  list(pair("Vitis shuttleworthii", "background from the seed, stream put back",
            "run12022026_exp_bgKeep", "run12022026_exp_bgKeepOcean")))
write_csv(pairs, file.path(out, "pairs.csv"))
print(pairs |> select(taxon, method, same_presences, background_without, background_shared, same_predictors,
                      FCSin_without, FCSin_with, FCSc_without, FCSc_with, range_km2_without, range_km2_with,
                      identical_scores), n = 40)

# what switching the method costs: the registered result against the run with
# the background from the seed (same records, rule off)
switch <- bind_rows(lapply(c("Vitis shuttleworthii", "Vitis labrusca"), function(t) {
  p <- pair(t, "published code -> background from the seed", reference(t), "run12022026_exp_bgSeed")
  if (!is.null(p)) rename_with(p, \(x) sub("_without$", "_published", sub("_with$", "_seeded", x)))
}))
write_csv(switch, file.path(out, "switch.csv"))
if (nrow(switch)) print(switch |> select(taxon, background_shared, same_predictors, starts_with("FCS"), starts_with("range")), width = 200)

## 2. draw only: the 11 trial taxa
key <- function(pts) { xy <- st_coordinates(pts); paste(format(xy[, 1], digits = 15), format(xy[, 2], digits = 15)) }
draw <- function(area) { set.seed(seed); st_sample(area, n_max) }
nat <- function(taxon, run) st_read(path(taxon, run, "results/naturalArea.gpkg"), quiet = TRUE)
draws <- bind_rows(lapply(ocean_taxa, function(t) {
  a <- nat(t, reference(t)); b <- nat(t, ocean)
  same_area <- nrow(a) == nrow(b) && isTRUE(all.equal(st_geometry(a), st_geometry(b), check.attributes = FALSE))
  ka <- key(draw(a)); kb <- key(draw(b))
  message(t, ": drawn")
  tibble(taxon = t, ecoregions_without = nrow(a), ecoregions_with = nrow(b), same_natural_area = same_area,
         drawn = length(ka), shared = length(intersect(ka, kb)), identical_draw = identical(ka, kb))
}))
write_csv(draws, file.path(out, "draws.csv"))
print(draws)

## 3. a natural area that changed: V. berlandieri before and after its range list
t <- "Vitis berlandieri"; before <- "run11132026_1k"; after <- "run12012026_1k"
a <- nat(t, before); b <- nat(t, after)
km2 <- function(x) as.numeric(sum(st_area(x))) / 1e6
ka <- key(draw(a)); kb <- key(draw(b))
# the stored backgrounds of the two registered runs (published code)
ma <- rd(t, before, "occurances/allmodelData.csv"); mb <- rd(t, after, "occurances/allmodelData.csv")

# one regional stream: points uniform on the sphere over the box of every
# natural area, in blocks drawn from seed + block number. A taxon takes the
# first n_max that fall in its natural area, so two versions of an area share
# every point of the overlap that both reach.
all_runs <- lapply(sort(list.dirs("data/Vitis", recursive = FALSE, full.names = FALSE)), function(x) {
  run <- if (x %in% names(current)) current[[x]] else published
  if (file.exists(path(x, run, "results/naturalArea.gpkg"))) list(taxon = x, run = run)
})
all_runs <- Filter(Negate(is.null), all_runs)
areas <- lapply(all_runs, function(r) nat(r$taxon, r$run))
names(areas) <- vapply(all_runs, `[[`, "", "taxon")
box <- Reduce(function(p, q) c(xmin = min(p[["xmin"]], q[["xmin"]]), ymin = min(p[["ymin"]], q[["ymin"]]),
                               xmax = max(p[["xmax"]], q[["xmax"]]), ymax = max(p[["ymax"]], q[["ymax"]])),
              lapply(c(areas, list(a, b)), function(x) as.list(st_bbox(x)) |> unlist()))
block <- function(k, size = 2e6) {
  set.seed(seed + k)
  lon <- runif(size, box[["xmin"]], box[["xmax"]])
  lat <- asin(runif(size, sin(box[["ymin"]] * pi / 180), sin(box[["ymax"]] * pi / 180))) * 180 / pi
  cbind(lon, lat)
}
from_stream <- function(area, n = n_max, max_blocks = 40) {
  bb <- st_bbox(area); kept <- NULL; k <- 0
  while ((is.null(kept) || nrow(kept) < n) && k < max_blocks) {
    k <- k + 1
    xy <- block(k)
    xy <- xy[xy[, 1] >= bb[["xmin"]] & xy[, 1] <= bb[["xmax"]] & xy[, 2] >= bb[["ymin"]] & xy[, 2] <= bb[["ymax"]], , drop = FALSE]
    pts <- st_as_sf(as.data.frame(xy), coords = c("lon", "lat"), crs = st_crs(area))
    inside <- lengths(st_intersects(pts, area)) > 0
    kept <- rbind(kept, xy[inside, , drop = FALSE])
  }
  list(xy = kept[seq_len(min(n, nrow(kept))), , drop = FALSE], blocks = k)
}
sa <- from_stream(a); sb <- from_stream(b)
skey <- function(s) paste(format(s$xy[, 1], digits = 15), format(s$xy[, 2], digits = 15))
overlap_km2 <- km2(suppressWarnings(st_intersection(st_union(a), st_union(b))))
area_change <- tibble(
  taxon = t, run_before = before, run_after = after,
  ecoregions_before = nrow(a), ecoregions_after = nrow(b),
  area_km2_before = km2(a), area_km2_after = km2(b), overlap_km2 = overlap_km2,
  method = c("published code (stored runs)", "draw from the seed in the taxon's own area", "regional stream, first 10,000 in the area"),
  background_before = c(sum(ma$presence == 0), length(ka), nrow(sa$xy)),
  background_after = c(sum(mb$presence == 0), length(kb), nrow(sb$xy)),
  shared = c(length(intersect(ma$geometry[ma$presence == 0], mb$geometry[mb$presence == 0])),
             length(intersect(ka, kb)), length(intersect(skey(sa), skey(sb)))),
  stream_blocks = c(NA, NA, max(sa$blocks, sb$blocks)))
write_csv(area_change, file.path(out, "area_change.csv"))
print(area_change, width = 200)

## 4. one pool of 10,000 for the whole region
region_km2 <- km2(st_union(do.call(c, lapply(areas, function(x) st_union(st_geometry(x))))))
regional <- tibble(taxon = names(areas), natural_area_km2 = vapply(areas, km2, 0)) |>
  mutate(share_of_region = natural_area_km2 / region_km2,
         points_from_one_pool = round(n_max * share_of_region),
         points_now = pmin(n_max, floor(natural_area_km2))) |>
  arrange(natural_area_km2)
write_csv(regional, file.path(out, "regional_pool.csv"))
message("region (union of the natural areas): ", round(region_km2), " km2")
print(regional, n = 50)
