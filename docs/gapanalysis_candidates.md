# Candidate changes to GapAnalysis

A running list of things found in this repo's work that suggest a change to
the `GapAnalysis` package. These are proposals for the package maintainer to
review. Nothing here is implemented in this repo's scoring: until a release
contains a change, the behaviour is either a setting here outside the scoring
code, or dropped (decision 2).

Line numbers refer to the **2.1.0 release** (`git show v2.1.0:R/<file>`), the
version this repo runs. The package repository's working copy is already at
2.1.1 (unreleased); where it already covers an entry, the entry says so.

Each example runs against the installed package with `terra` alone.

| # | Summary | Verdict | Effect on real taxa | Status |
|---|---|---|---|---|
| 1 | ERS counts neighbouring ecoregions that hold only edge cells of the distribution | deliberate difference; option exists (`limitByPoints`); default and an area-based guard worth a look | ERSex and ERSin down 7 to 30 points, one priority class changed | open |
| 2 | `SRSin` stops with an error when no point lies in the distribution | bug in 2.1.0; fixed in unreleased 2.1.1 | not met in the four regression taxa | open until released |
| 3 | A missing component is left out of the FCS mean; the old workflow divided by 3 | deliberate difference; with entry 2 fixed it stops arising for modelled taxa | not met in the four regression taxa | open |
| 4 | `GRSin` reports areas rounded to whole km2; `GRSex` does not | reporting inconsistency | none on scores; under 0.5 km2 in reported area | open |
| 5 | `SRSex` has a branch whose result is always overwritten | dead code, harmless | none | open |
| 6 | `ERSex` names its ecoregion count "Ecoregions with records" | misleading name | none on scores | open |
| 7 | One protected cell makes an ecoregion count as protected in `ERSin` (and one buffered cell as conserved in `ERSex`) | missing option (a minimum area or share) | × champinii: ERSin 66.7 or 100, FCSin UP or HP, combined HP or MP, depending on the seed | open |
| 8 | A taxon with no model (no usable coordinates) is scored on SRS alone | missing option in 2.1.0; `noModel` in unreleased 2.1.1 | novogranatensis and, in the published run, rufotomentosa: FCSex equals SRSex instead of a third of it | open until released |

---

## 1. ERS counts neighbouring ecoregions that hold only edge cells

Found 2026-11-25, published-method regression.

**The old workflow** counts, for both ERS scores, only the ecoregions of the
taxon's natural area: those holding at least one point
(`R2/gapAnalysis/ers_exsitu.R`, `ers_insitu.R`, with `natArea` from
`nat_area_shp()`).

**GapAnalysis 2.1.0** counts every ecoregion in which the distribution raster
has at least one cell (`ERSex.R` lines 89 to 97, `ERSin.R` from line 91),
unless `limitByPoints = TRUE` (`ERSex.R` lines 82 to 84), which restricts the
ecoregions to those holding a point. The option was added in 2.1.0 for exactly
this edge effect, and it defaults to `FALSE`.

A distribution raster that was masked to a set of ecoregion polygons still
has cells whose centres lie in the neighbouring ecoregion, because masking
keeps every cell a polygon touches. Each such neighbour then counts as an
ecoregion of the taxon, almost always one without germplasm.

**Example.**

```r
library(GapAnalysis); library(terra)
eco <- rbind(vect(ext(0, 1, 0, 1), crs = "EPSG:4326"), vect(ext(1, 2, 0, 1), crs = "EPSG:4326"))
eco$ECO_ID <- c("A", "B")
sdm <- rast(ext(0, 2, 0, 1), res = 0.1, crs = "EPSG:4326"); sdm[] <- NA
# the distribution fills A and spills one column of cells into B
sdm[cellFromXY(sdm, crds(as.points(crop(sdm, ext(0, 1.1, 0, 1)), na.rm = FALSE)))] <- 1
pro <- sdm; pro[] <- NA; pro[cellFromXY(pro, cbind(0.25, 0.55))] <- 1
occ <- data.frame(species = "t", latitude = c(0.55, 0.35, 0.75),
                  longitude = c(0.25, 0.45, 0.65), type = c("G", "H", "H"))
gb <- generateGBuffers("t", occ, 20000)
ERSex("t", sdm, occ, gb, eco, "ECO_ID")$results                        # 50, of 2 ecoregions
ERSex("t", sdm, occ, gb, eco, "ECO_ID", limitByPoints = TRUE)$results  # 100, of 1
ERSin("t", sdm, occ, pro, eco, "ECO_ID")$results                       # 50, of 2
ERSin("t", sdm, occ, pro, eco, "ECO_ID", limitByPoints = TRUE)$results # 100, of 1
```

Ten of the distribution's 110 cells lie in B.

**Effect on real taxa.** Scores computed by 2.1.0 from the old run's stored
distribution rasters (`run09162026_1k`), with the old points, ecoregions and
protected areas:

| Taxon | | Published | 2.1.0, default | 2.1.0, `limitByPoints = TRUE` |
|---|---|---|---|---|
| nesbittiana | ecoregions counted | 4 | 11 | 4 |
| | ERSex | 75.0 | 45.5 | 75.0 |
| | ERSin | 100.0 | 72.7 | 100.0 |
| | FCSc mean | 39.2 (HP) | 29.7 (HP) | 39.2 (HP) |
| biformis | ecoregions counted | 5 | 15 | 5 |
| | ERSex | 20.0 | 13.3 | 20.0 |
| | ERSin | 100.0 | 80.0 | 100.0 |
| | FCSc mean | 27.3 (HP) | 22.9 (UP) | 27.3 (HP) |
| × doaniana | ecoregions counted | 4 | 4 | 4 |
| × champinii | ecoregions counted | 3 | 3 | 3 |

The seven extra ecoregions of nesbittiana hold 276 of its 12,381 cells
(2.2 % of the area), none more than 0.9 %. The ten extra of biformis hold
2.7 %, the largest 1.2 %.

**Verdict.** A deliberate difference, and the option that removes it already
exists. Two things for the maintainer to consider:

- whether `limitByPoints = FALSE` should stay the default, given that the
  published Vitis method is the `TRUE` behaviour;
- `limitByPoints` also removes an ecoregion the model genuinely predicts but
  where nobody has collected, which is the kind of gap ERS is meant to show.
  A guard on the distribution itself (a minimum share of the distribution's
  area, or a minimum number of cells, before an ecoregion counts) would
  remove the edge cells without that side effect. This would be a missing
  option.

**In this repo:** `gap.limit_by_points` (already a run setting, default
`false`). `config/published.yml` now sets it to `true`.

## 2. `SRSin` stops with an error when no point lies in the distribution

Recorded as decision 35 on 2026-10-02; written up here 2026-11-25.

**The old workflow** computes `100 * (0 / 0)`, which is `NaN`
(`R2/gapAnalysis/srs_insitu.R`), and the FCS step then drops it and still
divides by 3 (entry 3), so the taxon is scored as if SRSin were 0.

**GapAnalysis 2.1.0** (`SRSin.R` lines 60 to 69) subsets the points to those
in the distribution and divides; with none, the function stops.

**Example.** With the objects of entry 1:

```r
far <- transform(occ, longitude = longitude + 1.2)   # no point in the distribution
SRSin("t", sdm, far, pro)
#> Error: missing value where TRUE/FALSE needed
```

**Effect on real taxa.** None of the four regression taxa meets it (the
fewest points in a distribution is 21). It was met in the test runs of early October
(decision 35), which is why this repo has a setting for it.

**Verdict.** A bug in 2.1.0. The unreleased 2.1.1 returns 0 in this case
(`SRSin.R` lines 82 to 91 of the working copy), which is also what the old
workflow amounts to.

**In this repo:** `gap.srs_in_without_points` decides, outside the scoring
code: `exclude` (the default: FCSin is the mean of GRSin and ERSin) or `zero`.
The default is not the published behaviour, which is `zero`;
`config/published.yml` now sets `zero`. When 2.1.1 is released the setting
and the package will both need a look so that they agree.

## 3. A missing component is left out of the FCS mean

Known since the handoff; written up here 2026-11-25.

**The old workflow** sums the components that exist and always divides by 3
(`R2/gapAnalysis/fcs_insitu.R`, `fcs_exsitu.R`:
`sum(c(srs, grs, ers), na.rm = TRUE) / 3`), so a missing component counts
as 0.

**GapAnalysis 2.1.0** takes the mean of the components that exist
(`FCSin.R` line 74, `FCSex.R` lines 73 to 75: `mean(..., na.rm = TRUE)`).

**Example.**

```r
srs <- list(results = data.frame(`SRS insitu` = NaN, check.names = FALSE))
grs <- list(results = data.frame(`GRS insitu` = 10, check.names = FALSE))
ers <- list(results = data.frame(`ERS insitu` = 50, check.names = FALSE))
FCSin("t", srs, grs, ers)$`FCS insitu`   # 30
sum(c(NaN, 10, 50), na.rm = TRUE) / 3    # 20, the old workflow
```

**Effect on real taxa.** Not met in the four regression taxa: every
component exists for each. To be measured on the 40 taxa in stage 3.

**Verdict.** A deliberate difference. For a modelled taxon the only
component that can be missing is SRSin (entry 2), so once `SRSin` returns 0
the two agree. For a taxon with no model, the unreleased 2.1.1 adds a
`noModel` argument that sets GRS and ERS to 0 and divides by 3, as the old
workflow does. Nothing further proposed; listed so the three cases are
checked together.

**In this repo:** nothing; the scores are GapAnalysis's.

## 4. `GRSin` reports rounded areas; `GRSex` does not

Found 2026-11-25, published-method regression.

**GapAnalysis 2.1.0** rounds the two areas in the `GRSin` results table to
whole km2 (`GRSin.R` lines 65 and 66). `GRSex` reports its areas unrounded.
The scores themselves are computed from the unrounded areas.

**Example.** With the objects of entry 1:

```r
GRSin("t", sdm, pro)$results   # Area of model km2 13539,    in protected areas 123
GRSex("t", sdm, gb)$results    # Area of model km2 13539.31, in G buffer 1107.766
```

**Effect on real taxa.** No score changes: GRSin agrees with the published
value to 13 decimal places for all four taxa. The reported protected area
differs from the published one by up to 0.39 km2 (biformis: 6,959.61 against
6,960).

**Verdict.** A reporting inconsistency. Small, but it means a metrics table
built from the package holds one area to the nearest km2 and the others in
full.

**In this repo:** `protected_area_km2` in the metrics table is the rounded
figure.

## 5. `SRSex` has a branch whose result is always overwritten

Found 2026-11-25, reading the function.

**GapAnalysis 2.1.0** (`SRSex.R` lines 40 to 50) sets `srs <- 100` when
there are G records and no H records, and then the next `if ... else`
assigns `srs` again in every case. The result is still right, because
`G / 0` is `Inf` and `min(100, Inf)` is 100. The old workflow has the same
code (`R2/gapAnalysis/srs_exsitu.R`).

**Example.**

```r
occ <- data.frame(species = "t", latitude = 1, longitude = 1, type = "G")
SRSex("t", occ)$`SRS exsitu`   # 100, from the second branch
```

**Effect on real taxa.** None. SRSex matches the published value exactly for
all four taxa.

**Verdict.** Dead code; an `else if` chain would state the intent.

## 6. `ERSex` names its ecoregion count "Ecoregions with records"

Found 2026-11-25, published-method regression.

**GapAnalysis 2.1.0** returns the number of ecoregions the distribution
occupies in a column named `Ecoregions with records` (`ERSex.R` line 149).
With the default `limitByPoints = FALSE` no record is involved: nesbittiana
gets 11, and records in 4. `ERSin` calls the same count
`Ecoregions within model` (`ERSin.R` line 120).

Also in 2.1.0, `ERSex` does not merge ecoregion features that share an id
before counting cells, where `ERSin` does (`ERSin.R` line 91); `ERSex` groups
by id afterwards, so the score is the same. The unreleased 2.1.1 merges in
both.

**Effect on real taxa.** None on scores.

**Verdict.** A misleading name; the same name as `ERSin` would do.

## 7. One cell decides whether an ecoregion counts as protected or conserved

Found 2026-11-25, published-method regression (six seeds of the full
pipeline).

**GapAnalysis 2.1.0** counts an ecoregion as protected when the protected
part of the distribution has at least one cell in it (`ERSin.R`, the
`totPro > 0` test after line 91), and as conserved ex situ when the buffered
part has at least one (`ERSex.R` lines 114 to 137). The old workflow does
the same (`R2/gapAnalysis/ers_insitu.R`, `ers_exsitu.R`), so this is not a
difference between the two; it is a property of the score that the
regression exposed. It is the same edge sensitivity as entry 1, on the
numerator.

**Example.** With the objects of entry 1, `pro` holds one protected cell of
the 110 in the distribution:

```r
ERSin("t", sdm, occ, pro, eco, "ECO_ID", limitByPoints = TRUE)$results   # 100
pro[] <- NA
ERSin("t", sdm, occ, pro, eco, "ECO_ID", limitByPoints = TRUE)$results   # 0
```

**Effect on real taxa.** × champinii occupies three ecoregions. In the
Tamaulipan Thorn Scrub its distribution has 2,647 cells, and in three of six
seeds exactly one of them is protected:

| Seeds | Protected ecoregions | ERSin | FCSin | FCSc mean |
|---|---|---|---|---|
| published, and seeds 1 to 3 | 2 of 3 | 66.7 | 22.6 (UP) | 45.6 to 46.1 (HP) |
| main run, seeds 4 and 5 | 3 of 3 | 100.0 | 33.7 (HP) | 51.4 to 51.6 (MP) |

One cell of about 0.75 km2 moves the in situ score by 11 points and the
combined priority class.

**Verdict.** A missing option: a minimum protected (or buffered) area, or
share of the taxon's distribution in the ecoregion, before the ecoregion
counts. Taxa in few ecoregions are the ones exposed.

**In this repo:** nothing; the scores are GapAnalysis's.

## 8. A taxon with no model is scored on SRS alone

Found 2026-11-25, audit of the old repo. Extends entry 3.

**The old workflow** gives a taxon that has records but no usable
coordinates a full set of scores: GRS and ERS are missing or 0, in situ
scores are 0, and both final scores divide by 3
(`fcs_exsitu(noModel = TRUE)`: `FCS = SRS / 3`; `fcs_insitu(noModel = TRUE)`;
driver `run_round2_20260916.R`, the "no usable coordinates" branch).

**GapAnalysis 2.1.0** has no path for such a taxon. `GRSex`, `ERSex` and the
in situ functions need a distribution raster. If `FCSex` is given no GRS and
ERS, the mean is taken over what is left (`FCSex.R` lines 73 to 75), so the
final score equals SRSex.

**Example.**

```r
library(GapAnalysis)
occ <- data.frame(species = "t", latitude = NA_real_, longitude = NA_real_,
                  type = c("G", "H", "H"))
s <- SRSex("t", occ)                       # SRS exsitu 50
FCSex("t", s, NULL, NULL)$`FCS exsitu`     # 50, class MP
s$`SRS exsitu` / 3                         # 16.7, class UP: the old workflow
```

**Effect on real taxa.** Two Vitis taxa: novogranatensis (one record, no
coordinates; SRSex 0, so 0 either way) and, in the published run,
rufotomentosa (2 G records, no H, no coordinates: SRSex 100, so FCSex 33.3
in the old workflow against 100 by the 2.1.0 mean).

**Verdict.** A missing option in 2.1.0. The unreleased 2.1.1 adds
`noModel` to `FCSex` and `FCSin` (GRS and ERS set to 0, mean of three) and
`sdm = NULL` to `SRSin`, `ERSin` and `ERSex`, which is the old behaviour.

**In this repo:** a taxon with no model points gets SRSex and no final
scores (`method` `none`). Left as it is until a release has `noModel`; it is
on the gaps list of `docs/old_repo_audit.md`.
