# Regression against the published Vitis results

Run 2026-11-25. A correctness test of this repo only: nothing here feeds the
Vitis paper, and the old repository (`cwr_wildgrapes`) was read, never
written.

Baseline: run `run09162026_1k` of the old repo, taxa nesbittiana, biformis,
× doaniana and × champinii, at 30 arc-seconds (about 1 km). Config:
`config/published.yml`, project `vitis_published`. GapAnalysis 2.1.0.

## Result in short

| Tier | What is compared | Result |
|---|---|---|
| Records | counts and model points from the imported model-data file | identical for all four taxa |
| Scoring | GapAnalysis on the old run's stored distribution rasters | identical, with two settings set to the published behaviour |
| Projection | the old run's fitted models projected by this repo's code | identical, cell for cell |
| Full pipeline | this repo's own models, six seeds | final scores within 1.2 points of the published ones in the main run and 3.6 over all seeds, except where one cell flips a class (× champinii); two taxa have distributions 10 to 24 % larger than published in every seed |

## What was built

- `import_legacy_model_data()` (`R/legacy.R`) writes the old model-data file
  (`model_data20260820_taxonomyOnly.csv`) as an occurrence table, with the
  old driver's point rules as fates: one point per coordinate pair within G
  and within H, west of 0 and south of 70 degrees, a known state, and for a
  taxon with a listed range the states on its list. The rules and files are
  named in `projects/vitis_published/project.yml`.
- The old layers are registered in the manifest: the model-data file, the
  state lists, TNC ecoregions and the March 2023 protected-area raster as
  copies; the 18.6 GB climate stack as a link into the old repo.
- Two general additions: protected areas may be registered as a raster on
  the predictor grid, and `taxonomy.only` limits a run to named taxa.
- `tests/regression/`: `published_vitis.R` (the comparison),
  `published_projection.R`, `published_seed_spread.R`,
  `published_old_data.R`.

## Records

For all four taxa the record totals, G and H counts and the model points
(by record) equal those stored by the old run.

Across all 39 taxa of the file the model points equal the old run's for 32.
The seven that differ are not baseline taxa and are listed under "Open
questions" below.

## Scoring

Every score and count computed by GapAnalysis 2.1.0 from the stored
distribution rasters equals the published value (differences below 1e-12),
given:

- `gap.limit_by_points: true`. The published method counts only the
  ecoregions holding points. With the package default the ERS scores of
  nesbittiana and biformis fall by 7 to 30 points and biformis changes class
  (candidates entry 1).
- `gap.srs_in_without_points: zero` is the published behaviour; none of the
  four taxa meets the case (candidates entries 2 and 3).

Neither is this repo's current default. `config/published.yml` sets both.

The one remaining difference is in a reported figure, not a score: GRSin
reports its areas rounded to whole km2 (candidates entry 4).

Of the three known departures of the old code from GapAnalysis:

| Departure | Found here |
|---|---|
| Exact cell-area sums | no difference: areas and GRS agree to 1e-12 |
| Divide by 3 when a component is missing | not met by these four taxa |
| Buffer method under 8 points | not met by these four taxa |

## Projection

Given the old run's stored fold models and thresholds, `natural_area()` and
`project_sdm()` reproduce the stored median raster (largest difference 0)
and the stored distribution raster (no cell differs) for all four taxa. The
natural areas hold the same ecoregions.

So every deterministic step agrees. What follows differs only through the
steps that draw random numbers: the background sample, variable selection
and the folds.

## Full pipeline

Six runs (seeds 1234 and 1 to 5), four taxa each, about 7.5 minutes a run.
No failures; every model valid, as published.

Final scores, published against this repo:

| Taxon | Score | Published | Main run | Range over six seeds |
|---|---|---|---|---|
| nesbittiana | FCSex | 38.06 HP | 37.91 HP | 36.71 to 37.91 |
| | FCSin | 40.31 HP | 40.19 HP | 39.29 to 40.46 |
| | FCSc mean | 39.19 HP | 39.05 HP | 38.19 to 39.05 |
| biformis | FCSex | 14.26 UP | 14.62 UP | 14.16 to 14.85 |
| | FCSin | 40.34 HP | 40.40 HP | 40.04 to 40.40 |
| | FCSc mean | 27.30 HP | 27.51 HP | 27.15 to 27.55 |
| × doaniana | FCSex | 85.80 LP | 84.61 LP | 82.20 to 85.71 |
| | FCSin | 34.39 HP | 34.41 HP | 34.37 to 34.41 |
| | FCSc mean | 60.10 MP | 59.51 MP | 58.29 to 60.05 |
| × champinii | FCSex | 69.44 MP | 69.01 MP | 68.50 to 69.59 |
| | FCSin | 22.66 UP | 33.70 HP | 22.61 to 33.75 |
| | FCSc mean | 46.05 HP | 51.36 MP | 45.55 to 51.62 |

Identical in every run: all record counts, SRSex, ERSex, and ERSin for
three taxa. The full table of every metric per taxon is
`data/runs/regression_published/comparison.csv`; the per-seed range is
`seed_spread.csv` beside it.

### Differences and their explanation

| Difference | Size | Explanation | Status |
|---|---|---|---|
| × champinii ERSin, FCSin and combined class | ERSin 66.7 (published, three seeds) or 100 (three seeds); FCSin 22.6 UP or 33.7 HP; combined 46 HP or 51 MP | one protected cell among 2,647 in one of three ecoregions decides it (candidates entry 7) | explained; a weakness of the score, present in the old workflow too |
| Distribution area, nesbittiana | published 9,987 km2; here 11,571 to 12,334 (16 to 24 % larger, every seed) | thresholds here are lower (0.138 to 0.162 against 0.182). See below | **partly explained** |
| Distribution area, biformis | published 60,601 km2; here 66,395 to 71,204 (10 to 17 % larger, every seed) | thresholds here 0.227 to 0.290 against 0.301. See below | **partly explained** |
| Distribution area, × doaniana and × champinii | 0.97 to 1.31 and 0.92 to 1.15 times the published | the published value lies inside the seed range | explained: run-to-run variation |
| GRSex | nesbittiana 24.7 to 28.3 against 28.8; × doaniana 59.3 to 69.8 against 70.1; others inside the range | follows the distribution area: the germplasm buffers are fixed, the area they are divided by is not | follows from the rows above |
| GRSin, SRSin, points in distribution | within 0.7 points; one point in or out | follows the distribution | follows from the rows above |
| Variables selected | nesbittiana 11 to 16 against 10; biformis 11 to 18 against 11; others inside the range | the ranking changes with the seed, and the published top-five pruning rule keeps very different numbers depending on which of the first five survive | explained: run-to-run variation, large because of the rule |
| Background points | 10,000 against 9,695 to 9,972 | decision 38: background is drawn from cells that have every predictor, so none is lost | explained: deliberate |
| Mean and SD of test AUC | mean within 0.03; SD within 0.04 | folds are stratified (decision 38) and differ by seed | explained |
| ASD15 | all below 1 % against a limit of 10 % | decision 32: now a percentage; the rule never binds for these taxa | explained: deliberate |

### The larger distributions of nesbittiana and biformis

This is the one difference not fully explained. What the evidence shows
(`tests/regression/published_old_data.R`, cells relative to published):

| Refit | nesbittiana | biformis | × doaniana | × champinii |
|---|---|---|---|---|
| A: old model data, old variables; only folds and fitting are this repo's (3 seeds) | 1.03 to 1.10 | 1.06 to 1.20 | 1.01 to 1.03 | 0.94 to 1.05 |
| B: old model data; variables selected here (3 seeds) | 1.04 to 1.29 | 1.06 to 1.22 | 1.03 to 1.15 | 0.94 to 1.05 |
| Full pipeline: this repo's background as well (6 seeds) | 1.16 to 1.24 | 1.10 to 1.17 | 0.97 to 1.31 | 0.92 to 1.15 |

- It is not the scoring, the projection, the natural area or the points:
  those are identical.
- Some of it arises in the fold and threshold step alone (row A): on the old
  run's own data and variables, nine of nine refits of the first three taxa
  have a lower threshold and a larger distribution than published. Two
  things differ there from the old code: folds are stratified, and a tie
  between threshold candidates is settled by taking the first rather than
  one at random (decisions 32 and 38). I have not separated the two.
- More of it comes with this repo's variable selection and background
  sample (rows B and full pipeline), where more variables are usually kept.
- The published run is a single draw. Its own seed-to-seed spread is
  unknown, so "outside six of our seeds" is evidence of a shift, not proof.

Effect on the scores is small for these two taxa (under 1.4 points on any
final score in any seed), because the buffers and protected areas scale
with the distribution. It would
matter more for anything that uses the area itself.

## Open questions from this stage

- **Defaults.** `gap.limit_by_points` (false) and
  `gap.srs_in_without_points` (exclude) are not the published behaviour.
  Whether the defaults change is a decision for the 40-taxon run.
- **The threshold shift** above: separate stratified folds from the
  tie-break, on more taxa, in stage 3.
- **Seven taxa whose imported model points differ from the old run's**:
  acerifolia (2 fewer), baileyana (6), lincecumii (10), munsoniana (2),
  rufotomentosa (1), simpsonii (20 fewer, 1 more) and novogranatensis (its
  one point). The state lists were edited in the old repo after the run
  (rows added for lincecumii, munsoniana, rufotomentosa and simpsonii), and
  shuttleworthii's stored run holds 660 records against 936 in this file, so
  some stored runs predate this input. To settle before the 40-taxon run.
- **Pooled species.** The import removes same-coordinate points within a
  record's own taxon; the old driver did it after pooling cinerea and
  aestivalis with their varieties. Not yet compared.
- **Cost of checking inputs.** `input_path()` re-reads the whole file to
  verify its checksum on every call: 80 seconds for the climate stack, paid
  several times per taxon.
