# Method tests on the Vitis taxa (26 to 28 November 2026)

Each change from the modelling review was switched on by itself and compared
with the published method. Nothing here is a default: the recommendations at
the end are for the user to decide.

## What was run

- **Baseline**: the published method (`config/vitis40/published.yml`) on all
  39 taxa with records, from the old model-data file at 1 km. 36 are
  modelled, 2 use the buffer method, 1 has no distribution. No failures.
- **Five changes on all 39 taxa** (`config/vitis40/`): one presence per
  cell, feature classes by number of presences, at most one predictor per
  10 presences, full correlation pruning, at least 3 points for an ecoregion
  to join the natural area.
- **Four changes on a screening set of 16 taxa** (`config/vitis16/`):
  full-model threshold, target-group background, tuning of the
  regularisation multiplier and feature classes, a fixed set of eight
  predictors without VSURF. The user needed the machine back; a full run
  takes about six hours and up to 26 GB.
- **Two repeats of the baseline with other seeds**, on the 16 taxa.

The 16 are the four regression taxa and twelve spread evenly from the worst
to the best spatial-block AUC of the baseline, without the five largest taxa
(rotundifolia, riparia, aestivalis, mustangensis, tiliifolia), which take
more than half the run time. Six of the 16 are below 0.7 in the baseline,
about the share in the full set (16 of 36).

The measure is the AUC on spatial blocks: the presences are split into up
to five blocks by position, and each block is predicted by a model fitted
without it. It asks whether a model predicts places it has not seen. Tables:
`data/runs/vitis40_assessment/` and `data/runs/vitis16_assessment/`
(`tests/method_tests/assess.R`).

## Findings

### 1. The published validity rule passes every model

All 36 baseline models are valid by the published rule; the median test AUC
on random folds is 0.912. On spatial blocks the median is 0.736 and 16 of
36 are below 0.7. The rule does not separate good models from poor ones.

### 2. Poor transfer is not explained by sample size or range size

Across the 36 modelled taxa the rank correlation of spatial-block AUC with
the number of occupied cells is 0.18, and with distribution area -0.01.
Good and poor models occur at every size (mustangensis, 4,093 cells, 0.92;
x doaniana, 37 cells, 0.89; tiliifolia, 1,410 cells, 0.66; blancoi, 32
cells, 0.66).

### 3. The seed alone moves a taxon as much as any change does

The 16 taxa with two other seeds, against the baseline:

| | Seed 2 | Seed 3 |
|---|---|---|
| Mean change in spatial-block AUC | -0.009 | -0.006 |
| Taxa up / down by more than 0.02 | 3 / 6 | 3 / 3 |
| Taxa whose area changed more than 25 % | 2 | 1 |
| Final score, mean / largest change | 1.0 / 5.4 | 0.7 / 4.1 |
| Priority class changes | 1 | 1 |

A taxon's spatial-block AUC moves by 0.047 on average between seeds, and by
0.19 for peninsularis (0.77, 0.58, 0.58). Distribution area moves between
-24 % and +29 %. One run per setting cannot show an effect smaller than
this.

### 4. The changes, on the 16 taxa

| Change | Mean change in spatial-block AUC | Up / down by more than 0.02 | Area changed more than 25 % | Largest change in final score |
|---|---|---|---|---|
| One presence per cell | +0.000 | 3 / 3 | 1 | 5.6 |
| Predictor cap | -0.000 | 4 / 4 | 6 | 7.4 |
| Feature classes by count | -0.007 | 0 / 4 | 1 | 2.5 |
| Full pruning | -0.030 | 0 / 5 | 1 | 5.9 |
| Natural-area minimum (3 points) | -0.046 | 2 / 10 | 10 | 9.3 |
| Full-model threshold | 0 (same folds) | 0 / 0 | 2 | 5.1 |
| Target-group background | -0.040 | 0 / 11 | 9 | 6.1 |
| Tuning | +0.022 | 5 / 2 | 5 | 7.3 |
| Fixed predictor set | -0.002 | 4 / 5 | 11 | 7.2 |

On all 39 taxa the first five give the same picture: mean changes of
+0.004, +0.007, -0.004, -0.012 and -0.032.

- **One presence per cell, predictor cap, feature classes**: no effect
  that can be told from the seed.
- **Full pruning**: fewer predictors (median 9 against 13.5 on all taxa),
  and slightly worse; no taxon of the 16 improves.
- **Natural-area minimum**: 35 of 38 taxa lose at least one ecoregion; the
  median natural area keeps 75 % of its extent, and monticola and
  rufotomentosa keep about a quarter
  (`vitis40_assessment/natural_area_ecoregions.csv`). The AUC falls, but a
  smaller area puts the background closer to the presences, which lowers
  AUC by itself; the AUC cannot judge this change. Whether the ecoregions
  removed hold real range is a question for the maps and records.
- **Full-model threshold**: the folds are the same, so only the map
  changes, and by no more than a seed changes it.
- **Target-group background**: the only result outside the seed's range
  (none up, 11 down). It is also expected: background drawn from sampled
  places is harder to tell from presences. A lower AUC does not show a
  worse map; this needs a test that does not use the background (for
  example presences held out, scored against the area predicted).
- **Tuning**: the only positive mean, inside the seed's range, and
  optimistic because the settings are chosen on the blocks they are scored
  on. Most of it is one taxon (rufotomentosa, 0.38 to 0.56). What it chose
  is worth noting: 14 of 16 taxa took fewer feature classes than the
  published lqph, and 6 took the strongest regularisation offered (4).
- **Fixed predictor set**: five predictors after pruning (median) against
  15, no VSURF, and the same spatial-block AUC. The distributions are
  larger: median 1.32 times the baseline, 11 of 16 changed by more than a
  quarter.

### 5. What nothing fixed

Taking each taxon's best spatial-block AUC over the baseline and the five
full runs, 9 of 36 are still below 0.7.

### 6. Which part of the seed does it (29 November)

Finding 3 changed everything the seed touches at once. Here one part was
redrawn at a time over five seeds, for six taxa of the screening set
(rufotomentosa, x champinii, blancoi, peninsularis, munsoniana, simpsonii),
without projecting maps: area is the share of a fixed sample of 20,000
natural-area cells predicted present (`tests/method_tests/seed_parts.R`;
tables in `data/runs/vitis16_assessment/seed_parts/`). The base case gives
the baseline run's spatial-block AUC exactly for all six.

| Part redrawn | Spatial-block AUC, mean SD between seeds | Area, mean coefficient of variation |
|---|---|---|
| The spatial blocks only (the model is the same) | 0.036 | 0 |
| The background only | 0.027 | 11 % |
| The folds only | 0 | 8 % |
| The VSURF seed only | 0.010 | 2 % |
| Everything | 0.047 | 12 % |

- **Most of the movement in AUC is the test, not the model.** Redrawing
  the blocks alone moves peninsularis by 0.18 (its 0.19 in finding 3) and
  blancoi by 0.13. The comparisons of finding 4 were made on blocks that
  changed with the seed; within one seed every change had the same blocks,
  so those comparisons stand, but the "seed" yardstick of finding 3 is
  mostly this.
- **The background draw is the main source in the model itself**, for AUC
  and for area; the largest swing in area is rufotomentosa (17 presences),
  1.9 times between draws.
- **The folds move the area** by 4 to 17 % in the five smaller taxa (1 % in
  simpsonii, 303 presences), through the threshold and the fold median, and
  not the AUC, which is measured on its own models.
- **The VSURF seed changes nothing in four of the six**; only x champinii
  and rufotomentosa, the two with fewest presences, are affected.

What follows from it (decision 51): the blocks are now the same in every
run of a taxon and drawn five times, and averaging, where it is tested,
averages background draws and folds, with one predictor selection.

### 7. A background fixed by the seed (2 December)

The question came from the old pipeline (`cwr_wildgrapes`). A trial there
removed occurrence points lying in the sea. For *V. shuttleworthii* and
*V. labrusca* none of the removed points reaches the model, yet the scores
moved (in situ score -0.04 and +0.005): the published
`generateModelData()` calls `spThin::thin()`, discards the result, and then
draws the background from the random stream as the thinning left it, and
thinning uses a number of random values that depends on the points. The
user's direction: the background is at most 10,000 points set by the seed,
and each taxon takes its share of them in a fixed way.

Tested on the old pipeline, its code untouched: the driver is run with
`generateModelData()` replaced (`tests/method_tests/background_fixed_*`;
tables in `runs/background_fixed/` of the data root). The replacement draws
10,000 points in the natural area from seed 1234 alone, and the taxon takes
the first min(10,000, area in km2) of them. Each taxon was run with and
without the ocean rule from the same records.

| Taxon | Method | Background points the two runs share | In situ score, without / with the rule | Modelled range (km2), without / with |
|---|---|---|---|---|
| *V. shuttleworthii* | published code | 9,867 of 9,915 | 45.46 / 45.43 | 46,065 / 46,866 |
| | background from the seed | 9,918 of 9,918 | 45.48 / 45.48 | 46,542 / 46,542 |
| | background from the seed, random stream put back to where the published code would draw from | 9,918 of 9,918 | 45.410 / 45.415 | 46,830 / 46,639 |
| *V. labrusca* | published code | 9,727 of 9,735 | 38.04 / 38.05 | 248,151 / 245,638 |
| | background from the seed | 9,741 of 9,741 | 35.91 / 35.91 | 252,138 / 252,138 |

- **It does what was asked.** With the background from the seed, the two
  runs of each taxon are identical in every score, the range area and the
  AUC, to the last decimal.
- **Fixing the background is not enough by itself.** In the third row the
  background is identical but the stream after it still carries the
  thinning, so the folds differ and the range moves by 0.4 %. Every random
  step needs its own seed, not only the background. This repo already works
  that way: `background_points()`, the predictor selection and the folds
  each call `set.seed()` on entry, and thinning has its own seed, so the
  fault cannot occur here. No change is needed in this repo for that.
- **Draw only, the 11 taxa of the trial**: the natural area is the same
  with and without the rule in all 11, and the draw from the seed is then
  the same 10,000 points in all 11. With the published code 3 of the 11
  backgrounds differed (*V. rotundifolia* 196 points of 9,767).
- **Switching the draw is itself a redraw.** Against the registered result
  (same records, same predictors), the run with the background from the
  seed shares 7,960 of 9,741 background points for *V. labrusca* and its
  modelled range reaches one more ecoregion (16 instead of 15), none of it
  protected or collected: ERS in situ 100 to 93.75, in situ score 38.04 to
  35.91, combined 24.47 to 23.18, same priority classes.
  *V. shuttleworthii* moves by 0.02. This is the background noise of
  finding 6, not an effect of the method, but it means the old results
  cannot adopt the fixed draw without every modelled taxon shifting once.

Two further readings of "a fixed pool, then the taxon's share":

- **When the natural area itself changes**, a draw from the seed inside the
  taxon's own area is a new sample. *V. berlandieri*'s area went from 19 to
  9 ecoregions with its range list (1 December): the two backgrounds share
  0 of 10,000 points, under the published code and under the seeded draw
  alike. One regional stream of points that every taxon reads from, each
  taking the first 10,000 that fall in its area, keeps 7,174 of 10,000 (the
  new area is 72 % of the old). The equivalent here would be one random key
  per grid cell, set by the project seed, each taxon taking the cells with
  the lowest keys in its natural area: the sample is still a fair draw
  within the area, and the part of the area that does not change keeps its
  points. Not built.
- **A single pool of 10,000 for the whole region**, cut to each natural
  area, would leave most taxa too few: 17 points for *V. rubriflora*, under
  500 for 15 of the 39 taxa, 6,570 for *V. riparia*
  (`regional_pool.csv`). The pool has to be far denser than 10,000, with
  10,000 the most any taxon takes.

## Recommendations (for the user to decide)

1. **Judge validity on spatial blocks** (`model.validity.basis: spatial`,
   with `spatial_cv: true`). It changes no model; it stops the rule passing
   everything. The limit of 0.7 would mark 16 of 36 Vitis models invalid,
   so the limit and what an invalid model then does (flag or buffer) need
   deciding together.
2. **Do not adopt** feature classes by count, full pruning, one presence
   per cell or the predictor cap on this evidence: no gain that can be told
   from the seed, and full pruning is slightly worse.
3. **Leave undecided** the natural-area minimum and the target-group
   background: AUC cannot judge either. Both change the maps a great deal
   and need a different test, or the user's reading of the maps.
4. **Next test: reduce the dependence on the seed.** Area and score move
   with the seed by amounts that matter (up to 29 % and 5 points). Averaging
   several fits, or the ensemble of small models already proposed (change
   10), aims at this directly.
5. **Worth a proper test**: simpler models. Tuning chose them for most
   taxa, and a fixed set of five predictors did as well as fifteen chosen
   by VSURF. Needs several seeds per setting, and tuning scored on blocks it
   was not chosen on.
6. **Any further comparison uses at least three seeds per setting** on the
   screening set; a change that survives then runs on every taxon before it
   can become a default.
7. **Background set by the seed** (finding 7): already the case in this
   repo, where every random step is seeded by itself. To decide: whether to
   go one step further and key the background to the grid (one random key
   per cell for the project), so that a change to a taxon's natural area
   keeps the background of the part that did not change. In the old
   pipeline the fix is a line or two, but it redraws every modelled taxon's
   background once (up to 2 points on a final score in the two taxa
   tested), so it belongs with a full re-run, not with the corrigendum.

## Limits of this test

- One seed per change; three for the baseline, on 16 taxa only.
- The records are the old model-data file, not a fresh download; seven
  taxa's points differ slightly from the old run's
  (`docs/regression_published.md`).
- Spatial-block AUC with few presences is itself unstable: a block of a
  small taxon can hold a handful of points.
- The four changes run on 16 taxa say nothing about the five largest taxa.
- No test here scores the map itself against independent records.

## What went wrong on the way

- Projecting folds in forked workers hung for 11 hours (decision 48).
- Three wide-ranging taxa at once exhausted 47 GB; memory follows the size
  of the range, not the number of points. Mid-sized and large taxa now run
  one at a time in the full runs.
- Forked workers that died lost two of riparia's five spatial blocks
  without an error, and took the temporary folder with them, failing six
  taxa. Lost results are now recomputed and a failure is an error.
- The taxon report could not show a fixed predictor set; fixed.
