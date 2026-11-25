# Review of the modelling process

Written 2026-10-05 from the ten-taxon test run (`data/runs/test_ten`, United
States and Mexico at about 5 km). Nothing in the code was changed for this
review; the recommendations are for decision.

## Summary

The modelling stage runs reliably and repeatably, and the scoring is sound.
Its weaknesses are in how models are evaluated and how much they are asked to
learn from little data:

1. Random cross-validation overstates model skill, so the validity rule
   passes models that predict poorly outside the places they were trained on.
2. Most presence points are repeats of the same grid cell, so models are
   fitted to far fewer independent locations than the counts suggest.
3. Variable selection removes almost nothing, leaving many strongly
   correlated predictors; small taxa get as many predictors as points.
4. One or two stray points can add a whole ecoregion to the area a model is
   fitted and projected in.
5. For small taxa the threshold, and so the distribution, is unstable.

There are also two performance problems with simple fixes, and one data
artefact that silently drops coastal points.

## How this was assessed

- **Measured on the existing run**: duplicates per cell, correlation among
  the selected predictors, points per ecoregion, threshold spread, share of
  citizen-science records.
- **Experiments on seven taxa**: each was refitted three ways and scored by
  the run's random folds and by spatial blocks (4 or 5 blocks from k-means on
  the presence coordinates; a block's points and background are held out
  together).
  - A: as the run.
  - B: full correlation pruning (every predictor tested, not the top five).
  - C: B, plus one presence per grid cell.
- **Timing**: each step of the per-taxon run, for two taxa.

Limits of the experiments: one seed; the predictor ranking from the run was
reused rather than recomputed; in C the blocks differ from A and B because
the point set differs.

## Findings

### 1. Random folds overstate skill; the validity rule cannot see it

| Taxon | Presences | Random-fold AUC | Spatial-block AUC | Worst block |
|---|---|---|---|---|
| californica | 2,585 | 0.964 | 0.754 | 0.614 |
| monticola | 596 | 0.987 | 0.919 | 0.851 |
| rupestris | 237 | 0.878 | 0.594 | 0.564 |
| nesbittiana | 58 | 0.987 | 0.921 | 0.864 |
| × doaniana | 24 | 0.894 | 0.668 | 0.413 |
| jaegeriana | 16 | 0.835 | 0.550 | 0.004 |
| × champinii | 15 | 0.865 | 0.570 | 0.358 |

With random folds, a test point usually has training points in the same or
the next cell, so the test is close to a memory check. Under spatial blocks
four of the seven fall below the rule's own AUC limit of 0.7, three of which
the run reported as valid.

Two further things inflate the reported figure:
- **Variable selection sees all the data** before the folds are drawn, so
  the test points have already influenced the model.
- **Folds are not stratified.** They are drawn over presences and background
  together, so a fold can hold a single presence (× doaniana, jaegeriana);
  the jaegeriana fold AUCs range from 0.015 to 1.0.

The third condition of the validity rule, ASD15, was 0 for five taxa and
below 5 % for all ten against a limit of 10 %. It does not discriminate.

### 2. Most presences are repeats of a cell

| Taxon | Model points | Distinct cells | Repeats | Most in one cell |
|---|---|---|---|---|
| arizonica | 2,892 | 1,000 | 65 % | 82 |
| californica | 2,600 | 872 | 66 % | 130 |
| shuttleworthii | 717 | 375 | 48 % | 28 |
| monticola | 596 | 267 | 55 % | 48 |
| palmata | 263 | 202 | 23 % | 9 |
| rupestris | 237 | 153 | 35 % | 11 |
| nesbittiana | 58 | 17 | 71 % | 18 |
| × doaniana | 24 | 18 | 25 % | 3 |
| jaegeriana | 16 | 5 | 69 % | 10 |
| × champinii | 15 | 12 | 20 % | 3 |

Every repeat carries identical predictor values, so it adds weight, not
information. Two consequences:

- **The minimum for a model is counted on points, not places.** jaegeriana
  passed the 8-point minimum with 5 distinct locations.
- **Heavily visited cells dominate the fit.** In experiment C, keeping one
  presence per cell enlarged every distribution: californica by 20 %,
  monticola by 39 %, nesbittiana by 72 %, × champinii by 178 %.

The repeats follow from where people record. Human observations (mostly
iNaturalist) are 56 to 82 % of the model points for the four largest taxa,
and over 60 % of those taxa's points date from 2015 or later.

This matters more at 5 km than it would at 1 km, but it will not vanish at
1 km.

### 3. Variable selection removes almost nothing

The VSURF step ranked all 26 predictors for nine taxa and 25 for the tenth:
its thresholding drops nothing. The whole selection is therefore the
correlation pruning, which by the published rule tests only the top five.

| Taxon | Presences | Predictors kept | Pairs with r above 0.7 | Highest r |
|---|---|---|---|---|
| californica | 2,600 | 21 | 22 | 1.00 |
| arizonica | 2,892 | 20 | 10 | 0.98 |
| monticola | 596 | 19 | 19 | 0.99 |
| × doaniana | 24 | 21 | 50 | 1.00 |
| jaegeriana | 16 | 13 | 7 | 0.99 |
| × champinii | 15 | 10 | 0 | 0.67 |

Small taxa end up with about one presence per predictor, with all four
feature classes allowed from 13 presences. Maxent's own defaults are more
cautious: linear only below 10 presences, quadratic from 10, hinge from 15,
product from 80.

Full pruning (experiment B) cut the sets to 9 to 13 predictors and left the
random-fold AUC unchanged. Its effect on spatial-block AUC was mixed:

| Taxon | Predictors, A to B | Spatial AUC, A | Spatial AUC, B |
|---|---|---|---|
| californica | 21 to 13 | 0.754 | 0.821 |
| monticola | 19 to 9 | 0.919 | 0.861 |
| rupestris | 15 to 9 | 0.594 | 0.544 |
| × doaniana | 21 to 9 | 0.668 | 0.658 |
| nesbittiana | 11 to 10 | 0.921 | 0.922 |

So full pruning is the right clean-up, but it is not by itself an
improvement in skill. Two more observations:

- **Slope and both aspect layers survive every pruned set**, because they
  are uncorrelated with climate, not because they are useful. Pruning removes
  redundancy, never weakness. At 5 km, aspect is close to noise.
- **Class imbalance in the ranking step**: VSURF ranks predictors by telling
  presences from about 10,000 background points. With 16 presences that
  ranking is not reliable.

### 4. A stray point adds a whole ecoregion

The natural area is every ecoregion holding at least one point.

| Taxon | Ecoregions | Held by 1 or 2 points | Share of natural area |
|---|---|---|---|
| californica | 15 | 3 | 52 % |
| jaegeriana | 2 | 1 | 51 % |
| × doaniana | 5 | 3 | 44 % |
| monticola | 10 | 5 | 43 % |
| palmata | 23 | 10 | 43 % |
| rupestris | 17 | 4 | 26 % |

For five taxa, more than 40 % of the area the model is fitted and projected
in is there because of one or two records. That area supplies background
points, sets where a distribution can be predicted, and feeds the
denominators of the ecological scores.

The advisory outlier flag is no help in screening these: for rupestris it
flagged all 237 American model points, because the 944 European records
outnumber them.

### 5. Thresholds are unstable for small taxa

The distribution is the median prediction above the mean of the fold
thresholds.

| Taxon | Lowest fold threshold | Highest | Area at lowest / area at highest |
|---|---|---|---|
| arizonica | 0.304 | 0.321 | 1.1 |
| californica | 0.331 | 0.367 | 1.2 |
| rupestris | 0.284 | 0.368 | 1.5 |
| × champinii | 0.457 | 0.587 | 2.1 |
| × doaniana | 0.128 | 0.294 | 2.9 |
| jaegeriana | 0.043 | 0.500 | 21.3 |

For large taxa the choice barely matters. For small ones the distribution
area, and with it every geographic score, depends on which folds happened to
be drawn.

### 6. Invalid models are still scored

jaegeriana failed the validity rule and was scored from its model anyway,
because the published behaviour is to flag only. The setting to use the
buffer method instead exists (`model.validity.on_fail: buffer`).

### 7. Performance

Time per step, in seconds:

| Step | californica | monticola |
|---|---|---|
| Background points and predictor values | 660 | 52 |
| Maxnet folds | 204 | 94 |
| Variable selection | 77 | 93 |
| Records and natural area | 35 | 12 |
| Projection | 10 | 16 |
| Gap scores and layers | 11 | 7 |

- **Background sampling is the bottleneck, not modelling.** Drawing 10,000
  random points inside californica's ecoregion polygons took 508 s. Drawing
  10,000 random cells from the same area's raster took 1.7 s. Sampling cells
  is also the more defensible method, since every background point then has
  predictor values.
- **Folds run four at a time** for ten folds; the machine has 24 cores.
- **Taxa run one after another.**

### 8. Coastal points dropped by a data artefact

14,528 cells have climate values but no slope or aspect, because terrain is
derived from the cut elevation layer and edge cells lack a neighbour. Any
point in such a cell is dropped from the model: 65 of shuttleworthii's 717
points. The fix belongs in `fetch_worldclim()`.

## Recommendations

**Status, 2026-10-05:** the four fixes under "Fix, no method judgement
needed" are applied (see item 38 in `decisions.md` for the effect of each).
The eight method changes are not, and are listed in `decisions.md` under
Open.

### Fix, no method judgement needed

| | Change | Why |
|---|---|---|
| a | Sample background from grid cells of the natural area | 300 times faster for complex areas; no background point without predictor values |
| b | Fit all folds in parallel; run taxa in parallel | most of the remaining run time |
| c | Derive slope and aspect so coastal cells keep values | stops losing coastal points |
| d | Stratify folds so every fold has its share of presences | removes single-presence test folds |

Change (a) alters the random background, so scores will shift slightly.

### Method changes, in the order I would test them

Each can be a run setting, compared against the current run with
`compare_runs()`.

| | Change | Expected effect | Evidence |
|---|---|---|---|
| 1 | Report spatial-block AUC and apply the validity rule to it | honest validity; several current "valid" models would fail | finding 1 |
| 2 | One presence per cell; count the model minimum on distinct cells | larger, less sampling-biased distributions; jaegeriana to the buffer method | finding 2 |
| 3 | Act on an invalid model: buffer method | no scores from models known to be poor | finding 6 |
| 4 | Limit model complexity to the data: feature classes by presence count as Maxent does, and a cap on predictors relative to distinct presences | simpler, more stable small-taxon models | findings 3, 5 |
| 5 | Full correlation pruning; drop terrain layers below a resolution where they mean something | removes redundant and noise predictors | finding 3 |
| 6 | Require more than one or two points, or the expected range, before an ecoregion joins the natural area | natural area not set by stray records | finding 4 |
| 7 | Threshold from a single model fitted to all the data, with folds used only to evaluate | stable distributions for small taxa | finding 5 |
| 8 | Correct for sampling bias (background drawn where the genus has been recorded, or thinning) | counters the citizen-science concentration | finding 2 |

Changes 1 to 3 change which models are trusted without changing how they are
fitted, so they are the safest to adopt first. Changes 4 to 8 change the
models themselves and deserve the comparison.

### Leave as it is

- Maxnet, the fold-median ensemble, presences added to the background, and
  the logistic output: standard, and consistent with the published work.
- The 50 km buffer method for taxa too small to model.
- All scoring through `GapAnalysis`.
- Seeding: runs repeat to the sixth significant figure.

## What the experiments could not settle

- Whether full pruning or one-per-cell improves spatial skill: results were
  mixed across taxa, and a fair test needs the ranking recomputed for each
  variant and more than one seed.
- How much of this is specific to 5 km. Repeats per cell and the terrain
  layers will both look better at 1 km; the evaluation and natural-area
  findings will not change.
