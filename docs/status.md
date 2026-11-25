# Status

Updated 2026-11-25. A short account of where the work stands; the detail is
in the documents named.

## Done

| Stage | Result | Where |
|---|---|---|
| 0. Repository made safe | October work committed in five pieces; pushed to GitHub (`dcarver1/sdm_gapAnalysis`, public) | git history |
| 1. Published-method regression | Records, GapAnalysis scores and projection identical to `run09162026_1k` for the four baseline taxa; full pipeline within 1.2 points on final scores in the main run | `docs/regression_published.md` |
| 2. Audit of the old repository | Workflow, hard-coded taxa, dead code, manual steps, differences from GapAnalysis 2.1.0, gaps | `docs/old_repo_audit.md` |
| Proposals for GapAnalysis | Eight entries, each with an example and its effect on real taxa | `docs/gapanalysis_candidates.md` |

Tests: 177 pass. Nothing in `cwr_wildgrapes` or `~/work/GapAnalysis` was
changed.

## Findings to keep in view

- The published scoring is `limitByPoints = TRUE` and SRSin 0 when no point
  lies in the distribution. Neither is this repo's default.
- Distributions of nesbittiana and biformis are 10 to 24 % larger here than
  published, in every one of six seeds. Partly explained (folds and the
  threshold step; variable selection and background); not resolved.
- × champinii's in situ class rests on a single protected cell.
- In the old code, thinning was written but never applied, and the buffer
  method counted cells with no climate value.
- The legacy import reproduces the old model points for 32 of 39 taxa; seven
  differ and are not yet traced.

## The modelling algorithm (discussed 2026-11-25)

Question: is Maxent still the right model for this work?

Position reached: keep `maxnet` as the default. The weaknesses measured in
this repo (`docs/modelling_review.md`) are in how the model is fed and
judged, not in the algorithm: random folds overstate skill, most presences
repeat a grid cell, small taxa get about one predictor per point, and the
threshold is unstable for small taxa. Another algorithm would inherit all
four. The basis for "still defensible" is recalled from the literature
(Valavi et al. 2022; Renner and Warton 2013; Breiner et al. 2015) and has
not been checked against the sources.

Additions worth testing after the eight pending method changes, in the same
one-at-a-time way on all 40 taxa:

| | Change | Aimed at |
|---|---|---|
| 9 | Tune the regularisation multiplier and feature classes per taxon, scored by spatial blocks | the fixed multiplier of 1 |
| 10 | Ensembles of small models for taxa with about 10 to 30 points | over-fitted small taxa |
| 11 | Drop the VSURF step in favour of a short fixed predictor set and Maxent's own regularisation | a selection step that removes almost nothing |
| 12 | A second algorithm (down-sampled random forest) as a check on area, not a replacement | taxa where one model is not to be trusted alone |

Not proposed: deep-learning or joint species models (too little data per
taxon), or full multi-algorithm ensembles (more machinery, small gain).

**Can these run unattended?** Once each is a run setting, yes: a run is one
config and one command, taxa run in parallel, a failed taxon does not stop
the others, and `compare_runs()` gives the effect on every score. As of
today:

| Change | State |
|---|---|
| 3 (invalid model to buffer), 5 (full pruning), 8 in part (thinning) | already settings; can run now |
| 1, 2, 4, 6, 7 and the rest of 8 | need code, and a design agreed first |
| 9 to 12 | need code, and a design agreed first |

What cannot be automated is the judgement at the end: which change becomes
a default.

## Waiting on decisions

1. Each row of the upstream / keep / drop table (`docs/old_repo_audit.md`,
   section 4).
2. Which of the 19 gaps to close (section 5). Gaps 12 and 13 need settling
   before a 40-taxon legacy run.
3. For the full Vitis run: resolution; where the data root and layers live;
   whether it starts from the old model-data file or from fresh GBIF,
   Genesys and GRIN data.
4. Whether changes 9 to 12 join the list to test.

## Next

Stage 3: the 40-taxon run with the published settings, then the method
changes one at a time. Stage 4: a second genus.
