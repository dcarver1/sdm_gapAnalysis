# Design decisions

Background: `cwr_wildgrapes/review/newRepo_handoff_20261002.md` (old repo is
read-only reference).

## Decided (2026-10-02)

1. **A repository, not a package.** Functions in `R/` are sourced
   (`targets::tar_source("R")`), wiring is in `_targets.R`, tests run with
   `Rscript tests/run_tests.R`. Reused for a new modelling project by adding a
   folder under `projects/`. (Revised 2026-10-02: no package, no CRAN.)
2. **`GapAnalysis` (>= 2.1.0) is the scoring method.** No score functions in
   this repo; fixes go upstream.
3. **`terra` only.** No `raster`. Regression is two-tier: gap metrics from the
   old run's stored SDM rasters must match the published values (or differ only
   where `GapAnalysis` 2.1.0 deliberately differs); the full pipeline matches
   within a stated tolerance, since the RNG stream will differ.
4. **Genus-agnostic from the start.** Nothing genus-specific in `R/`. Adding a
   genus means adding `projects/<genus>/`.
5. **Preprocessing is stage 1 of the same pipeline**, runnable on its own. Its
   product, the occurrence table, is versioned as its own dated artefact.
6. **QC is preprocessing; study extent is a run decision.**
7. **Sources: GBIF and Genesys by API, GRIN from a supplied file.** Other
   sources from the Vitis work are out of scope for now; each would be one
   `ingest_*` adapter.
8. **Taxonomic reference: WCVP (Kew) or World Flora Online**, chosen per
   project, both as static versioned copies. A user-supplied index file in the
   same schema is also accepted. No online name-resolution service and no GBIF
   backbone as a reference.
9. **Manual edits are an overrides file** applied on top of the generated
   draft, each with reason, decider and date. The generated draft is never
   hand-edited.
10. **Name matching reports what it did not capture**: unmatched names (with
    record counts, sources and nearest candidates) and concepts with no
    records.
11. **Variety roll-up defaults to off**, matching `GapAnalysis`
    (`species == taxon`, exact). The index records `parent_concept_id`; the run
    config can turn roll-up on for all or named concepts; outputs report direct
    and rolled-up counts separately.
12. **Records are flagged, never dropped.** `fate` and `flags` columns.
13. **One config per run**, copied into the run folder; outputs written
    atomically.

## Decided while building preprocessing (2026-10-02; review these)

14. **WCVP is read from Kew's static release**, not the `rWCVP` packages
    (`rWCVP` is not installable on R 4.6; `rWCVPdata` carries the 2024
    version). `fetch_wcvp()` downloads and registers the archive.
15. **Record type.** G = currently conserved ex situ; H = everything else.
    GRIN `INACTIVE` and Genesys `HISTORIC` accessions are H (as the old repo).
    GBIF `LIVING_SPECIMEN` is G by default (as the old repo), set per project
    with `sources.gbif.living_specimen_type`.
16. **Wild status** (as the old repo; user decision). Flagged `not_wild`:
    any GRIN record whose improvement status is not WILD, blank and UNCERTAIN
    included; Genesys SAMPSTAT >= 300 (999 and missing are kept). GBIF states
    no comparable status.
17. **Name matching order**: exact, autonym to its species when the
    reference does not list the autonym, then fuzzy (similarity >= 0.9, one
    best candidate). Homonyms are settled by authorship, then by preferring
    the accepted name. Names with `aff.`, `cf.` or a hybrid formula never
    match the plain species; cultivars do.
18. **Synonyms pointing outside the genus** keep their concept (e.g. a Vitis
    name accepted in Cissus) but are not modelled.
19. **De-duplication** covers GRIN vs US-institute Genesys records by
    accession number; GRIN is primary because Genesys returns no coordinates
    for those accessions. GBIF catalogue numbers are not compared.
20. **Coordinate tests are CoordinateCleaner's, with its defaults**: equal,
    zeros, seas, countries, capitals, centroids, institutions, GBIF
    headquarters, outliers. Each failed test is its own flag. Sea and country
    tests use the manifested Natural Earth polygons. The country test applies
    only where the source states a country; the outlier test runs within a
    concept.
23. **Advisory flags** are recorded in `flags` but never change a record's
    fate (user decision): the outlier test, which flags range-edge records as
    readily as errors, and stated coordinate uncertainty in bands (over 1, 5,
    10, 25 km). A run can act on them later.
21. **`taxonomy.scope`** in a project limits which concepts are modelled; the
    index still covers the whole genus so other names are assigned correctly.

22. **Hybrid formulas are flagged `hybrid`** by rule and count toward
    neither parent (user decision). Named hybrids (`Vitis × champinii`) remain
    ordinary concepts. GBIF living specimens are G (user confirmed).

24. **Curator review is a local Shiny app** (`apps/curation`), modelled on
    the GAMMA map interface: select by click, polygon or rectangle; remove,
    restore, reassign, or withdraw. Decisions go to an append-only
    `projects/<name>/curation.csv` (record id, action, reason, curator, date)
    and are applied by the pipeline as flags. `curator_removed` excludes;
    `curator_restored` overrides every automated excluding flag; a reassigned
    record is tested within its new concept. Only records with coordinates
    are shown.

25. **Curator time is protected.** Curation never deletes: decisions are
    flags applied on every rebuild, keyed to the stable record id. Review is
    tracked per record and concept in `projects/<name>/reviewed.csv`
    (signed off in the app). Each record's `review_status` is `decided`,
    `reviewed` or `unreviewed`; after a data or taxonomy change only
    `unreviewed` records (new, or moved to another concept) are proposed
    again. `review_summary.csv` reports progress per concept.

26. **All records are kept and counted** (user decision). Records without
    coordinates, or whose coordinates failed a test, still count toward the
    record totals that feed SRSex; only records that are not wild records of
    the taxon are uncounted (`uncounted_fates` in `R/metrics.R`).
    `record_counts.csv` reports both sets per taxon.
27. **Bounding feature for modelling stays the ecoregions** a taxon's points
    fall in (user decision). The expected range of each taxon is prefilled
    from the Kew checklist's distributions where it has them; otherwise it is
    for the user to supply, in `projects/<name>/expected_range.csv`
    (`write_expected_range()` starts that file). The table in force is
    written as `expected_range.csv`; nothing acts on it yet.
28. **What goes to git**: code, configs, `project.yml`, `overrides.csv`,
    `curation.csv`, `expected_range.csv`, the manifest. Not in git: all data,
    the taxonomy index (written beside each occurrence table), and
    `reviewed.csv`.
29. **Spatial layers are fetched for the project's region**
    (`region$extent` in `project.yml`; user decision):
    - ecoregions: RESOLVE Ecoregions 2017, global, one feature per `ECO_ID`
      (replaces the TNC layer GapAnalysis distributes; user decision);
    - climate: WorldClim 2.1 cut to the region, 26 predictors as in the old
      repo; the template uses 2.5 arc-minutes (about 5 km);
    - protected areas: WDPA polygons queried from UNEP-WCMC's web service
      for the region, status Designated/Inscribed/Established and realm
      Terrestrial/Coastal, dated by retrieval.
30. **`aff.` and `cf.` names are flagged `uncertain_identification`** and
    counted toward no taxon (user decision).

31. **Modelling and gap stage** (ported from the old repo, `terra` only):
    - model points: counted records with usable coordinates inside the
      project region; the rest get a run fate (`not_spatial`,
      `outside_region`, `thinned`);
    - natural area: the ecoregions holding at least one model point, cut to
      the region; the model is fitted and projected there;
    - background: one random point per km2 of natural area, up to 10,000;
    - variable selection: VSURF thresholding, then correlation pruning
      (|r| > 0.7; top five only, as published, unless `corr_pruning.full`);
    - maxnet with folds and feature classes set by the number of presences
      (3 / 6 / 10 folds), training presences added to the background;
    - distribution: median of the fold projections above the mean fold
      threshold, as 1 / NA;
    - validity: mean test AUC > 0.7, SD of test AUC < 0.15, ASD15 <= 10 %;
    - fewer than 8 model points: 50 km buffer round the points instead;
    - scores: every one computed by `GapAnalysis`; SRSex from all counted
      records, the rest from the model points.
32. **Departures from the old code in that port**:
    - ASD15 is a percentage. The old code compared a proportion (0-1) with
      10, so that condition could never fail.
    - The threshold tie-break is deterministic (the old code sampled one
      candidate at random).
    - Folds are redrawn only when one lacks presences; the old code retried
      the whole fit up to ten times.
    - The null-model AUC (nAUC, cAUC) is not computed: it was reported but
      never used, and needs the `dismo`/`raster` packages.
    - Variable selection indexes predictors by name (the old code's column
      offsets were off by one).
    - Protected areas are rasterised from current WDPA polygons on the
      predictor grid, cell-centre rule.
33. **Repeatability**: a taxon's seed is derived from the run seed and its
    concept id. Two runs of californica gave identical thresholds, gap
    scores and classes; only the mean and SD of test AUC differed, in the
    sixth significant figure.

34. **Fixes from the code review of 2026-10-02**: zero-record taxa score
    SRSex = 0; ASD15 uses the sample SD; the 8-point minimum is checked after
    points without predictor values drop out; upper-case variety names and
    the author abbreviation "f." parse correctly; a stale reassignment no
    longer cancels a removal; a run can read an existing occurrence table
    (`occurrence.read_version`); missing decision logs no longer stop the
    pipeline; failed or dropped taxa leave no old folder behind; a restore
    cannot make a record without coordinates a model point; provenance
    records uncommitted changes and more package versions; an empty model
    map falls back to the buffer method.
35. **SRSin with no point in the distribution**: GapAnalysis 2.1.0 stops with
    an error. The workflow now handles it (`gap.srs_in_without_points`,
    default leave it out of FCSin). Worth fixing upstream.
36. **User choices are settings, never code** (user decision). The record
    rules (living specimens, wild status, duplicates) moved from code into
    `project.yml`; `create_project()` starts a project from a template in
    which every unmade choice is `CHOOSE`, and `read_project()` refuses the
    project until none is left. `docs/choices.md` lists every choice.

37. **Ten-taxon test (2026-10-05)**, `projects/vitis_ten`, United States and
    Mexico at about 5 km: all ten taxa ran. Changes it prompted:
    - a taxon is refitted only when its own records, the model layers, the
      run settings or the code change;
    - each run config has its own pipeline store; `run_pipeline()` runs one;
    - `fetch_gbif()` refuses a name GBIF matches only to a genus (it would
      have requested the whole genus);
    - `fetch_genesys()` parses the reply itself: `genesysr` lost 210 of 365
      accessions to one unbalanced quote mark;
    - protected-area downloads can be simplified for large regions.

38. **Four modelling fixes applied (2026-10-05)**, each run separately on
    the ten taxa to see its effect (runs kept in `data/runs/`:
    `test_ten_baseline`, `test_ten_s1` to `_s3`, and `test_ten` as the final):
    - **Taxa in parallel** (`compute.taxon_workers`, via `crew`): results
      identical on all 350 metrics; 50 minutes down to 17.
    - **Stratified folds**: presences and background are each split evenly.
      Large taxa unchanged; small taxa steadier.
    - **Background drawn from grid cells** that have every predictor,
      weighted by cell area, without replacement: 17 minutes down to 8.
      At most one background point per cell, so a small natural area gets
      fewer than 10,000.
    - **Slope and aspect at coasts** (`fetch_worldclim()` build `b2`): the
      sea is taken as elevation 0 and elevation is read beyond the region
      edge. Cells with climate but no terrain: 14,528 to 0.
    Net effect against the baseline: nine taxa within 2 points on the
    combined score; jaegeriana (16 points in 5 cells) moved from high to
    urgent priority.
39. **At least two predictors are always kept** after selection: maxnet
    cannot fit one.

40. **Published-method regression (2026-11-25)**, `docs/regression_published.md`:
    - the old model-data file is imported by `import_legacy_model_data()`
      as an occurrence table, the old driver's point rules becoming fates
      (`legacy_*`: counted, not model points); rules and files are named in
      the project, not in `R/`;
    - the regression has its own project, `vitis_published`, on the old
      layers (TNC ecoregions, March 2023 protected-area raster, the old
      30 arc-second climate stack). `projects/vitis` is left for the fresh
      three-source work, its region and layers still to choose;
    - small old inputs are copied into the data root; the 18.6 GB climate
      stack is a link into the old repo. Provisional, until the data
      location is decided;
    - a project may register protected areas as a raster on the predictor
      grid; `taxonomy.only` limits a run to named concepts.
41. **What the regression showed (2026-11-25)**, four baseline taxa:
    records, GapAnalysis scores from the stored distribution rasters, and
    the projection of the stored models are all identical to the published
    run. The full pipeline gives final scores within 1.2 points in the main
    run. Two things are not explained away: distributions of nesbittiana and
    biformis 10 to 24 % larger than published in all six seeds, and
    x champinii's in situ class resting on one protected cell.
42. **The published scoring options** are `gap.limit_by_points: true` and
    `gap.srs_in_without_points: zero`; `config/published.yml` sets both.
    The defaults (`false`, `exclude`) are unchanged: see Open.
43. **Proposals for GapAnalysis are kept in
    `docs/gapanalysis_candidates.md`** (user decision, 2026-11-25), added as
    found and listed first at every checkpoint. They are proposals for the
    maintainer: nothing of the package's scoring is copied, patched or
    reimplemented here, and the minimum version is raised only after a
    release.
44. **Scope (user decision, 2026-11-25)**: the Vitis paper stays entirely in
    the old repo; this repo is for future genus-level assessments and has
    one user for now. The API data capture (GBIF, Genesys, reference lists)
    is the part to keep genus-agnostic, non-interactive and documented for
    others later.

45. **Old repository audited (2026-11-25)**, `docs/old_repo_audit.md`:
    `global.R`, the driver and the 53 files of `R2/`, read only. It holds
    the recommendations (move upstream, keep as a setting, drop) for each
    difference from GapAnalysis 2.1.0, and the list of what the old code
    handles that this repo does not. The recommendations await the user's
    decisions. Two old behaviours it brought out: thinning was coded but
    never applied, and the buffer method counted cells without climate
    values.
46. **Method changes are built as settings, all off (2026-11-26)**: one
    presence per cell, feature classes by count, a cap on predictors, full
    pruning (existing), a minimum of points per natural-area ecoregion, the
    full-model threshold, target-group background, tuning of the
    regularisation multiplier and feature classes, a fixed predictor set,
    and validity on spatial-block AUC (`config/default.yml`, `docs/choices.md`).
    With all of them off the four regression taxa give the same 144 metrics
    as before the code was added. Each is run on the Vitis taxa as its own
    config under `config/vitis40/`, against `vitis40_published`
    (`tests/method_tests/`); none is a default (decision on defaults waits
    for the user).
47. **Provisional choices for the 40-taxon method runs (2026-11-26, made
    while the user was away; to confirm)**: 1 km predictors (user decision);
    records from the legacy model-data import, so the baseline is the
    published points; the old 1 km layers referenced in place; 39 taxa (the
    fortieth, cinerea var. tomentosa, has no records in the import); runs in
    tiers by number of points so the largest taxa do not exhaust memory.
48. **Folds are projected in separate R processes, not forks.** A forked
    worker that calls GDAL can wait for ever on a lock (an 11-hour hang on
    2026-11-25). Fold fitting still forks: it does not touch rasters.
49. **Method tests run (2026-11-26 to 28)**, `docs/method_tests.md`: the
    baseline and five changes on all 39 taxa with records, four changes and
    two seed repeats on a screening set of 16 (`config/vitis16/`; the user
    asked for the smaller set to free the machine). Found: the published
    validity rule passes all 36 models while 16 are below 0.7 on spatial
    blocks; the seed alone moves a taxon's spatial-block AUC by 0.05 on
    average, its area by up to 29 % and its score by up to 5 points; no
    change tested gives a gain that can be told from that. No default was
    changed. A screening set is for choosing what to test further; a
    default still needs every taxon.
50. **A result lost by a forked worker is recomputed, never dropped**
    (`fork_lapply`): a worker that dies returns nothing with only a
    warning, which silently removed two of riparia's spatial blocks.
51. **Spatial blocks do not depend on the run seed, and are drawn five
    times (2026-11-30).** Redrawing the blocks alone moved a taxon's
    spatial-block AUC by up to 0.18 with the model unchanged
    (`docs/method_tests.md`, finding 6). The blocks are now seeded from the
    concept id (`block_seed()`), drawn `model.spatial_blocks.partitions`
    times (5), and the AUC is the mean over the partitions. Only the
    diagnostic changes (and tuning and `validity.basis: spatial`, which read
    it); spatial-block AUCs of runs before this date are not comparable
    with later ones. Tuning draws the blocks once, to keep its grid
    affordable.
52. **Next round of method tests, agreed with the user (2026-11-30)**:
    averaged fits (`model.replicates`: several background draws, each with
    its own folds, one predictor selection), the ensemble of small models
    (`model.small_models`, on every taxon of the screening set, not only
    the small ones: the user's choice), and simpler models (a fixed
    predictor set, linear and quadratic features with regularisation 2,
    both, and tuning scored on blocks it was not chosen on). All are
    settings, off by default. They are screened without projecting maps
    (`tests/method_tests/screen.R`: spatial-block AUC, and area from a
    fixed sample of cells), with five seeds a setting (three for nested
    tuning) on the 16 taxa. What survives goes through the pipeline with
    three seeds on the 16, then every taxon, before it can be a default.
    The ensemble is built from my recollection of Breiner et al. (2015),
    not checked against the paper.
53. **Stage 4 genus: Cucurbita** (user, 2026-11-29). Not started.

## Open

- **Default scoring options** (from the regression): `gap.limit_by_points`
  and `gap.srs_in_without_points` default to values that are not the
  published behaviour. Decide with the 40-taxon run.
- **Threshold shift against the published run**: on the old run's own data,
  this repo's folds and threshold step give lower thresholds for three of
  four taxa. Separate stratified folds from the deterministic tie-break.
- **Seven taxa whose imported model points differ from the old run's**
  (acerifolia, baileyana, lincecumii, munsoniana, rufotomentosa, simpsonii,
  novogranatensis), and same-coordinate removal for the pooled species.
  Settle before the 40-taxon run.
- **`input_path()` verifies a checksum on every call**: 80 seconds for the
  30 arc-second climate stack, several times per taxon.


- **Method changes awaiting a decision** (from the modelling review of
  2026-10-05, `docs/modelling_review.md`, which holds the evidence). Kept
  here so the list is not lost; none is applied:
  1. Report spatial-block AUC and apply the validity rule to it.
  2. One presence per grid cell; count the model minimum on distinct cells.
  3. Send invalid models to the buffer method (`on_fail: buffer`).
  4. Match model complexity to the data: feature classes by presence count
     as Maxent does, and a cap on predictors relative to distinct presences.
  5. Full correlation pruning; drop terrain layers at coarse resolution.
  6. Require more than one or two points, or the expected range, before an
     ecoregion joins the natural area.
  7. Take the threshold from one model fitted to all the data, with folds
     used only to evaluate.
  8. Correct for sampling bias (background where the genus has been
     recorded, or thinning).

- **Further modelling changes proposed 2026-11-25**, to test after the eight
  above (see `docs/status.md`; none is built, none is agreed): 9. tune
  regularisation and feature classes per taxon; 10. ensembles of small
  models for taxa with about 10 to 30 points; 11. drop VSURF for a short
  fixed predictor set; 12. a second algorithm as a check. `maxnet` stays
  the default algorithm.

- **Small taxa are over-fitted** under the published pruning rule (13
  predictors for 16 points in jaegeriana) and an invalid model is still
  scored. Decide on full pruning, a predictor cap, and `on_fail: buffer`.
- **Naturalised records outside the native range** (944 European rupestris
  points) count as reference records. Applying the expected range would
  exclude them.
- **A taxon's result depends on the project region** where the box clips its
  ecoregions (californica: 91,101 km2 in a California box, 113,893 km2 in a
  continental one).

- **Per-run HTML report**: not built yet (the per-taxon report is, in
  `reports/taxon.Rmd`; it has not been checked in a browser by its author).
- **Thinning and full correlation pruning** are implemented as switches, off
  by default; not yet evaluated in this repo.

- **Model resolution**: the template uses about 5 km; production
  resolution (1 km in the old repo) and the data location are undecided.
- **WDPA sites held only as points** are not fetched.
- **Curation app at scale**: untested beyond 2,610 points; the largest taxa
  (about 22,000) may need WebGL rendering.

- **Cultivar-named records** count toward the species.
- **Herbarium duplicates within GBIF** (one collection held by several
  herbaria) are not detected.
- **GBIF's country code is derived from the coordinates**, so the
  country-mismatch check cannot catch errors in GBIF records.

- **Data location.** Provisional: `data/` in the repo, git-ignored, unless
  `SDM_GAP_DATA_ROOT` is set. Still to decide where it lives long term and
  whether the ~45 GB of layers are copied from the old repo or referenced in
  place.
- **Genesys login** for non-interactive use needs a registered API client.
- **Old-repo conventions not in `GapAnalysis`**: the under-8-points buffer
  branch and divide-by-3 when a component is missing each need "move
  upstream" or "drop" (the audit; see `docs/gapanalysis_candidates.md`).
  Exact cell-area sums: the regression found no difference from 2.1.0.
- **Thinning method for large taxa** (spThin builds an all-pairs matrix).
- **Defaults after the method tests** (`docs/method_tests.md`,
  recommendations 1 to 6): validity on spatial blocks, and the limit and
  consequence that go with it; whether to drop the four changes that showed
  nothing; how to judge the natural-area minimum and target-group
  background, which AUC cannot; the next test (several fits averaged, or
  the ensemble of small models; simpler models), with at least three seeds
  per setting. Nothing becomes a default until run on all Vitis taxa.
- **Provisional choices of decision 47** await the user's confirmation.

## Test data

`projects/vitis_californica` is the single-species test project. GRIN is
registered (the old repo's 2023 genus export; 17 californica rows, 4 with
coordinates). GBIF was fetched 2026-10-02: DOI 10.15468/dl.zjknvu, 3,710
records, 2,613 with coordinates. Genesys was fetched 2026-10-02: 28
accessions from 9 institutes.

## Consequences to remember

- Fresh Vitis runs use three sources, not eleven, so they will not match the
  paper's occurrence data. The regression starts from the old model-data file.
- The published run lumped cinerea and aestivalis varieties in the driver;
  `config/published.yml` must enable roll-up for those two.
