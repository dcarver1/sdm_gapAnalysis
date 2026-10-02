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
    fall in (user decision). A native-range table drafted from the Kew
    checklist is written as `native_range_draft.csv` for later refinement;
    nothing acts on it.
28. **What goes to git**: code, configs, `project.yml`, `overrides.csv`,
    `curation.csv`, the manifest. Not in git: all data, the taxonomy index
    (written beside each occurrence table instead of as a project snapshot),
    and `reviewed.csv`.
29. **Ecoregions come from the GapAnalysis Dataverse copy**
    (doi:10.7910/DVN/WTLNRG) via `fetch_ecoregions()`.

## Open

- **Climate and protected-area layers by download**: sources and resolution
  to be chosen (see the session notes of 2026-10-02); 86 GB free on the NAS.

- **Curation app at scale**: untested beyond 2,610 points; the largest taxa
  (about 22,000) may need WebGL rendering.

- **`aff.` / `cf.` records** are unresolved; cultivars count toward the species.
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
  branch, exact cell-area sums, divide-by-3 when a component is missing. Each
  needs "move upstream" or "drop". Needs a function-by-function read of 2.1.0.
- **Thinning method for large taxa** (spThin builds an all-pairs matrix).
- **Default method switches** and validation order: correctness fixes first,
  then full correlation pruning, thinning, spatial-block CV. Nothing becomes a
  default until run on all 40 Vitis taxa.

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
