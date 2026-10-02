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

## Open

- **Data location.** Provisional: `data/` in the repo, git-ignored, unless
  `SDM_GAP_DATA_ROOT` is set. Still to decide where it lives long term and
  whether the ~45 GB of layers are copied from the old repo or referenced in
  place.
- **Genesys login** for non-interactive use needs a registered API client.
- **Old-repo conventions not in `GapAnalysis`**: the under-8-points buffer
  branch, exact cell-area sums, divide-by-3 when a component is missing. Each
  needs "move upstream" or "drop". Needs a function-by-function read of 2.1.0.
- **GRIN vs Genesys overlap.** De-duplication key (institute code + accession
  number) and which source wins.
- **GBIF `LIVING_SPECIMEN`**: G or H?
- **Thinning method for large taxa** (spThin builds an all-pairs matrix).
- **Default method switches** and validation order: correctness fixes first,
  then full correlation pruning, thinning, spatial-block CV. Nothing becomes a
  default until run on all 40 Vitis taxa.
- **Name parser** for authored names and hybrid markers (replacing
  `parseVitisName()`).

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
