# MICRO-TRACE v2

**Microbiome-Informed Temporal and Reliable Analysis for Calprotectin Estimation.**

MICRO-TRACE v2 is a leak-free, participant-grouped evaluation of whether stool shotgun metagenomics forecasts
intestinal inflammation (next-visit faecal calprotectin, FC) beyond today's FC, on the longitudinal IBDMDB/HMP2
cohort. The primary population is IBD only (Crohn's disease and ulcerative colitis): 56 development and 13 sealed
test participants. The main result is a rigorous negative result: no microbiome arm beat the clinical-only arm, a
simple calprotectin-based autoregressive model with horizon had the lowest development error, within-participant microbial
markers were few and method-sensitive, and the participant-grouped conformal intervals had adequate average coverage but were too
wide to be informative at the clinical cutoffs. The project makes no flare-prediction claim and nothing here is for
clinical use (research use only).

Provisional title: *Does stool metagenomics forecast intestinal inflammation beyond today's faecal calprotectin? A
leak-free longitudinal evaluation of the IBDMDB/HMP2 cohort.* (working title; see `docs/manuscript/manuscript.md`).

## The three questions

- **C1** Does stool metagenomics add forecasting value for next-visit FC beyond today's FC? Comparators: persistence,
  LAD AR(1), LAD AR(1)+horizon. Arms: M1, M1+seq, M1_traj, M2-M5, with nested model-family selection. A new-flare
  endpoint among participants not in active flare is also reported. MicroTrace-Attn is a secondary comparison only.
- **C2** Within-participant microbial and pathway markers of same-visit inflammation (pure-Python REML mixed models,
  within/between decomposition, BH-FDR, robustness checks); species-stratified pathway attribution (RQ2b) and an
  exploratory GEE (RQ2c).
- **C3** Participant-grouped out-of-fold cross-conformal intervals targeting 90% participant-weighted coverage, with
  usefulness assessed at 50 and 250 ug/g (variants U0, U2, U3).

C4 (dietary decision support) is deferred and is not part of this paper.

## Headline results

All numbers below are copied from the manuscript abstract (`docs/manuscript/manuscript.md`); the tables and figures
are in `docs/manuscript/tables/` (Tables 1-4) and `docs/manuscript/figures/` (Figures 1-4), generated from committed
outputs by `micro_trace/src/micro_trace/reporting/build_manuscript_assets.py` (provenance:
`docs/manuscript/assets_provenance.json`).

- C1: no microbiome arm beat clinical-only M1 (lowest Holm p 0.296). M1 was worse than LAD AR(1) (delta MAE -0.013,
  Holm p 0.008) and LAD AR(1)+horizon (-0.018, Holm p 0.008). The final model was LAD AR(1)+horizon (pooled
  out-of-fold MAE 0.257). On the test set (post hoc) all five suite members were within 0.004 MAE.
- C2: one marker passed FDR on development (*Ruminococcus bicirculans*, beta -0.086, FDR 0.035); it was
  method-sensitive and its post hoc test estimate was near zero (-0.004). No pathway hit, so RQ2b was not run.
- C3: participant-weighted coverage 0.927 (development) and 0.965 (test, post hoc); 72% of intervals spanned both 50
  and 250 ug/g. The scale-based variants (U2, U3) were dropped by the pre-specified gate.
- The test set is small (13 participants, 55 pairs) and cannot exclude a moderate benefit.

## Test-set record (read this before citing any test number)

The frozen test run (commit `5ec0089`, manifest sha256 `43c5c743...`) crashed before writing results (a missing
age value in the C3 subgroup audit). All test numbers in the paper therefore come from post hoc reruns with
byte-identical fitted models but some analysis code changed after the freeze (manuscript section 2.6): post hoc run 1 (commit `c8fa81c`) for C1 and C3, and post hoc run 3 (commit `50b3297`,
manifest sha256 `72d203eb...`) which reproduces C1 and C3 exactly and completes the C2 replication using a
within-participant estimator (the pre-specified mixed model was not estimable at 13 participants). Post hoc run 2 was
aborted. Records: `micro_trace/reports/test_v2/`, the four `micro_trace/reports/freeze_manifest*.json` files, the
`micro_trace/reports/unblinding_approval*.json` files and `.orchestrator/v2/decisions.md` (the latter is local
orchestration state and is git-ignored). The frozen protocol is `docs/MICRO_TRACE_Protocol_Amendment_1.md`.

## Repository map

- `micro_trace/` Python package, configs, tests and all generated reports. See `micro_trace/README.md`.
  - `micro_trace/src/micro_trace/{c1,c2,c3,evaluation,reporting,webapp,loading}` v2 analysis code.
  - `micro_trace/configs/` YAML configs, guild allowlist (`guilds_v2.yaml`), pathway labels.
  - `micro_trace/reports/{c1_v2,c2_v2,c3_v2,test_v2,freeze*}` v2 results; `reports/freeze_manifest*.json` freeze records.
  - `micro_trace/reports/reproducibility_manifest.json` machine-readable reproduction record.
- `docs/manuscript/` manuscript, tables, figures, checklists (TRIPOD+AI, STORMS, STROBE), declarations draft, cover letter.
- `docs/MICRO_TRACE_Protocol_Amendment_1.md` frozen scientific contract; `docs/MICRO_TRACE_Reframe_Plan.md` plan.
- `docs/project_notes/` bug log, ADRs (`ADR-001` to `ADR-019`), key facts, work log.
- `web/` the 3D site and simulator (see `web/README.md`).
- `DataSet/` (git-ignored) raw HMP2 downloads; `micro-trace-data/` (git-ignored) caches.
- `archive/`, `micro_trace/src/micro_trace/archive/` superseded v1 material. Reports at `micro_trace/reports/c1`,
  `c2`, `c3`, `feasibility` and the `MICRO_TRACE_C1_C2_C3_*` reports are v1 outputs or inputs to the caches, and are
  superseded by the `*_v2` directories.

## How to reproduce

Requirements: Python 3.13 (the package requires >=3.12) and [`uv`](https://docs.astral.sh/uv/). A 16 GB machine is
enough if heavy jobs are run one at a time with `--n-jobs 2` or `3`. Everything is run from `micro_trace/`:

```bash
cd micro_trace
uv sync --frozen --extra dev --extra neural --extra webapp
```

The core install is torch-free; `neural` (torch) is needed only for the secondary MicroTrace-Attn runs and `webapp`
only for the API. Then follow the ordered commands in `micro_trace/README.md` (cohort and cache build, pathway
labels, C1, C2, C3, freeze, locked test, cohort facts, manuscript assets, web export). The same list, with
package versions from `uv.lock`, is in `micro_trace/reports/reproducibility_manifest.json`. File checksums are in
`SHA256SUMS.txt` at the repository root. Fast checks that need no raw data:

```bash
cd micro_trace
uv run --frozen pytest -m "not requires_raw_data"
```

Important: the test set has already been opened. Rerunning the locked test is post hoc by definition and is guarded
(see `micro_trace/README.md`).

## Data access

The analysis uses the public IBDMDB / HMP2 data: the metadata file `hmp2_metadata_2018-08-20.csv`, the MetaPhlAn3
taxonomic profiles `taxonomic_profiles_3.tsv.gz` and the HUMAnN3 pathway abundances `pathabundances_3.tsv.gz`
(MGX release 2018-05-04), from the IBDMDB website (https://ibdmdb.org/results). Raw data are not in this repository.
Place them at:

- `DataSet/hmp2/metadata/hmp2_metadata_2018-08-20.csv`
- `DataSet/hmp2/products/HMP2/MGX/2018-05-04/taxonomic_profiles_3.tsv.gz`
- `DataSet/hmp2/products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz`

Pathway labels use the MetaCyc taxonomic-range field as redistributed in gapseq's `dat/meta_pwy.tbl` and the NCBI
taxonomy; the resulting labels are committed (`micro_trace/configs/pathway_taxonomic_labels.csv`), so these two sources
are needed only to regenerate them.

- Licence and terms of use of the HMP2 data, and whether participant-level derived values may be redistributed:
  [[OWNER: confirm the IBDMDB/HMP2 access terms and redistribution rules; not verified here]].
- Repository licence: [[OWNER: choose and state the licence for the code and documents]].

## Declarations

Ethics, funding, competing interests and AI-assistance statements are drafts in
`docs/manuscript/declarations_draft.md`, each unresolved item marked `[[OWNER: ...]]`.

## Citation

[[OWNER: citation, DOI/archive and release commit to be added once the paper and archive exist]]
