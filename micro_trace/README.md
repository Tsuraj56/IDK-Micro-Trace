# micro_trace (MICRO-TRACE v2 analysis package)

Python package for the MICRO-TRACE v2 analysis: a leak-free, participant-grouped evaluation of whether stool
metagenomics forecasts next-visit faecal calprotectin (FC) on the IBDMDB/HMP2 cohort (C1 forecasting, C2
within-participant markers, C3 conformal intervals). Project overview, results and data access are in the
repository-root `README.md`; the frozen science is in `docs/MICRO_TRACE_Protocol_Amendment_1.md`. Research use only.

## Package layout (`src/micro_trace/`)

- `loading/` strict path resolution (`resolve_project_paths`), YAML and gzipped-TSV loaders, `safe_json_dump`.
- `c1/` `cohort.py` (cohorts and the 80/20 participant split), `features.py` (cleaned covariates, caches, trajectory
  store), `models.py`, `neural.py` (MicroTrace-Attn, needs torch), `run_c1_v2.py` (runner with nested family
  selection), `analyze_c1_v2.py` (development contrasts, final model, secondary analyses).
- `c2/` `pathway_labels.py` (MetaCyc range labels), `lme_signatures.py` (profile REML, within estimator),
  `run_c2_v2.py` (stages `rq2a`, `robustness`, `rq2b`, `rq2c`, `supplement`).
- `c3/` `conformal.py` (participant-grouped OOF cross-conformal), `run_c3_v2.py`.
- `evaluation/` `freeze.py` (dev-only freeze artifacts and manifest), `run_locked_test.py` (guarded test scorer).
- `reporting/` `cohort_facts.py`, `build_manuscript_assets.py` (Tables 1-4, Figures 1-4), `markdown_reports.py`.
- `webapp/` `export.py` (simulator bundle and site data), `simulator.py`, `api.py` (FastAPI).
- `cli.py`, `clinical/`, `integrity/`, `inventory/`, `longitudinal/`, `microbiome/`, `schema/`, `feasibility/`
  v1 audit and feasibility modules, kept because the cohort builders import them; `archive/` is superseded v1 code.
- `configs/` `c1_config.yaml` (paths, analysis switches), `schema_mapping.yaml`, `guilds_v2.yaml`,
  `pathway_taxonomic_labels.csv`. `tests/` unit and schema tests. `reports/` generated outputs.

## Environment

Python 3.13 (`.python-version`; `requires-python >=3.12`), dependencies pinned in `pyproject.toml` and locked in
`uv.lock`. Run everything from this directory.

```bash
uv sync --frozen --extra dev --extra neural --extra webapp
```

- core (no extra): numpy, pandas, scipy, scikit-learn, statsmodels, joblib, matplotlib, pyyaml; torch-free.
- `--extra dev`: pytest. `--extra neural`: torch 2.6.0, needed only for `--secondary attn`.
  `--extra webapp`: fastapi, uvicorn, httpx.
- Raw data: place the HMP2 files under `DataSet/hmp2/` at the repository root as listed in the root `README.md`
  (data access section). Caches are written to `micro-trace-data/` (git-ignored); the first commands create them.
- Memory and time: run heavy jobs one at a time, with `--n-jobs 2` or `3` on a 16 GB machine (running the C1 and C2
  heavy jobs at once ran out of memory). All seeds are fixed (seed 42).

Fast check, no raw data needed:

```bash
uv run --frozen pytest -m "not requires_raw_data"
```

## Ordered reproduction commands

Run from `micro_trace/`, in this order. Paths such as `reports/...` are relative to `micro_trace/`. Run times are
wall-clock figures recorded on the development machine at `--n-jobs 3` where stated; steps with no figure were not
timed.

1. Cohort and cache build (needs the raw data; writes `reports/c1/` cohort tables, `split_audit_80_20.csv`,
   `micro-trace-data/processed/c1/` caches; expected output: 445 consecutive pairs across 93 participants, 75
   development and 18 test participants before the IBD-only restriction):
   ```bash
   uv run --frozen python -m micro_trace.c1.cohort
   uv run --frozen python -m micro_trace.c1.features --force-recompute
   ```
2. Pathway labels (optional: the committed `configs/pathway_taxonomic_labels.csv` is the frozen result and this
   command overwrites it; it needs `DataSet/metacyc_gapseq/meta_pwy.tbl` and an NCBI taxdump in
   `DataSet/ncbi_taxonomy/`; it prints the row count and file sha256):
   ```bash
   uv run --frozen python -m micro_trace.c2.pathway_labels
   ```
3. C1 primary runs, IBD and all-participant populations, with secondary RF and Attn and the Platt probability
   pipeline (about 58 minutes at `--n-jobs 3`; writes `reports/c1_v2/primary/`: `c1_oof_predictions.csv.gz`,
   `c1_probability_oof.csv.gz`, `c1_v2_run_log.json`):
   ```bash
   uv run --frozen python -m micro_trace.c1.run_c1_v2 --populations ibd all --secondary rf attn --probability Persistence LAD_AR1 LAD_AR1_horizon M1 --n-jobs 3 --out-dir reports/c1_v2/primary
   ```
4. C1 P-1 sensitivity, FC floor 15.6 ug/g (about 22 minutes; writes `reports/c1_v2/sens_lloq/`):
   ```bash
   uv run --frozen python -m micro_trace.c1.run_c1_v2 --populations ibd --arms M1 M1_traj M2 M3 M4 M5 --fc-floor 15.6 --n-jobs 3 --out-dir reports/c1_v2/sens_lloq
   ```
5. C1 development analyses and final-model selection (reads steps 3 and 4; writes `reports/c1_v2/analysis/` and
   `reports/c1_v2/final_model.json`; expected final model `LAD_AR1_horizon`):
   ```bash
   uv run --frozen python -m micro_trace.c1.analyze_c1_v2
   ```
6. C2 stages (writes `reports/c2_v2/`; robustness took about 15 minutes at `--n-jobs 3`; RQ2b records an empty
   scope when there are no pathway hits; `rq2c` and `supplement` default to 2 jobs):
   ```bash
   uv run --frozen python -m micro_trace.c2.run_c2_v2 --stage rq2a
   uv run --frozen python -m micro_trace.c2.run_c2_v2 --stage robustness --n-jobs 3
   uv run --frozen python -m micro_trace.c2.run_c2_v2 --stage rq2b
   uv run --frozen python -m micro_trace.c2.run_c2_v2 --stage rq2c --n-jobs 2
   uv run --frozen python -m micro_trace.c2.run_c2_v2 --stage supplement --n-jobs 2
   ```
7. C3 cross-conformal intervals around the final C1 model (reads `reports/c1_v2/final_model.json` and
   `reports/c1_v2/primary/c1_probability_oof.csv.gz`; writes `reports/c3_v2/`):
   ```bash
   uv run --frozen python -m micro_trace.c3.run_c3_v2
   ```
8. Freeze rebuild (development data only). **Write to a new folder as shown: never point it at `reports/freeze*` or
   `reports/freeze_manifest*.json`, which hold the frozen records.** The rebuild writes its artifacts and manifest with its
   `manifest_sha256`; `--git-commit` records the commit of the code being frozen, `5ec0089b92590cba28e0f6aa3f561b893351e4c1`
   in the original freeze; the manifest hashes the code and config files, `uv.lock` and every artifact):
   ```bash
   uv run --frozen python -m micro_trace.evaluation.freeze --out-dir reports/freeze_rebuild --manifest reports/freeze_manifest_rebuild.json --git-commit <commit>
   ```
9. Locked test — **record of what was run; do not rerun.** The test set has already been opened. The guards below refuse
   a rerun unless it is post hoc, and a rerun would also need a manifest pinned to its code commit plus an approval file:
   ```bash
   # Runs of record (all committed under reports/test_v2/; see reports/reproducibility_manifest.json):
   # frozen run: freeze_manifest.json           -> crashed before results (ledger I-043)
   # post-hoc 1: freeze_manifest_post_hoc.json   --post-hoc  -> C1 and C3 results
   # post-hoc 2: freeze_manifest_post_hoc_2.json --post-hoc  -> two failed C2 attempts (I-045, I-046)
   # post-hoc 3: freeze_manifest_post_hoc_3.json --post-hoc  -> C2 replication (same C1/C3)
   uv run --frozen python -m micro_trace.evaluation.run_locked_test --help
   ```
10. Cohort facts (writes `reports/c1/cohort_facts_v2.json`):
    ```bash
    uv run --frozen python -m micro_trace.reporting.cohort_facts
    ```
11. Manuscript Tables 1-4 and Figures 1-4 from the committed outputs (writes `../docs/manuscript/tables`,
    `../docs/manuscript/figures`, `../docs/manuscript/assets_provenance.json`; prints the number of assets built):
    ```bash
    uv run --frozen python -m micro_trace.reporting.build_manuscript_assets
    ```
12. Web export (needs `--extra webapp` only for the API, not for the export; writes
    `reports/webapp/simulator_bundle.joblib`, `reports/webapp/export_audit.json` and
    `../web/public/data/site_data.json`):
    ```bash
    uv run --frozen python -m micro_trace.webapp.export
    ```

### The locked test: approval file and single-run guard

`run_locked_test` checks four guards before it reads any test partition, and raises if any fails:

- (a) the manifest's own `manifest_sha256` verifies;
- (b) every freeze artifact, the C2 side file, `uv.lock` and every frozen code and config file match their recorded
  hash, and no unrecorded file exists in the frozen code directories (so a rerun must be done on the commit recorded
  in the manifest, or with a new freeze manifest);
- (c) `reports/unblinding_approval.json` exists and carries the same `manifest_sha256` (the file is written after the
  owner approves unblinding; it also records the approver, the commit and, for reruns, `post_hoc` and the sequence);
- (d) `reports/test_v2/` holds no earlier run; a later run requires `--post-hoc` and writes to `reports/test_v2/post_hoc/`
  (each further post hoc rerun nests one `post_hoc/` level deeper).

What happened: the frozen run (manifest `43c5c743...`, commit `5ec0089`) crashed before results. Post hoc run 1
(`18cd920f...`, commit `c8fa81c`) produced the final C1 and C3 test results. Post hoc run 2 (`c29dd559...`, commit
`21c7205`) did not complete. Post hoc run 3 (`72d203eb...`, commit `50b3297`, within-participant estimator for the C2
replication) completed and reproduced C1 and C3. Approval files: `reports/unblinding_approval_frozen_run.json`,
`..._post_hoc_1.json`, `..._post_hoc_2.json`, and `reports/unblinding_approval.json` (run 3). Manifests:
`reports/freeze_manifest.json`, `..._post_hoc.json`, `..._post_hoc_2.json`, `..._post_hoc_3.json`. Every test number in
the paper is labelled post hoc. Do not interpret a new test evaluation as a primary result.

## Other CLIs

- `uv run --frozen python -m micro_trace.cli --config configs/audit_config.yaml` is the v1 dataset audit entry point
  (its default config path is a Colab path, so pass `--config`); it is not part of the v2 analysis.
- `uv run --frozen python -m uvicorn micro_trace.webapp.api:app --port 8000` starts the API (needs `--extra webapp`
  and step 12); see `../web/README.md`.

## Outputs (v2)

`reports/c1_v2/`, `reports/c2_v2/`, `reports/c3_v2/`, `reports/freeze/`, `reports/freeze_post_hoc*/`, `reports/test_v2/`,
`reports/webapp/`, `reports/c1/cohort_facts_v2.json`, and `reports/reproducibility_manifest.json` (ordered commands,
frozen manifests, package versions; file checksums in `../SHA256SUMS.txt`).
