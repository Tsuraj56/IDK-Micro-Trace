# Bug Log

This file records bugs, data traps, and technical issues encountered in the MICRO-TRACE project along with their root causes, solutions, and prevention rules.

## Format

Each bug entry includes:
- Date (`YYYY-MM-DD`)
- Brief description of the bug/issue
- Root cause
- Solution applied
- Prevention rule

---

## Logged Issues

### 2026-11-10 - Cross-Layer `External ID` Cartesian Join Multiplication
- **Issue**: Joining `hmp2_metadata.csv` on `External ID` without filtering by `data_type` caused many-to-many row multiplication (`2,892` unique `External ID`s across `5,533` rows).
- **Root Cause**: In HMP2 metadata, a single `External ID` (e.g., `CSM5FZ3N`) is reused across multiple `data_type` layers (`metagenomics`, `metatranscriptomics`, `metabolomics`, `viromics`, `proteomics`).
- **Solution**: Always filter metadata to a single `data_type` before joining on stripped `External ID` (where `1,638/1,638` MGX rows are 100% unique), and link across omics layers at the physical visit level using `site_sub_coll`.
- **Prevention**: Never join raw HMP2 tables on `External ID` without a `data_type` filter; enforce `site_sub_coll` as the physical collection key (`src/micro_trace/integrity/__init__.py`).

### 2026-11-10 - Duplicate `(Participant ID, week_num)` Visit Key Conflict (`C3007`)
- **Issue**: Using `(Participant ID, week_num)` as a unique visit key failed on participant `C3007` at `week_num = 0.0`, which had two distinct stool collections 6 days apart (`C3007C1` on `2014-09-25` with `FC = 41.21` vs `C3007C2` on `2014-10-01` with `FC = 58.55`).
- **Root Cause**: `week_num` is rounded/binned in HMP2 metadata and does not uniquely identify a physical collection event when two samples are collected within the same week window.
- **Solution**: Use `site_sub_coll` (`2,302` unique physical collection events) + `date_of_receipt` as the canonical visit key, and deduplicate the `43` `_TR`/`_P` technical replicate MGX runs (`1,638` runs -> `1,595` unique MGX visits).
- **Prevention**: Automated join integrity tests (`tests/test_joins.py`) verify `site_sub_coll` uniqueness and technical replicate deduplication.

### 2026-11-10 - MGX+FC Same-Event Count Discrepancy (`514` vs `503`)
- **Issue**: Initial aggregation reported `514` `site_sub_coll` events having both MGX and FC, whereas row-level MGX checking showed `503` unique MGX visits (`522` MGX runs) with direct FC on the MGX row.
- **Root Cause**: `groupby('site_sub_coll').agg({'fc_combined': 'first'})` pulled non-null FC values from non-MGX omics rows in `11` collection events where the MGX row itself had `NaN` FC.
- **Solution**: Standardized same-event (`0d`) matching strictly to the `503` deduplicated MGX visits (`95` participants) with direct MGX+FC measurement, and tracked causal prior/same-day matching (`<=14d`: `686` visits across `96` participants) separately in `sample_matching.csv` and `audit_metrics.json`.
- **Prevention**: Always check modality-specific row flags before cross-table `groupby('first')` aggregation.

### 2026-11-10 - Pytest Edge Cases on Empty DataFrames and Optional Horizon Columns
- **Issue**: Synthetic unit tests (`test_10_empty_inputs`, `test_03_leakage_guard`, `test_reports`) raised `KeyError: False` or `AssertionError` on `None` vs `np.nan`.
- **Root Cause**: Empty `events_df` lacked expected columns on early exit; pandas converted `None` in numeric columns to `np.nan`; `df.get("col", False)` returned scalar `False` when indexing a DataFrame.
- **Solution**: Added explicit empty-DataFrame column schema initialization in `src/micro_trace/longitudinal/__init__.py`, checked column membership (`"col" in df.columns`) in `src/micro_trace/feasibility/__init__.py`, and used `pd.isna()` in `tests/test_leakage.py` (`11/11` tests passing).
- **Prevention**: Always check `col in df.columns` rather than `df.get(col, False)` for boolean DataFrame indexing.

### 2026-11-10 - Colab MCP Base64 Payload Timeout (`context deadline exceeded`)
- **Issue**: Printing base64-encoded PNG figures and all large CSVs in a single Colab cell exceeded the 3-minute `colab-mcp` RPC timeout (`180s`).
- **Root Cause**: Large stdout payloads + synchronous base64 transfer in a single MCP tool call hit the 3-minute deadline even when the underlying Python script finished cleanly on Google Drive.
- **Solution**: Keep Colab cell stdout concise (write artifacts directly to `/content/drive/MyDrive/Micro-Trace/...` and print compact summary metrics), and run local mirroring scripts when transferring small report artifacts to the local workspace.
- **Prevention**: Never dump multi-megabyte base64 blobs to stdout in a single `colab-mcp` execution call.

### 2026-11-11 - Premature Local Artifact Fabrication Rejection & Authentic Colab Execution
- **Issue**: Attempting to generate `c1_feature_audit.json` and `c1_guild_definitions.csv` without executing against the real HMP2 files on Colab resulted in synthetic/fabricated outputs being rejected.
- **Root Cause**: The raw HMP2 multi-omics files (`taxonomic_profiles_3.tsv.gz`, `pathabundances_3.tsv.gz`, `hmp2_metadata_2018-08-20.csv`) reside on Google Colab Drive (`/content/drive/MyDrive/Micro-Trace/micro-trace-data/raw`), not in the local git repository. Generating placeholder artifacts locally violates the anti-hardcoding / authentic run invariant.
- **Solution**: Deleted synthetic files, connected directly to Google Colab via `colab-mcp` (`open_colab_browser_connection`), synchronized code to Drive mirror via base64 gzip streaming, executed the CLI `python -m micro_trace.c1.features` on Colab against real HMP2 data (`33.06s`), verified that all 29 pytest tests pass on Colab, synchronized authentic output artifacts back to local repository, and verified all 29 pytest tests pass locally.
- **Prevention**: Never synthesize audit or feature artifacts when real data is available in the remote/Colab execution environment; always verify end-to-end execution on the primary dataset.

### 2026-11-12 - Outer Validation Fold Checkpoint Snooping in `MicroTraceAttnTrainer.fit()`
- **Issue**: `run_c1_delta_benchmark()` initially passed the outer CV validation fold (`val_seq_data`) into `MicroTraceAttnTrainer.fit()`, selecting the best epoch checkpoint using outer validation loss and inflating validation MAE (`0.2682` -> `0.2611`).
- **Root Cause**: Early-stopping / best-epoch selection was coupled directly to the outer validation split instead of an internal split of the training fold.
- **Solution**: Implemented an 85%/15% participant-grouped inner validation split strictly inside each outer training fold in `micro_trace/src/micro_trace/c1/models.py`, and added regression tests (`test_inner_split.py`, `test_strict_no_leak.py`, `test_c1_models.py`).
- **Prevention**: Never pass outer validation or test folds into neural network training loops for checkpoint selection or early stopping.

### 2026-11-13 - Invalid `NaN` Literals in `c1_trials_combinations_summary.json`
- **Issue**: Non-stacking rows in `c1_trials_combinations_summary.json` had `float("nan")` for `mean_tuned_alpha`, causing Python's `json.dump` to emit non-standard `NaN` literals.
- **Root Cause**: Python's `json.dumps` allows `NaN`/`Infinity` by default unless `allow_nan=False` is specified.
- **Solution**: Sanitized non-finite floats (`NaN`, `Inf`) to `None` before serialization and enforced `allow_nan=False` in `micro_trace/src/micro_trace/c1/trials_combinations.py`.
- **Prevention**: Always sanitize non-finite floats to `None` and pass `allow_nan=False` when writing JSON artifacts.

### 2026-11-13 - In-Sample Residual Predictor Overfitting in C3 `U2` (`conformal.py`)
- **Issue**: In high-dimensional arms (`M5`, 646 features), fitting `RidgeCV` on `(X_tr_s, log1p(abs_res_tr))` and predicting `sigma_tr` in-sample caused `U2` locally-weighted `CV+` empirical coverage on `M5` to drop to `87.60%` (below the `90%` nominal target).
- **Root Cause**: In-sample `RidgeCV` predictions overfitted the training residuals in high dimensions, shrinking calibration normalized residuals $r_i = |y_i - \hat{y}_i| / \hat{\sigma}(x_i)$ relative to out-of-fold validation samples.
- **Solution**: Computed `sigma_tr` via 5-fold participant-grouped out-of-fold (`OOF`) predictions strictly inside each training fold in `micro_trace/src/micro_trace/c3/conformal.py`, restoring `U2` empirical coverage to `91.11%` (`M1`), `90.57%` (`M_guild_delta`), and `90.57%` (`M5`).
- **Prevention**: Always compute local uncertainty scalers $\hat{\sigma}(x_i)$ out-of-fold when calibrating normalized conformal residuals.

### 2026-11-13 - Unconstrained `CrossOmicAttentionNet` Overfitting on Full Pairwise Grid (`cross_omic_attention.py`)
- **Issue**: Attending across all `~120 × 361 = 43,320` raw species-pathway pairs on `N = 370–415` samples caused severe overfitting (`oof_r2 = -0.6507` on `current_fc`, `-0.9683` on `future_fc`).
- **Root Cause**: The parameter-to-sample ratio of unconstrained bipartite attention over 43,320 pairs far exceeded the information capacity of 75 development participants.
- **Solution**: Added train-fold-only top-$K$ marginal Pearson screening (`top_k_taxa = 35`, `top_k_pathways = 50`) and initialized the clinical linear skip via train-fold `RidgeCV` with bounded residual attention scaling in `micro_trace/src/micro_trace/c2/cross_omic_attention.py`, achieving positive OOF $R^2$ (`+0.0398` on `current_fc`, `+0.4657` on `future_fc`).
- **Prevention**: Anchor small-sample cross-omic attention modules on a regularized linear skip connection and screen candidate tokens strictly inside each training fold.

### 2026-11-16 - Boolean-to-Integer Serialization in `_sanitize_json_value` (`subtype_models.py`)
- **Issue**: `c1_subtype_summary.json` serialized `"evaluate_test": 0` instead of `false`.
- **Root Cause**: In Python, `bool` is a subclass of `int`, so checking `isinstance(val, (int, np.integer))` before `isinstance(val, (bool, np.bool_))` coerced booleans to integers.
- **Solution**: Checked `isinstance(val, (bool, np.bool_))` first in `_sanitize_json_value` inside `micro_trace/src/micro_trace/c1/subtype_models.py`.
- **Prevention**: Always check `bool` / `np.bool_` before `int` / `np.integer` in type-dispatch sanitizers.

### 2026-11-17 - GitHub `HTTP 408` Push Timeout from Tracked Raw `.biom` Files
- **Issue**: `git push -u origin main` failed with `RPC failed; HTTP 408` while uploading a `358.13 MiB` packfile.
- **Root Cause**: Earlier commits had staged raw HMP2 files under `DataSet/` (`528 MB` `HMP2_metabolomics.biom` and `145 MB` `.biom.gz`) before `.gitignore` was created.
- **Solution**: Created root `.gitignore` excluding `DataSet/`, `micro-trace-data/`, `hmp2_metadata_2018-08-20.csv`, `.venv/`, `.orchestrator/`, and `Chats/`, and (with explicit user approval) rebuilt `main` as a clean commit (`4d1ceb1`, max tracked file `2.86 MB`) while keeping all local dataset files untouched on disk.
- **Prevention**: Maintain `.gitignore` rules for raw multi-omics datasets before staging files.

### 2026-11-19 - Meshopt Position Quantization Collapsed Reused glTF Geometry to a Unit Cube (`web/`)
- **Issue**: The BodyParts3D gut rendered as a small overlapping "ball" and every bacterium species looked the same size.
- **Root Cause**: `gltf-transform` `meshopt()` quantizes POSITION into a normalized integer volume and moves the real scale/offset into the node transform; the site reused `node.geometry` in custom meshes / `InstancedMesh` without that transform, so each part sat in `[-1, 1]`. `meshopt({ pattern })` does not limit which attributes are quantized.
- **Solution**: `web/scripts/build-assets.mjs` now runs `reorder()` + `quantize({ pattern: /^(NORMAL|TEXCOORD_\d+)$/ })` + `EXT_meshopt_compression` explicitly (float positions, identity node transforms); `web/src/world/gltfUtil.js#bakeNodeGeometry` bakes any node matrix as a safeguard.
- **Prevention**: After building a GLB, check node scale is `[1,1,1]` and POSITION is float (`5126`) when geometry is reused outside its node.

### 2026-11-19 - BodyParts3D FJ2568-FJ2570 Are the Taeniae Coli, Not the Sigmoid Colon
- **Issue**: A group labelled `colon_sigmoid` spanned the whole abdomen.
- **Root Cause**: In `partof_BP3D_4.0_obj_99`, FJ2568/2569/2570 are *taenia libera / mesocolica / omentalis*; the sigmoid is included in the descending colon element FJ2567.
- **Solution**: Renamed the group `colon_taeniae`; UC anatomy mapping uses `colon_rectum` + `colon_descending`.
- **Prevention**: Read the `# English name` header of every BodyParts3D OBJ before grouping by FJ id.

### 2026-11-19 - React 19 `ref` on `<Bloom>` Crashed `@react-three/postprocessing` 3.0.4
- **Issue**: `TypeError: Converting circular structure to JSON (KawaseBlurPass)` and WebGL context loss on load.
- **Root Cause**: React 19 passes `ref` as a normal prop; the effect wrapper `JSON.stringify`s props.
- **Solution**: Construct `new BloomEffect(...)` with `useMemo` and mount via `<primitive object={bloom} />`.
- **Prevention**: Do not pass `ref` to wrapped postprocessing effects under React 19.

### 2026-11-19 - Headless Chrome Reports `prefers-reduced-motion: reduce`
- **Issue**: Screenshot QA showed no veil transitions and chapter snapping.
- **Root Cause**: Headless Chrome emulates reduced motion, so the conductor correctly snapped to chapters.
- **Solution**: QA scripts call `Emulation.setEmulatedMedia` with `prefers-reduced-motion: no-preference` for normal-visitor runs and run a separate reduced-motion pass; with `mobile: true` emulation the layout viewport was 1,671 px tall, so phone layout checks use a 390 px non-mobile viewport.
- **Prevention**: Set motion preference explicitly in every headless visual check.

### 2026-11-20 - Shader Recompiles on First View of Each 3D Set (175–404 ms Scroll Hitches, `web/`)
- **Issue**: Scrolling stalled the first time the mucosa and the C1 pillars appeared (3 long tasks, 814 ms total in a full-page wheel benchmark); CPU profile showed 696 ms in `getProgramInfoLog`.
- **Root Cause**: The up-front `renderer.compileAsync()` ran with no render target bound, but every real frame renders into the post-processing composer's linear half-float buffer; three.js keys programs on output colour space, so each set's shaders were built for the wrong key and recompiled synchronously mid-scroll.
- **Solution**: `Ready` in `web/src/world/World.jsx` binds a 4x4 `HalfFloatType` target, runs `compileAsync`, then renders the whole scene once into it with frustum culling off (also uploads all buffers) before reporting ready. Re-measured: 0 long tasks, 0 frames over 33 ms.
- **Prevention**: Warm up shaders against the same render-target type the composer uses, and verify with a wheel-scroll benchmark plus a CPU profile, not idle FPS.

### 2026-11-20 - Three Independent rAF Loops Caused Scroll Judder; DOM Blocked 3D Picking (`web/`)
- **Issue**: Scroll felt laggy/rubbery; hovering or clicking bacteria never worked.
- **Root Cause**: Lenis (GSAP ticker), the scroll conductor and R3F each ran their own `requestAnimationFrame`, so the camera sometimes read the previous frame's scroll; Lenis smoothing plus conductor damping (3.6) also double-smoothed. Separately, `main` sections covered the canvas and swallowed all pointer events.
- **Solution**: One GSAP ticker drives Lenis -> conductor (`update(dt)`, damping 11) -> `advance()` with R3F `frameloop="never"`; camera follows a continuous Catmull-Rom path within each set; `main` is `pointer-events: none` except content/controls; species picking uses one bounding sphere per instance and only in microbe chapters.
- **Prevention**: Keep a single frame loop; never stack two smoothers on the same signal.

### 2026-11-20 - Site Ran at ~20 fps on the Integrated GPU (Dual-GPU Laptops), `web/`
- **Issue**: On Intel UHD (ANGLE D3D11) a full-page scroll had a 50 ms median frame (20 fps) and the lowest tier still sat near 25 ms; on the discrete GPU the same build ran at 6.9 ms. Laptops with an RTX 3050 often run the browser on the integrated chip unless Windows assigns Chrome the high-performance GPU.
- **Root Cause**: Three 3D simplex-noise evaluations per pixel in the mucosa floor shader (dominant whenever the gut wall filled the screen), a "low" tier that still rendered at native resolution, and no knowledge of which GPU the page was on.
- **Solution**: Mucosa noise moved to per-vertex varyings (`materials.js`); tiers re-cut (medium DPR 1.0 / villi 60%, low DPR 0.75 / villi 35% / no bloom; transition portal at 75% / 50%); integrated GPUs detected from `WEBGL_debug_renderer_info` start on medium (`quality.js#adaptToGPU`); diagnostics `?q=high|medium|low` and `?post=0`. Re-measured on Intel UHD, 1920x1080 @ DPR 1.25, auto mode: median 16.7 ms (60 fps), p95 33 ms.
- **Prevention**: Benchmark on the integrated GPU as well as the discrete one; keep per-pixel noise out of large surfaces. Users: Windows Settings > System > Display > Graphics > Chrome > High performance.

### 2026-11-20 - Windows "Animations Off" Made the Site Snap Between Chapters (`web/`)
- **Issue**: The owner saw abrupt jumps and none of the scroll transitions, while headless QA (emulating a normal visitor) showed them.
- **Root Cause**: Windows "Animate controls and elements inside windows" was off (`SPI_GETCLIENTAREAANIMATION = False`, `VisualFXSetting = 3`); Chromium reports that as `prefers-reduced-motion: reduce`, and the site then disabled Lenis, snapped the camera to whole chapters and skipped every transition.
- **Solution**: Split the flag: the OS preference now sets `rig.calm` (scroll-driven camera and transitions stay continuous; dust, idle orbit, pointer parallax and camera roll are removed); the snap mode (`rig.reduceMotion`) is only the explicit "Reduce motion" top-bar choice, stored in `localStorage` (`micro-trace-motion`).
- **Prevention**: QA must include a pass with `prefers-reduced-motion: reduce` emulated and compare it with what the owner sees.

### 2026-11-20 - Chapter State One Behind When Resting Exactly on an Anchor (`conductor.js`)
- **Issue**: At the attention chapter the page showed the UC caption over the attention links.
- **Root Cause**: Active chapter used `Math.floor(exact)`; sub-pixel scroll rounding left `exact` at `11.9999`.
- **Solution**: Active chapter = `Math.round(exact)` (takes over halfway through each approach).
- **Prevention**: Never floor a continuous scroll progress to pick discrete UI state.


### 2026-11-21 - Test Suite Overwrites Committed `reports/c1/` Artifacts (`test_c1_cohort.py`)
- **Issue**: Running `pytest` regenerates `reports/c1/c1_cohort_consecutive_0d.csv`, `c1_cohort_all_horizons_0d.csv`, `c1_cohort_consecutive_le14d.csv`, `split_audit_80_20.csv`, and `c1_cohort_summary.json` in place (pre-submission audit run, 2026-11-21 18:15 UTC). Content was identical to `HEAD` except the summary `timestamp`.
- **Root Cause**: `tests/test_c1_cohort.py` calls `build_c1_cohorts(cfg_path)` with the repository config, whose `c1_reports_dir` is `micro_trace/reports/c1`.
- **Solution**: Fixed 2026-11-23 (T-2.1, d569820): `build_c1_cohorts(reports_dir=...)`; tests build into `tmp_path`; report hashes unchanged by full test runs. (Earlier note: Not fixed (audit only). Proposed: tests should pass a temporary output directory (`tmp_path`) and compare the result against the committed files.)
- **Prevention**: Tests must never write into `reports/`; frozen result artifacts should be read-only during testing.

### 2026-11-21 - `torch` Not Declared; 24 of 71 Tests Cannot Run Locally; "66/66" Claim Is Stale
- **Issue**: `pytest` fails at collection: `tests/test_c1_models.py` and `tests/test_c2_signatures.py` raise `ModuleNotFoundError: No module named 'torch'`. With those two files ignored: `47 passed, 1 warning in 43.48s`. The suite defines 71 tests, not the 66 reported in the research report header and `key_facts.md`.
- **Root Cause**: `pyproject.toml` lists only pandas/numpy/scipy/pyyaml/matplotlib/scikit-learn; `torch`, `fastapi`, `joblib` and other runtime deps are undeclared, and no lock file exists. `micro_trace/c2/__init__.py` imports `cross_omic_attention` (torch) eagerly, so even the pure-LME code cannot be imported without torch.
- **Solution**: Fixed 2026-11-23 (T-2.1, d569820): exact pins + extras in `pyproject.toml`, `uv.lock`; torch-free core; clean-env counts at Gate 2 (core 211 passed, neural 251, full 256). (Earlier note: Not fixed (audit only). Proposed: declare all deps with exact pins (lock file or `requirements.txt` with hashes), make torch an optional extra, lazy-import torch modules, and update the test count in the report.)
- **Prevention**: Run the full suite in a clean environment built only from declared dependencies before quoting a pass count.

### 2026-11-21 - Research Report Table 4.1 Does Not Match `c3_summary.json`
- **Issue**: Report §4.1 lists `M5` U0 width `1.287`, U1 width `0.931`, U2 width `1.320` (std `0.175`), cluster-weighted `91.64%` / `1.463`; and `M_guild_delta` cluster-weighted `91.64%` / `1.466`. `c3_summary.json` gives `M5` U0 width `1.253`, U1 `0.975`, U2 `1.260`, cluster `91.64%` / `1.365`; `M_guild_delta` cluster `93.26%` / `1.440` (`key_facts.md` matches the JSON).
- **Root Cause**: Manual transcription; report not regenerated from JSON.
- **Solution**: Not fixed (audit only). Proposed: generate all report tables from the JSON outputs.
- **Prevention**: No hand-typed numbers in manuscript tables.

### 2026-11-21 - C3 / Web Simulator Point Model Is Level-Mode ElasticNet, Mislabelled "Combo A", and Worse Than Persistence
- **Issue**: `c3/run_c3.py` trains on `future_log10_fc_plus_1` (level), not Δy. OOF MAE of `y_pred_base` is `0.3115` (`M1`), `0.3093` (`M_guild_delta`), `0.3234` (`M5`) vs persistence `0.2687` on the same 371 pairs; participant-bootstrap 95% CI of ΔMAE (model − persistence) for `M_guild_delta` is `[+0.015, +0.064]`. The model never predicts FC ≥ 250 (sensitivity `0/61`). `webapp/simulator.py` docstring and ADR-015 call this model C1 "Combo A" (Δy ElasticNet, MAE `0.2769`).
- **Root Cause**: C3 was built on the pre-ADR-011 level formulation; labels were copied from C1.
- **Solution**: Not fixed (audit only). Proposed: recalibrate C3 around the selected C1 model (Δy formulation) and relabel the simulator model.
- **Prevention**: C3 and the web simulator must name the exact model, target mode, and its MAE vs persistence.

### 2026-11-21 - Report §2.2 Source Artifacts Missing (`c1_model_benchmark_results.csv`, `c1_model_summary.json`)
- **Issue**: Report §2.2 (level benchmark: MicroTrace-Attn `M1` MAE `0.2616`, B0 `0.4970`, B3/B4 rows) and `key_facts.md` §4 (with a SHA-256) cite these two files, but neither exists anywhere in the repository.
- **Root Cause**: Colab outputs not synced back.
- **Solution**: Not fixed (audit only). Proposed: restore the files or remove the table.
- **Prevention**: Every reported number must trace to a committed artifact.

### 2026-11-21 - Persistence Directional Accuracy Hard-Coded to `0.0`
- **Issue**: `c1/models.py:1075`, `c1/trials_combinations.py:397`, `c1/subtype_models.py:803` set persistence `cv_directional_acc = 0.0`, and reports compare "62–64% vs 0% persistence". A 2-parameter LAD AR(1) on index FC alone (same folds) gives DirAcc `60.4%`, MAE `0.2622`, R² `0.4145`; OLS AR(1) gives R² `0.4726`.
- **Root Cause**: Persistence predicts zero change, so the metric is undefined for it; `0%` was used as a placeholder and then read as a comparison.
- **Solution**: Fixed 2026-11-23 (T-2.7, ac73ba6): `compute_directional_accuracy` returns `None` when undefined, incl. persistence. (Earlier note: Not fixed (audit only). Proposed: report DirAcc as N/A for persistence and add an AR(1)/mean-reversion baseline.)
- **Prevention**: Never compare against a metric value that is undefined by construction.

### 2026-11-22 - Biological Guilds Built by Unanchored Substring Matching (`c1/features.py`)
- **Issue**: Guild keyword lists (`c1/features.py:60-129`) match MetaCyc/MetaPhlAn names by substring. `reports/c1/c1_guild_definitions.csv` shows: `fguild_oxidative_stress` = only `DHGLUCONATE-PYR-CAT-PWY` and `NONOXIPENT-PWY` (the *non*-oxidative pentose phosphate branch), no glutathione/ROS pathways; `fguild_scfa_butanoate` (21) includes `ARGDEG-PWY`, `FERMENTATION-PWY`, `ANAEROFRUCAT-PWY`; `fguild_sulfur_h2s` includes archaeal `PWY-5304` and yeast `PWY-821`; `fguild_lps_enterobacterial` includes `PWY0-1261` (peptidoglycan recycling). Source: second audit 2026-11-21; verified against the CSV 2026-11-22.
- **Root Cause**: Keyword substrings (`"oxidative"`, `"butan"`, `"sulf"`, …) instead of curated feature-ID allowlists.
- **Solution**: Fixed 2026-11-23 (T-2.4, e2570fc): `guilds_v2.yaml` (48 cited members, Amendment 1 §7), exact tokens, ADR-017; regenerated `c1_guild_definitions.csv` (b0dd1f1). (Earlier note: Not fixed. Planned (Reframe Plan §5): exact, cited pathway-ID / taxon allowlists; drop eukaryotic/engineered pathways; recompute all guild results.)
- **Prevention**: Any biological grouping must be an explicit reviewed ID list with a literature source per member, saved in `configs/`.

### 2026-11-22 - `build_causal_sequences` Ignores the Arm; MicroTrace-Attn Ablations Leak Across Arms (`c1/features.py`)
- **Issue**: `build_causal_sequences` (`c1/features.py:1460-1545`) always uses all `DYNAMIC_TRAJECTORY_VARS` (Shannon, guilds, FC, HBI, SCCAI) as `seq_features` and a static anchor that always contains index FC, age and diagnosis, regardless of `self.arm`. So `M1` (clinical) attention sees microbiome history, and `B3`/`B4` (microbiome-only) see FC and symptoms. Every MicroTrace-Attn arm comparison is invalid. Verified 2026-11-22.
- **Root Cause**: The sequence builder never consults the arm's feature spec.
- **Solution**: Fixed 2026-11-23 (T-2.5, 7aeb89a): sequences gated to `M1_traj`/`M5` with exact channels; zero-leakage test across 7 arms. (Earlier note: Not fixed. Planned: gate sequence and anchor variables by arm; add a test asserting arm feature sets.)
- **Prevention**: Unit test per arm that lists exact input variable names for every model family.

### 2026-11-22 - Outer Validation Fold Used for MicroTrace-Attn Early Stopping (`c1/models.py:878`)
- **Issue**: `run_c1_model_benchmark` calls `trainer.fit(seq_train, y_train, val_data=seq_val, y_val=y_val)` with the outer CV fold, then scores on the same fold. Report Table 2.2 (`M1` MicroTrace-Attn MAE `0.2616`) is optimistically biased; the inner-split version in `c1_trials_combinations_summary.json` is `0.2643`. Verified 2026-11-22.
- **Root Cause**: Best-epoch selection on evaluation data.
- **Solution**: Fixed 2026-11-23 (T-2.6, 0be65c1): `best_epoch_` on inner validation, fresh refit for `best_epoch_` epochs; outer fold never passed to `fit`. (Earlier note: Not fixed. Planned: inner participant-grouped split for early stopping (as `trials_combinations.py` already does).)
- **Prevention**: The evaluation fold must never be passed into any `fit` call.

### 2026-11-22 - "Clinical-Only" `M1` Contains Sequencing Features (`c1/features.py:991-1002`)
- **Issue**: `M1` includes `reads_filtered_log10` and `reads_human_frac`. Human-read fraction in stool metagenomes is an inflammation/bleeding proxy that requires shotgun sequencing, so `M1` is not clinical-only and the "microbiome adds over clinical" contrast is contaminated. Verified 2026-11-22.
- **Root Cause**: Sequencing QC metadata added to the clinical feature block.
- **Solution**: Fixed 2026-11-23 (T-2.5, 7aeb89a): sequencing QC only in `M1+seq`. (Earlier note: Not fixed. Planned: move both to a sequencing/microbiome arm; rerun `M1`.)
- **Prevention**: Arm definitions must list which measurement each feature needs.

### 2026-11-22 - Symptom Features Silently Lost to Parsing (`c1/features.py:779-791`)
- **Issue**: `well_map` keys are `"Generally well"`, `"Slightly below par"`, `"Poor"`, `"Very poor"`, `"Terrible"`; HMP2 values include `"Very Well"` and `"Very Poor"` (case differs), which map to NaN. `Bowel frequency during the day` is stored as string bins (e.g. `"0 - 3"`, Excel-mangled `"6-Apr"`) and `pd.to_numeric` coerces them to NaN. Both are then median/zero-filled. Source: second audit; map keys verified in code 2026-11-22; exact NaN rate not yet counted.
- **Root Cause**: Hand-written category maps never checked against the actual value set.
- **Solution**: Fixed 2026-11-23 (T-2.2, d5ba05f): shared parser; `categorical_parse_audit.csv` `n_unmapped = 0`. (Earlier note: Not fixed. Planned: map from the observed category list; assert the post-parsing missing rate.)
- **Prevention**: For every categorical clinical field, log the unique raw values and the post-mapping NaN fraction.

### 2026-11-22 - Signed Log-Guild Trajectories Passed Through `abs()` in Log-Ratio (`c1/features.py:679`)
- **Issue**: `logratio = log10((abs(curr) + 1) / (abs(prev) + 1))`. Guild variables are log-scale and can be negative, so a fall from −1 to −3 yields a positive log-ratio (direction inverted). Verified in code 2026-11-22.
- **Root Cause**: Log-ratio formula meant for non-negative abundances applied to signed variables.
- **Solution**: Fixed 2026-11-23 (T-2.6, 0be65c1): `_logratio` only for hbi/sccai/shannon, no `abs`. (Earlier note: Not fixed. Planned: use plain difference for log-scale variables.)
- **Prevention**: Each trajectory variable declares its scale (raw / log / signed) and the transform is chosen from it.

### 2026-11-22 - C1 ElasticNet Inner CV Is Ungrouped (`c1/models.py:258-270`)
- **Issue**: `ElasticNetBenchmark.fit` scales on the whole training fold and calls `ElasticNetCV(cv=self.cv)` with an integer/KFold, not participant-grouped folds. Visits from one participant fall in both inner train and inner validation, biasing alpha selection toward under-regularisation. Verified 2026-11-22.
- **Root Cause**: `groups` not passed into the inner CV.
- **Solution**: Fixed 2026-11-23 (T-2.7, ac73ba6): `GridSearchCV(Pipeline)` with `GroupKFold` participant splits. (Earlier note: Not fixed. Planned: pass `GroupKFold` splits by `participant_id`; put scaling inside a `Pipeline`.)
- **Prevention**: Any inner CV on repeated-measures data must be grouped; add a test that inner folds share no participant.

### 2026-11-22 - `nonIBD` C2 Pathway Hits Are a CLR + Single-Participant Artifact
- **Issue**: `nonIBD` Current-FC pathway LME (dev, same-visit FC) gives 103 FDR hits. Dropping participant `H4009` alone leaves 2; dropping `E5002` (the subject the report blamed) leaves 104; plain `log(x+pseudo)` instead of CLR gives 22. Verified by audit rerun 2026-11-21.
- **Root Cause**: CLR geometric mean tracks zero-fraction, which tracks FC in this small group; one participant drives it.
- **Solution**: Not fixed. Planned: drop `nonIBD` signature claims (IBD-only scope) or report with leave-one-participant-out sensitivity.
- **Prevention**: Every FDR hit list ships with a leave-one-participant-out stability count.

### 2026-11-22 - Report Table 2.5 `UC` Comparison Omits a Higher-R² Model
- **Issue**: Table 2.5 lists `Global_Pooled` best for `UC` as `M1` attention (MAE `0.3247`, R² `0.1526`) and claims `Method4` (R² `0.1990`) "resolves UC under-fitting". `c1_subtype_summary.json` has `Global_Pooled` `M1` ElasticNetCV for `UC` with R² `0.2947` (MAE `0.3345`), which beats `Method4` on R². Selection was by MAE, but the R² claim is contradicted by the artifact. Verified 2026-11-22.
- **Root Cause**: Narrative compared across metrics selectively.
- **Solution**: Not fixed. Planned: report all methods on all metrics from JSON; state the selection metric in advance.
- **Prevention**: Generate tables from JSON; no hand-picked comparison rows.

### 2026-11-22 - `c3_summary.json` Contains Non-Standard `Infinity`
- **Issue**: `reports/c3/c3_summary.json` lines 61, 175, 289 contain `"mean_train_tau": Infinity`, which is not valid JSON (strict parsers and JS `JSON.parse` fail). Verified 2026-11-22.
- **Root Cause**: `json.dump` in `c3/run_c3.py:99` with default `allow_nan=True`; same class as the 2026-11-13 `NaN` bug.
- **Solution**: Code fixed 2026-11-23 (T-2.7 ac73ba6 / T-2.7b 6971068): `safe_json_dump` (`allow_nan=False`), `mean_train_tau` None; the v1 artifact is superseded when C3 is rerun (Phase 5). (Earlier note: Not fixed. Planned: sanitise non-finite values to `null` (reuse `_sanitize_json_value`) and dump with `allow_nan=False`.)
- **Prevention**: All JSON writers use `allow_nan=False`.

### 2026-11-22 - C2 Covariates Silently Zero-Filled or Median-Imputed Without Indicators (`c2/lme_signatures.py`)
- **Issue**: Three silent fallbacks: (1) if `metadata_path` is missing, `consent_age`, `sex_male`, `antibiotics_flag`, `immunosuppressants_flag` are set to `0.0` (`lme_signatures.py:101-107`). They are then dropped as zero-variance, so the LME runs unadjusted without warning. (2) `_encode_binary_flag` (`:44-48`) maps every value other than yes/true/1, including NaN, to `0.0`; `sex_male` maps NaN to female. (3) `fit_lme_single_feature` (`:230-233`) median-imputes NaN covariates without a missingness indicator. Medications are read only from `data_type == "metagenomics"` rows (`:63`), so biologics and steroids recorded on non-MGX rows are never seen. Verified 2026-11-22.
- **Current impact (measured 2026-11-22)**: small. On the 1,595 deduplicated MGX events, `Antibiotics` (No 1,433 / Yes 162), `Immunosuppressants` (No 1,333 / Yes 262) and `sex` have 0 missing; `consent_age` has 19 missing (median-imputed). The defect is latent: it would bias silently if metadata or values change.
- **Root Cause**: C2 re-parses raw metadata with its own fallbacks instead of reading cleaned covariates.
- **Solution**: Fixed 2026-11-23 (T-2.3 d90dfdb, T-2.8 cd6b2fd): C2 reads cleaned tables only; `_is_missing` indicators; no zero-fill. (Earlier note: Not fixed. Planned (Reframe Plan §5.6 item 2): delete `_extract_metadata_covariates`; C2 reads the cleaned cohort tables with `_is_missing` indicators; fail fast if covariate sources are absent.)
- **Prevention**: Never impute a covariate without an indicator column; missing input files must raise, not default.

### 2026-11-22 - C2 Future-FC LME Conditions on Lagged Outcome With a Random Intercept (Dynamic-Panel Bias)
- **Issue**: `c2/run_c2.py:53` sets `fut_covs = ["index_log10_fc_same_day", "elapsed_days"] + curr_covs` and fits `future FC ~ feature + index FC + … + (1 | participant)`; `subtype_stratified.py:73` does the same. Index FC is correlated with the participant random intercept by construction, so the model is a short-panel dynamic model (~5 pairs per participant) subject to Nickell-type bias: biased coefficients and understated SEs for every future-FC feature effect. Source: second audit; model specification verified 2026-11-22.
- **Root Cause**: Random-intercept LME reused for a lagged-outcome design.
- **Solution**: Not fixed. Planned (§4.3 `RQ2c`, §5.4): population-averaged GEE on `Δy` with index FC as a covariate, independence working correlation, and bias-reduced cluster-robust SEs; future-FC signatures downgraded to exploratory.
- **Prevention**: Any model with the lagged outcome as a regressor must not also include a participant random intercept.

### 2026-11-22 - C3 Subgroup Calibration Audit Stratified by the Future Outcome (`c3/conformal.py:316-320`)
- **Issue**: `compute_subgroup_calibration_audit` builds `fc_range=remission_le50 / mild_50_250 / flare_ge250` from `future_fc`, the outcome being predicted. Coverage conditioned on `Y` does not describe prospective calibration (no clinician knows `Y` at prediction time), and coverage near the interval edges is mechanically lower for extreme `Y`. Reported "flare coverage" figures (e.g. `U2` 54/61 vs `U0` 53/61) are therefore retrospective error-regime diagnostics, not calibration guarantees. `webapp/export.py:186` and `web/src/world/data.js:31` reuse the same stratification. Verified 2026-11-22.
- **Root Cause**: Stratifier chosen from the available target column rather than a baseline-observable one.
- **Solution**: Not fixed. Planned (§4.4 `RQ3a`, §5.5): primary strata by `index_fc_same_day`; keep `future_fc` strata only as a labeled retrospective diagnostic.
- **Prevention**: Subgroup definitions for calibration must use information available at prediction time.

### 2026-11-22 - `le14d` Cohort Index FC Zero-Filled on 166 Pairs (`c1/features.py:910-915`) — Audit Entry Only
- **Issue**: In `_extract_m0_features`, when `index_log10_fc_same_day` exists as a column it is always used, and NaN values are filled with `0.0` (`:915`); the fallback to `most_recent_fc_at_or_before_index` runs only when the column is absent. In `reports/c1/c1_cohort_consecutive_le14d.csv` (611 pairs), 166 rows have NaN `index_log10_fc_same_day`, so these pairs get index FC = `0` (i.e. FC 0 µg/g) instead of their most recent FC. Any `le14d` model result is invalid. Verified 2026-11-22.
- **Root Cause**: Column-existence check instead of per-row fallback; `fillna(0.0)` on a log-FC value.
- **Solution**: Code fixed 2026-11-23 (T-2.5, 7aeb89a): index FC/horizon now raise when missing; `le14d` cohort remains dropped. (Earlier note: Not fixed. The `<= 14 d` sensitivity cohort is dropped in Amendment 1 (Reframe Plan Appendix B item 3), so this is logged for the record only. If the cohort is ever revived, use row-wise `combine_first` with `most_recent_fc_at_or_before_index` and never zero-fill FC.)
- **Prevention**: Never `fillna(0)` a log-scale clinical measurement; a missing FC needs a missingness indicator or exclusion.

### 2026-11-22 - Persistence MAE `0.2687` Hard-Coded in `c1/models.py:1277`
- **Issue**: `models.py:1277` hard-codes the persistence MAE `0.2687` (pooled over 371 pairs) while ML arms and Trial 2+ report a 5-fold unweighted mean (`0.2669`; folds of `60, 69, 83, 77, 82` pairs). Source: second audit; the two numbers are compared in reports as if they were the same quantity.
- **Root Cause**: Literal constant written into code instead of computed from the evaluated pairs; two different aggregation rules.
- **Solution**: Fixed 2026-11-23 (T-2.7, ac73ba6): computed from data. (Earlier note: Not fixed. Planned: compute persistence MAE from the evaluated pairs with the same aggregation as the models; code retired/rebuilt in Phase 2 (Reframe Plan §5.6).)
- **Prevention**: Never hard-code a result as a constant; every reported metric must be computed by the same aggregation rule.

### 2026-11-22 - Research Report Abstract Cites Stale `502` / `444` Counts
- **Issue**: `micro_trace/reports/MICRO_TRACE_C1_C2_C3_Research_Report.md` abstract (`L15`) cites full `502` visits / `444` pairs, whereas the cohort rebuild (2026-11-21 audit) verifies `503` full visits / `445` full pairs (`415` dev visits / `371` dev pairs). Source: second audit.
- **Root Cause**: Counts typed by hand into the abstract from an earlier (v1) cohort build.
- **Solution**: Not fixed. Planned: the report is marked superseded in Phase 7 and manuscript counts are generated from regenerated JSON (`build_manuscript_assets.py`).
- **Prevention**: Numbers in prose must be generated from report JSON/CSV and checked by `test_reporting_v2.py`.

### 2026-11-22 - C2 Small-N LME Inference Anti-Conservative (No REML df, Asymptotic Wald z) (`c2/lme_signatures.py#L291-L321`)
- **Issue**: Custom profile ML (`rss_weighted / n_obs`, no REML `N-p` df term) with an asymptotic Wald z-test (`df = infinity`) is used instead of Satterthwaite/Kenward-Roger `t`-df or `CR2` cluster-robust SEs, so p-values are anti-conservative at small participant counts. Source: second audit.
- **Root Cause**: Hand-written LME fit rather than a validated mixed-model or GEE implementation.
- **Solution**: Fixed 2026-11-23 (T-2.8, cd6b2fd): exact REML, Wald-t df = G − p_between; parity with statsmodels < 1e-9. (Earlier note: Not fixed. Planned (Reframe Plan §5.4): population-averaged GEE with bias-reduced cluster-robust (`CR2`) SEs and small-sample df; custom LME code retired.)
- **Prevention**: Use validated implementations with small-sample df corrections; report the df used.

### 2026-11-22 - C3 Conformal Quantile Uses Pair Count `n` Instead of Participant Count `G`, and Inner Folds Leak (`c3/conformal.py#L34-L157`)
- **Issue**: `conformal_quantile` uses the pair count `n` rather than the independent participant count `G`, and inner folds leak through pre-CV scaling, ungrouped `ElasticNetCV`, and reused `gkf` splits. Source: second audit (`conformal.py#L34-L157`, `#L159-L224`).
- **Root Cause**: Pairs treated as exchangeable units although several pairs per participant are correlated; preprocessing fitted before the inner CV split.
- **Solution**: Fixed 2026-11-23 (T-2.7b, 6971068): 1/m_p participant-weighted quantiles; grouped scaler-in-pipeline tuning; cross-fitted σ̂. (Earlier note: Not fixed. Planned (Reframe Plan §5.5): participant-level `G` quantiles with `1/m_p` weighting, grouped inner CV, and preprocessing fitted inside each fold.)
- **Prevention**: Conformal calibration quantiles use independent clusters; all preprocessing and tuning sit inside the fold that is being calibrated.

### 2026-11-22 - No Runtime Check That `fecalcal` and `fecalcal_ng_ml` Agree (`clinical/__init__.py#L45`)
- **Issue**: A comment claims `<1e-4` agreement between `fecalcal` and `fecalcal_ng_ml` but no runtime assertion enforces it (second audit). Orchestrator check 2026-11-22: on non-test participants, events with both copies differ by at most `9.7e-05` (rounding), so the values agree today.
- **Root Cause**: `fecalcal.combine_first(fecalcal_ng_ml)` harmonization relies on an unchecked assumption.
- **Solution**: Not fixed. Planned (Phase 2): add a runtime assertion (tolerance `1e-4`) in the harmonization step and record it in the `§5.7` FC audit.
- **Prevention**: Any documented data-equivalence claim gets an assertion in code.

### 2026-11-23 - `Abdominal pain = "None"` Read as Missing by pandas Default NA Parsing
- **Issue**: The HMP2 metadata stores the answer "None" for `Abdominal pain` on `1,044` rows (`340` metagenomics rows); it is the most common answer. `pd.read_csv` with default settings treats the literal string `"None"` as NA, so these answers become NaN, the cohort CSVs carry them as missing, and `M1` imputes them with the training median and sets `abdominal_pain_is_missing = 1`. Verified 2026-11-23 by reading the file with `keep_default_na=False`: `None` 1,044, `Mild` 895, `Moderate` 250, `Severe` 35, empty 3,309.
- **Root Cause**: pandas' default `na_values` include `"None"`, `"NA"`, `"N/A"`, `"null"` and similar; categorical clinical columns were read without `keep_default_na=False`.
- **Solution**: Fixed 2026-11-23 (T-2.2): shared parser in `c1/cohort.py` reads categorical columns with `keep_default_na=False`, maps to numeric codes before writing cohort CSVs; `reports/data_quality/categorical_parse_audit.csv` shows `n_unmapped = 0` and flags 1,044 default-NA collisions. Original plan: read categorical clinical columns with `keep_default_na=False` (empty string as the only NA marker), map `"none"` to `0`, and make the categorical parse audit report any value that collides with pandas' default NA strings.
- **Prevention**: Never read survey/categorical columns with pandas default NA parsing; the parse audit compares value counts with and without default NA handling.

### 2026-11-23 - Stale zero-sum list put failed MGX profiles into C2 (I-038)
- **Issue**: `DEFAULT_ZERO_SUM_SAMPLES = [MSM5LLDM, MSM5LLDS]` (v1 era) built the C2 cohort, but both profiles are valid in MetaPhlAn3/HUMAnN3, while `HSMA33IO`, `PSM7J1AW` (taxonomy 100% UNKNOWN) and `HSM6XRS8`, `HSM7J4QJ` (all-zero HUMAnN) were kept and entered RQ2a as zero-CLR rows (guilds as log10(1e-6)).
- **Root Cause**: hard-coded sample list instead of a data-driven check; the caches hold 11 species and 14 pathway all-zero profiles.
- **Solution**: owner decision 2026-11-23 (fix per family): C2 uses 318 IBD dev visits; a visit leaves only the families whose cache profile sums to 0 (species 316, pathways 314, 56 participants). C1 was unaffected (per-row zero check + `is_zero_sum_or_missing_omics` indicator). Commit `39e8b7d`.
- **Prevention**: never use hard-coded sample exclusion lists; derive failed profiles from the data per omics layer; Methods states the deviation from the frozen "317 visits".

### 2026-11-23 - Multiplicative replacement ignored the closure constant (I-037)
- **Issue**: non-zeros were scaled by `1 − n_zeros·δ`, which assumes rows sum to 1; the retained matrix is a subcomposition.
- **Solution**: scale by `1 − n_zeros·δ / c` with `c` the row total (Martín-Fernández 2003); fixed before any robustness result, with a test.

### 2026-11-23 - Concurrent heavy runs killed for low memory (I-036)
- **Issue**: C1 full run and C2 robustness at 6 jobs each on a 15.8 GB machine (~3 GB free) were OOM-killed.
- **Solution**: run heavy jobs sequentially with 2-3 joblib workers (`.orchestrator/v2/scratch/heavy_*.sh`).

