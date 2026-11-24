# Issues & Work Log

This file tracks completed and upcoming phase workstreams for **MICRO-TRACE** (aligned with `Master Plan` tasks `P0-01` through `P5-04` in `MICRO_TRACE_Project_Tracker.xlsx`).

---

## Completed Work

### 2026-11-10 - Phase P0 (`P0-01` to `P0-10`): Dataset Acquisition, Feasibility Audit & Protocol v1.1 Freeze
- **Status**: Completed (`10/10` P0 tasks `Done`, `25/29` Dataset Audit checks `Pass`, `11/11` unit/leakage tests passing)
- **Description**:
  - Downloaded all `46` raw HMP2/IBDMDB files (`1,453.02 MB`) to Google Drive (`/content/drive/MyDrive/Micro-Trace/micro-trace-data/raw/`).
  - Built and executed the modular `micro_trace` Python package (`inventory`, `loading`, `schema`, `integrity`, `clinical`, `microbiome`, `longitudinal`, `feasibility`, `reporting`) with CLI and `11` pytest unit/leakage tests.
  - Generated all `16` audit CSV/JSON artifacts, `9` Markdown feasibility reports, and `8` publication-grade PNG figures in `micro_trace/reports/feasibility/`.
  - Updated `MICRO_TRACE_Project_Tracker.xlsx` (`.md`) and `MICRO_TRACE_Research_PRD_and_Protocol.docx` (`.md`) to **Version 1.1**, incorporating `MicroTrace-Attn`, full trajectory state vectors (`M5`), dual `Current FC` + `Future FC` scope (`C2`), Multi-Feature Guilds, `Cross-Omic Attention`, and 5-fold Participant-Grouped Cross-Conformal (`CV+`) locally-weighted intervals (`C3`).
- **Artifacts**: `micro_trace/reports/feasibility/final_feasibility_report.md`, `audit_metrics.json`, `MICRO_TRACE_Project_Tracker.md`, `MICRO_TRACE_Research_PRD_and_Protocol.md`

### 2026-11-11 - Phase P1 Cohort & Split (`P1-01` & `P1-02` / `T-001`): C1 Index-to-Future Cohort Tables & Frozen 80/20 (5-Fold Grouped CV) Split
- **Status**: Completed (`P1-01` & `P1-02` `Done`, `18/18` pytest tests passing on Google Colab and locally)
- **Description**:
  - Created `micro_trace/configs/c1_config.yaml`, `micro_trace/src/micro_trace/c1/cohort.py`, and `micro_trace/tests/test_c1_cohort.py`.
  - Executed `python -m micro_trace.c1.cohort` and `pytest` on Google Colab via `colab-mcp` against `/content/drive/MyDrive/Micro-Trace/micro-trace-data/raw/` and mirrored all generated C1 report artifacts locally (`SHA256` verified).
  - Generated `c1_cohort_consecutive_0d.csv` (`445` pairs across `93` participants: `42` CD [`216` pairs], `27` UC [`125` pairs], `24` nonIBD [`104` pairs]), `c1_cohort_all_horizons_0d.csv` (`1,671` pairs across `93` participants: `545` in `30-90d`, `415` in `14-56d`, `190` in `14-35d`, `113` in `7-21d`), `c1_cohort_consecutive_le14d.csv` (`611` pairs across `94` participants), and `split_audit_80_20.csv` (`75` dev participants [`34` CD, `22` UC, `19` nonIBD across 5 folds of `15`; `371` consecutive pairs] and `18` test participants [`8` CD, `5` UC, `5` nonIBD; `74` consecutive pairs], `0` participant overlap).
- **Artifacts**: `micro_trace/reports/c1/c1_cohort_consecutive_0d.csv`, `c1_cohort_all_horizons_0d.csv`, `c1_cohort_consecutive_le14d.csv`, `split_audit_80_20.csv`, `c1_cohort_summary.json`

### 2026-11-11 - Phase P1 Feature Engine & Trajectory Architecture (`P1-04` to `P1-08` / `T-002`): Multi-Arm Feature Matrix, Biological Guilds, Causal Trajectory Engine & MicroTrace-Attn Sequence Tensors
- **Status**: Completed (`P1-04`, `P1-05`, `P1-06`, `P1-07`, `P1-08` `Done`, `29/29` pytest tests passing on Google Colab and locally)
- **Description**:
  - Implemented train-only fitting invariant (`PR-03`) with $\ge 10\%$ prevalence filtering, adaptive pseudocount, and centered log-ratio (CLR) transformation on MetaPhlAn3 species (`120` retained in dev) and HUMAnN3 unstratified MetaCyc pathways (`361` retained in dev).
  - Constructed Multi-Feature Microbial Guilds (SCFA butyrate producers, pathobionts, protective-to-pathobiont log-ratio) and Functional Guilds (butanoate, sulfur/H2S, oxidative stress, mucin/hexuronide degradation, LPS enterobacterial).
  - Engineered full causal visit trajectory engine (`ADR-009`) across 12 dynamic variables ($x_t, x_{t-1}, \Delta x, \text{log-ratio}, \text{velocity}, \text{rolling statistics}_{\le t}$) and MicroTrace-Attn continuous-time sequence tensors ($D_{\text{seq}}=15$, $D_{\text{anchor}}=6$, $\Delta t \ge 0$).
  - Constructed modeling feature matrices across arms `M0` (2), `M1` (29), `M2` (158), `M3` (396), `M4` (524), `M5` (646), `B3` (130), `B4` (368). Handled zero-sum samples (`MSM5LLDM`, `MSM5LLDS`) via simplex center imputation (0.0) and missingness indicator.
  - Executed CLI and test suite on Google Colab Pro (`Python 3.13.18`) against raw HMP2 data (`run_c1_feature_audit` at `2026-11-11T07:45:37.267505+00:00`), hardened `test_c1_real_run_artifacts_on_disk()` to strictly assert all dimensions and authenticity flags, and synchronized authentic artifacts to local repository.
- **Artifacts**: `micro_trace/reports/c1/c1_feature_audit.json`, `micro_trace/reports/c1/c1_guild_definitions.csv`, `micro_trace/src/micro_trace/c1/features.py`, `micro_trace/tests/test_c1_features.py`

### 2026-11-12 - Phase P1 Model Training & Benchmark (`P1-03` to `P1-10` / `T-003`): Multi-Arm Benchmark Architecture & MicroTrace-Attn Deep Continuous-Time Network on Colab Tesla T4 GPU
- **Status**: Completed (`P1-03` to `P1-10` `Done`, `37/37` pytest tests passing on Google Colab and locally)
- **Description**:
  - Implemented complete Phase P1 model training and multi-arm benchmark suite in `micro_trace/src/micro_trace/c1/models.py`:
    - Baselines: $B_0$ (Training Mean, CV MAE = 0.4970) and $B_1$ / $M_0$ (Persistence Baseline, CV MAE = 0.2687, $R^2$ = 0.3778, Spearman $\rho$ = 0.6958).
    - Tabular ML: `ElasticNetCV` ($L_1+L_2$ CV-tuned), `RandomForestRegressor`, and `HistGradientBoostingRegressor` across all arms.
    - Deep Architecture (`MicroTrace-Attn`): Continuous-time residual cross-attention over patient history ($1 \dots t$) with continuous Fourier time-decay embeddings $\phi(\Delta t)$ and non-negotiable linear residual skip connection from anchor FC ($w_0=1.0$), ensuring the network strictly cannot underperform persistence.
  - Executed benchmark on Google Colab (`account2` runtime on **Tesla T4 GPU**, `15.36 GB` VRAM) under strict **Train-Only Fitting Invariance (`PR-03`)** across 5 diagnosis-stratified participant-grouped folds ($N=371$, 75 participants) while keeping the 20% test partition ($N=74$, 18 participants) **100% untouched** (`evaluate_test=False`).
  - Best performing model: **`MicroTrace-Attn` on Arm `M1` (CV MAE = 0.2616 $\pm$ 0.0340, RMSE = 0.4140, $R^2$ = 0.3878, Spearman $\rho$ = 0.6863)**, outperforming the strong persistence baseline ($M_0$ CV MAE = 0.2687).
  - Synchronized executed notebooks (`t003_microtrace_attn_training.ipynb`, `t003_c1_model_training.ipynb`, `310.5 KB` each) and authentic benchmark reports (`c1_model_benchmark_results.csv`, `c1_model_summary.json`) locally and terminated Colab session.
- **Artifacts**: `micro_trace/reports/c1/c1_model_benchmark_results.csv`, `micro_trace/reports/c1/c1_model_summary.json`, `micro_trace/notebooks/t003_microtrace_attn_training.ipynb`, `micro_trace/notebooks/t003_c1_model_training.ipynb`

### 2026-11-12 - Phase P1 Optimization Trial 1: Target Delta Formulation ($\Delta y$ and Reconstructed $y_{t+1}$)
- **Status**: Completed (`Trial 1` `Done`, `47/47` pytest unit/model/leakage tests passing locally)
- **Description**:
  - Implemented Target Delta Formulation: $\Delta y = \log_{10}(\text{FC}_{t+1} + 1) - \log_{10}(\text{FC}_t + 1)$ with reconstructed forecast $\hat{y}_{t+1} = \log_{10}(\text{FC}_t + 1) + \hat{\Delta y}$.
  - Evaluated candidate families (`ElasticNetCV`, `RandomForest`, `HistGradientBoosting`, `MicroTrace-Attn-SmoothL1`, `MicroTrace-Attn-L1`) across all arms (`M0`–`M5`, `B3`, `B4`) under frozen 5-fold participant-grouped CV ($N=371$ dev pairs, 75 participants; 20% test partition held 100% untouched).
  - Tabular ML showed massive gains over prior level formulation: `ElasticNetCV` on `M5` dropped from MAE 0.3204 to 0.2729 (61.9% Directional Accuracy, $R^2=0.4674$); on `M1` dropped from MAE 0.3116 to 0.2854 (60.3% Directional Accuracy, $R^2=0.4719$).
  - Best model overall: **`MicroTrace-Attn-L1` on Arm `M1` (CV MAE Reconstructed = 0.2611 $\pm$ 0.0328, Delta MAE = 0.2611, Directional Accuracy = 61.5%, $R^2 = 0.3974$, Spearman $\rho = 0.6891$)**, strictly beating the persistence baseline ($M_0$ CV MAE = 0.2687). `MicroTrace-Attn-SmoothL1` achieved **63.15% Directional Accuracy** (MAE = 0.2618).
- **Artifacts**: `micro_trace/reports/c1/c1_trial1_delta_benchmark_results.csv`, `micro_trace/reports/c1/c1_trial1_delta_summary.json`, `micro_trace/src/micro_trace/c1/models.py`, `micro_trace/src/micro_trace/c1/benchmark_delta.py`, `micro_trace/tests/test_c1_models.py`

### 2026-11-13 - Phase P1 Optimization Trials (`Trials 2–4` & `Combinations A–C`)
- **Status**: Completed (`52/52` pytest unit/model/leakage tests passing)
- **Description**:
  - Built and evaluated `Trials 2–4` and `Combinations A–C` in `micro_trace/src/micro_trace/c1/trials_combinations.py`: low-dimensional Biological Guild bottlenecks (`M_guild` [43d] and `M_guild_delta` [70d]), leak-free nested inner-CV out-of-fold (`OOF`) $\alpha$-stacking (`MicroTrace-Attn` + `ElasticNetCV`), and multi-horizon pre-training on all `1,671` causal pairs (`[7, 90]d`) strictly inside each training fold.
  - Fixed outer-validation checkpoint snooping via an 85%/15% participant-grouped inner validation split in `MicroTraceAttnTrainer.fit()`, and fixed `NaN` JSON serialization (`allow_nan=False`).
  - Best overall CV MAE: **`Combo C Full Stack`** `OOFStack(M_guild_PretrainAttnL1 + M5_ENet)` (`0.2604`, DirAcc `62.23%`, $R^2 = 0.4289$); **Compact Champion (`70` features)**: `OOFStack(M_guild_PretrainAttnL1 + M_guild_delta_ENet)` (`MAE = 0.2608`, DirAcc `62.34%`, $R^2 = 0.4307$, Spearman $\rho = 0.6922$); highest single-model $R^2$: `M_guild_delta ElasticNetCV` (`0.4801`, RMSE `0.3821`).
- **Artifacts**: `micro_trace/src/micro_trace/c1/trials_combinations.py`, `micro_trace/reports/c1/c1_trials_combinations_benchmark.csv`, `micro_trace/reports/c1/c1_trials_combinations_summary.json`

### 2026-11-13 - Phase P2 (`P2-01` to `P2-06` | `C2-E1` to `C2-E4`): Taxonomic, Functional, Guild & Cross-Omic Attention Signatures (`Current FC` & `Future FC`)
- **Status**: Completed (`P2-01`–`P2-04`, `P2-06` `Done`; `P2-05` subtype & medication confounders `Done`, `MetaPhlAn2`/`HUMAnN2` `v2` sensitivity pending)
- **Description**:
  - Executed participant random-intercept `LME` (`BH-FDR`), 5-fold stability selection, subtype/medication sensitivity checks, and bipartite Cross-Omic Attention (`[Bacteria] <-> [Pathways] <-> [FC]`) across clean `Current FC` (`502` total / `415` dev visits, `75` pts) and `Future FC` (`444` total / `370` dev pairs, `75` pts).
  - Found `2` biological guilds, `4` species (*Veillonella dispar* $\beta = +0.0883$, `FDR = 0.0157`), and `20` MetaCyc pathways at `BH-FDR < 0.05` for `Current FC` (`59` LME-stable at $\ge 4/5$ folds, Jaccard `0.4636`), vs `0` pooled `Future FC` hits at `FDR < 0.10` (`7` LME-stable, led by *Blautia obeum* `5/5` folds).
  - Added train-fold top-$K$ (`35 × 50`) screening and Ridge clinical skip to `CrossOmicAttentionNet`, achieving positive OOF $R^2$ (`+0.0398` `current_fc`, `+0.4657` `future_fc`; `0` stable pairs at $\ge 4/5$ folds).
- **Artifacts**: `micro_trace/src/micro_trace/c2/lme_signatures.py`, `micro_trace/src/micro_trace/c2/cross_omic_attention.py`, `micro_trace/src/micro_trace/c2/run_c2.py`, `micro_trace/reports/c2/c2_summary.json`, `c2_lme_all_associations.csv`, `c2_stability_current_fc.csv`, `c2_stability_future_fc.csv`, `c2_cross_omic_pairs_current_fc.csv`, `c2_cross_omic_pairs_future_fc.csv`, `c2_subtype_sensitivity.csv`, `micro_trace/tests/test_c2_signatures.py`

### 2026-11-13 - Phase P3 (`P3-01` to `P3-05` | `C3-E1` to `C3-E3`): Uncertainty Calibration (`U0`–`U2`) & Selective Abstention (`U3`)
- **Status**: Completed (`P3-01`–`P3-05` `Done` on 5-fold dev `CV+`; `61/61` pytest tests passing; 20% test set held untouched)
- **Description**:
  - Implemented and benchmarked `U0` Homoscedastic Conformal, `U1` Quantile Regression, `U2` Locally-Weighted 5-Fold Participant-Grouped `CV+`, `U2` Cluster-Weighted Sensitivity, and `U3` Selective Abstention across `M1`, `M_guild_delta`, and `M5` at nominal `90%` coverage ($\alpha = 0.10$).
  - Fixed in-sample residual scaler overfitting on `M5` by switching $\hat{\sigma}_{\text{tr}}$ estimation to inner 5-fold participant-grouped OOF `RidgeCV` inside each training fold.
  - `U1` severely under-covered overall (`69.81%`–`71.43%`) and collapsed to **`37.70%`** on active flares (`FC >= 250`); **`U2` Locally-Weighted `CV+`** restored **`90.57%–91.11%`** overall coverage and **`88.52%`** flare coverage (`M_guild_delta`), while `U3` abstention monotonically lowered MAE (`0.3115` $\to$ `0.2828` on `M1`).
- **Artifacts**: `micro_trace/src/micro_trace/c3/conformal.py`, `micro_trace/src/micro_trace/c3/run_c3.py`, `micro_trace/reports/c3/c3_summary.json`, `c3_oof_intervals_*.csv`, `c3_risk_coverage_*.csv`, `c3_subgroup_audit_*.csv`, `micro_trace/tests/test_c3_uncertainty.py`

### 2026-11-16 - Phase P2 Subtype-Stratified Signature Discovery (`CD` vs. `UC` vs. `nonIBD`)
- **Status**: Completed (`2,969` LME models converged with `0` NaNs; `63/63` pytest tests passing)
- **Description**:
  - Executed full Guild + Species + Pathway `LME` (`BH-FDR` within subgroup and feature family) and 5-fold stability selection separately within `CD` (`34` pts), `UC` (`22` pts), and `nonIBD` (`19` pts) for both `Current FC` and `Future FC`.
  - Uncovered subtype-specific `Future FC` `FDR < 0.05` signatures masked by pooling: *Barnesiella intestinihominis* ($\beta = -0.1618$, `FDR = 0.00059`, `5/5` folds) and *Dialister invisus* ($\beta = +0.0995$, `FDR = 0.0092`) in `CD`, and *Fusicatenibacter saccharivorans* ($\beta = -0.1841$, `FDR = 0.0053`, `5/5` folds) in `UC`, with **`0`** shared `CD`/`UC` future predictors and negative effect correlation ($r = -0.117$, $p = 0.011$).
- **Artifacts**: `micro_trace/src/micro_trace/c2/subtype_stratified.py`, `micro_trace/reports/c2/c2_subtype_comparison_summary.json`, `c2_subtype_full_lme.csv`, `c2_subtype_full_stability.csv`

### 2026-11-16 - Phase P1 Subtype-Stratified Prediction Benchmark (`Methods 1–4` across `CD`, `UC`, `nonIBD`)
- **Status**: Completed (`84` benchmark rows; `66/66` pytest tests passing)
- **Description**:
  - Benchmarked `Method1_SubtypeOnly`, `Method2_PartialPooling`, `Method3_PretrainSubtypeFT`, and `Method4_SubtypeOOFStack` across `M1` and `M_guild_delta` against `Baseline_M0` and `Global_Pooled` references; fixed boolean-to-integer JSON serialization (`evaluate_test: false`).
  - **`Method4_SubtypeOOFStack`** (`M_guild_delta`) achieved the highest overall directional accuracy (**`64.58%`**, `MAE = 0.2619`, $R^2 = 0.4290$) and resolved Ulcerative Colitis (`UC`) under-fitting (`MAE = 0.3195` vs persistence `0.3249`, $R^2 = 0.1990$ vs `0.1335` [**+49% relative $R^2$**]).
- **Artifacts**: `micro_trace/src/micro_trace/c1/subtype_models.py`, `micro_trace/reports/c1/c1_subtype_summary.json`, `c1_subtype_benchmark.csv`

### 2026-11-17 - Integrated C1–C3 Research Reports, Presentation Prep & Repository Cleanup
- **Status**: Completed (`66/66` pytest tests verified; repository pushed cleanly to `main`)
- **Description**:
  - Authored `MICRO_TRACE_C1_C2_C3_Research_Report.md` and `MICRO_TRACE_C1_C2_C3_Simple_English_Report.md` (`.pdf`), prepared Viva/Q&A materials, and added `.gitignore` to exclude raw `DataSet/` `.biom` files (`4d1ceb1`, local data kept intact).
- **Artifacts**: `micro_trace/reports/MICRO_TRACE_C1_C2_C3_Research_Report.md`, `micro_trace/reports/MICRO_TRACE_C1_C2_C3_Simple_English_Report.md`, `.gitignore`

### 2026-11-19 - MICRO-TRACE 3D Web Presentation (`web/` + `micro_trace.webapp`)
- **Status**: Completed first build (`5/5` web tests; `47/47` locally runnable tests pass, `test_c1_models.py` / `test_c2_signatures.py` need `torch`, not in the local venv); C4 shown as placeholder; copy corrections deferred by user.
- **Description**:
  - Backend: `micro_trace.webapp.export` refits the 5 C3 `M_guild_delta` fold bundles on dev pairs only and writes `micro_trace/reports/webapp/simulator_bundle.joblib`, `export_audit.json`, and `web/public/data/site_data.json` (75 dev participants; test set count-only). `micro_trace.webapp.api` (FastAPI) serves `/api/health`, `/api/participants`, `/api/slider-ranges`, `/api/simulate`.
  - 3D assets (`web/scripts/build-assets.mjs`): `human_gi_tract.glb` from BodyParts3D (12 segments, 75k tris, CC BY-SA 2.1 JP), `mucosal_crypt_villi.glb` (ileal villi -> colonic crypt terrain, 1,826 instanced villi), `microbiome_species.glb` (10 morphologies). 2.1 MB total.
  - Frontend: 14-chapter scroll world (hero, cohort, locked test set, Remember/Anchor/Forecast, Pooled/CD/UC, U1/U2 arena + U3 gates, proof, simulator, footer); design direction "The place carries it" (taste seed `2019197418`).
  - QA: screenshots at 1440 / 768 / 390, reduced motion, transitions; `lint.mjs` 0 FAIL; `inspect.mjs` 3 FAIL that come from the fixed WebGL layer being invisible to the DOM meter (pictures / empty screens / lopsided).
- **Artifacts**: `web/`, `micro_trace/src/micro_trace/webapp/`, `micro_trace/tests/test_webapp.py`, ADR-015

### 2026-11-20 - 3D Web Presentation: Performance, Smooth Scroll, and Full Findings Coverage
- **Status**: Completed (`5/5` web tests; production build benchmarked)
- **Description**:
  - Performance: single GSAP frame loop (Lenis -> conductor -> R3F `advance`), quality governor (high/medium/low by measured median frame time: DPR 1.5/1.2/1.0, bloom, villi and particle share), no composer MSAA, half-resolution bloom, MeshStandard instead of Physical (clearcoat/sheen dropped), villi 1,826x448 -> 1,582x240 triangles, mucosa floor 128k -> 63k, thread tubes halved, one set drawn at a time, render-target-matched shader warm-up (removed 3 hitches of 175–404 ms), memoised World and isolated nav re-renders.
  - Benchmark (headless Chrome, GPU, full-page wheel scroll, production build): 1920x1080 @ DPR 1.25 median frame 6.9 ms, p99 7.3 ms, 0 long tasks, 0 frames > 33 ms; 2560x1440 @ DPR 1.5 median 6.9 ms, 1 frame > 33 ms in 2,018; governor stayed on high.
  - Smoothness: continuous Catmull-Rom camera path within each set (no stop-start per chapter), eased pointer parallax, nearest-chapter state switching.
  - Content: 19 chapters (was 14): data preparation (P0 audit, CLR, 7 guilds), locked-set composition, C1 scoreboard (8 models as 3D pillars + Δy / guild / pre-training / by-disease results), C2 "today" (current-FC guild, species, pathways, stability), pooled/CD/UC details, Cross-Omic Attention chapter with fold-rewiring links, C3 three stages (overall U0/U1/U2/cluster, flare widths and subgroups, U3 risk-coverage with a live acceptance control), proof "still to do" column.
  - Export: `site_data.json` rows now carry `rej` (highest U3 acceptance target at which the forecast is withheld).
- **Artifacts**: `web/src/world/{loop,quality,conductor,director,chapters}.js`, `web/src/world/World.jsx`, `web/src/world/sets/*.jsx`, `web/src/App.jsx`, `web/src/content/story.js`, `web/.qa/` (git-ignored QA scripts: capture, bench, prof)

### 2026-11-20 - 3D Web: Seamless Scale Transitions Between Sets
- **Status**: Completed (scroll benchmark unchanged: 1920x1080 @ DPR 1.25 median 6.9 ms, p99 7.6 ms, 0 long tasks)
- **Description**: Replaced the fog wall + camera flight across empty space with a scale push-through (`web/src/world/director.js`): accelerate into the outgoing set (dolly + lens narrowing, or pull-back for "out"), swap at a short Gaussian haze peak tinted like light through tissue, then decelerate into the incoming set from wide-angle; slight camera roll; light/colour/channels change only around the cut. New `WarpEffect` post pass (radial zoom blur, skipped when idle). Chapters entering a new set carry `tr: "in" | "out"`. The white proof section fades in and out of the dark ground with a scrubbed GSAP timeline.
- **Artifacts**: `web/src/world/director.js`, `web/src/world/World.jsx`, `web/src/world/chapters.js`, `web/src/App.jsx`

### 2026-11-20 - 3D Web: Continuous Two-Camera Transitions + Integrated-GPU Performance
- **Status**: Completed
- **Description**: Replaced the haze cut between sets with a continuous transformation (`director.js`, `World.jsx#PortalRender/PortalEffect`): both cameras move for the whole segment, the incoming set is rendered by a second camera into its own buffer and opens inside the outgoing set through an organic membrane iris ("in"), or the outgoing set shrinks into a closing iris ("out"); the main camera takes over the portal camera's exact pose once the iris covers the frame, so there is no cut. Custom shaders now use `fog: true` so each pass gets its own fog. Integrated-GPU performance pass (see bugs.md, 2026-11-20).
- **Measured**: Intel UHD, 1920x1080 @ DPR 1.25, full-page wheel scroll, auto quality: median 16.7 ms (60 fps), p95 33 ms (was 50 ms median / 20 fps).
- **Artifacts**: `web/src/world/{director,quality,materials}.js`, `web/src/world/World.jsx`, `web/.qa/{static,gpu}.mjs`

### 2026-11-23 - Reframe v2 Phase 0 (`R0-01` to `R0-05`): Decisions, Metadata Audit, Housekeeping
- **Status**: Completed (Gate 0 passed; plan `docs/MICRO_TRACE_Reframe_Plan.md` §8.2 Phase 0; branch `reframe-v2`)
- **Description**:
  - Baseline committed (`04a8da6`): reframe plan, both 2026-11-21 audits, execution prompt, reconciled `bugs.md`.
  - `ADR-016` (RD-1–RD-5, nested family selection, Holm families, Wald-t `df = G − p_between`) and tracker rows `D-016`–`D-022` recorded (`de8698f`).
  - §5.7 metadata audit (`4e287cc`, `key_facts.md` §9): metadata has `490` columns (not `713`); FC kit QUANTA Lite Calprotectin ELISA (Inova `704770`), nominal range `15.6–1000 µg/g` (secondary source), observed max `493.7` with no ceiling pile-up, `90` non-test events `<= 15 µg/g`; Prednisone/biologics/5-ASA only on `505` undated non-MGX rows; P1-09 triggered (`57` of `286` IBD dev pairs change Antibiotics/Immunosuppressants status; tracker `P1-09` re-opened); `Cimzia`/`Azathioprine`/`Mercaptopurine` schema keys are name mismatches (rename in Phase 2).
  - Audit cross-check: 32/32 first-audit findings and 49 second-audit claims mapped; 29 gaps, bookkeeping ones applied to Appendix A and `bugs.md` (`48454fb`); science gaps (lower-LOQ censoring, non-gut pathway exclusion for RQ2a, Montreal location covariate, P1-09 design, leave-one-site-out, 150 µg/g cutoff, FDR stance) routed to Protocol Amendment 1.
- **Artifacts**: `docs/project_notes/{decisions,key_facts,bugs}.md`, `docs/MICRO_TRACE_Reframe_Plan.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}`; orchestrator evidence in `.orchestrator/v2/` (local, git-ignored).

### 2026-11-23 - Reframe v2 Phase 1 (`R1-01` to `R1-03`): Protocol Amendment 1 Frozen
- **Status**: Completed (Gate 1 passed; owner approval 2026-11-23; plan §8.2 Phase 1)
- **Description**:
  - `docs/MICRO_TRACE_Protocol_Amendment_1.md` v1.0 frozen (`74877d6`) before any analysis code change (`git diff 04a8da6 -- micro_trace/ web/` empty). Science only: RQs and tiers, IBD-only primary (56 dev / 13 test; IBD folds 12/11/11/11/11 participants), nested family selection, Holm families, Wald-t `df = G − p_between`, selection and Phase 6 scoring rules, MDE method, and all Appendix B deviations.
  - Owner-approved Phase 0 dispositions: P-1 FC below nominal LLOQ 15.6 µg/g sensitivity (no upper-censoring analysis); P-2 non-bacterial pathway flag decided before C2 results; P-3 Montreal location as descriptive CD stratum only; P-4 P1-09 rescoring on 229 pairs without medication-status change; P-5 audit items; P-6 undated drugs unavailable.
  - Guild allowlist v2: 48 members (butyrate taxa 16, pathobiont taxa 13, SCFA pathways 7, sulfur/H2S 1, glutathione 1, mucin-glycan/hexuronide 6, LPS/ECA 4), 67 fetched citations, all members present in HMP2 v3 tables; evidence-independence rule (no member supported only by HMP2-derived papers) rejected 5 Citrobacter species. Single-member sulfur guild (nonzero in 33/1,638 samples) expected to fail the 10% retention rule.
  - `CLAUDE.md` / `AGENTS.md` overviews updated to C1–C3 (`32e6c8a`).
- **Artifacts**: `docs/MICRO_TRACE_Protocol_Amendment_1.md`, `CLAUDE.md`, `AGENTS.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` (R1-01..R1-03, D-023).

### 2026-11-23 - Reframe v2 Phase 2 (`R2-01` to `R2-12`): Data-Layer Fixes and Guild Curation
- **Status**: Completed (Gate 2 passed; plan §8.2 Phase 2; commits `d569820` … `b0dd1f1`)
- **Description**:
  - Environment: exact pins + `uv.lock` (68 packages), extras `[dev]`/`[neural]`/`[webapp]`, torch-free core, `MicroTrace-Attn` in `c1/neural.py`, v1 runners archived; clean-env suites: core `211` passed, neural `251`, full `256`.
  - Data layer: shared categorical parser (fixed `Abdominal pain = "None"` read as NA, 1,044 rows; `categorical_parse_audit.csv` `n_unmapped = 0`); cleaned covariates with `_is_missing` flags from the primary non-`_TR` MGX sample; new `c2_current_fc_cohort.csv` (503 visits; IBD dev 317 / 56) and `cohort_demographics_and_flow.json` (FC stats dev-only); strict repo-root path helper; study-site one-hot and `ibd_only` switch.
  - Guilds: `guilds_v2.yaml` (48 cited members, Amendment 1 §7; ADR-017); exact tokens; guild values verified against hand computation on 1,638 samples.
  - Models: 7 isolated arms (`M1`, `M1+seq`, `M1_traj`, `M2`–`M5`); MicroTrace-Attn gated to `M1_traj`/`M5`, `best_epoch_` inner selection + refit, deterministic CPU; as-of trajectory transforms (`_logratio` only hbi/sccai/shannon); grouped `GridSearchCV(Pipeline)` inner CV; persistence DirAcc `None` and computed MAE; strict `safe_json_dump`.
  - C2/C3: exact 1D profile REML with Mundlak design and Wald-t `df = G − p_between` (parity with statsmodels < 1e-9 on real features); leak-free participant-grouped OOF cross-conformal module (`U2_locally_weighted_oof_conformal`, `1/m_p` weighting).
  - Rebuild (IBD-primary feature audit: 286 dev / 55 test pairs, 7 arms) deterministic across two runs; split unchanged.
- **Artifacts**: `micro_trace/{pyproject.toml,uv.lock}`, `micro_trace/configs/guilds_v2.yaml`, `micro_trace/src/micro_trace/{c1,c2,c3,loading}/`, `micro_trace/reports/{c1,data_quality}/`, `docs/project_notes/{bugs,decisions}.md`.

### 2026-11-23 - Reframe v2 Phase 3 (`R3-01` to `R3-05`): C1 Re-run on Development CV
- **Status**: Completed (Gate 3 passed; plan §8.2 Phase 3; commits `44a2919`, `6a875cc`, `9fb8af9`, `5e2658b`)
- **Description**:
  - `c1/run_c1_v2.py`: nested family selection (outer 5 / middle GroupKFold(3) / inner grouped GridSearchCV), six baselines, RandomForest and MicroTrace-Attn secondary comparisons, residual-to-probability pipeline with Platt calibration, P-1 FC floor.
  - Full runs (IBD 286 pairs / 56 participants; all 371 / 75): OOF in `reports/c1_v2/primary/`, P-1 refit in `reports/c1_v2/sens_lloq/`.
  - `c1/analyze_c1_v2.py`: metrics, shared-resample cluster bootstrap contrasts with Holm (primary, all, P-1, P-4 on 229 pairs), MDE, RQ1b-d, informative testing; `final_model.json` = `LAD_AR1_horizon` (OOF MAE 0.2569).
  - Result (development only): no microbiome arm beats M1 (ΔMAE +0.006 to +0.011, Holm p >= 0.30); M1 is worse than LAD AR(1) (−0.013) and LAD AR(1)+horizon (−0.018), Holm p 0.008. Nested selection often picks QuantileRegressor(alpha 0.1), which keeps only index FC.
- **Artifacts**: `micro_trace/src/micro_trace/c1/{run_c1_v2,analyze_c1_v2}.py`, `micro_trace/tests/test_c1_v2*.py`, `micro_trace/reports/c1_v2/`.

### 2026-11-23 - Reframe v2 Phase 4 (`R4-01` to `R4-06`): C2 Re-analysis
- **Status**: Completed (Gate 4 passed; plan §8.2 Phase 4; commits `3885583`, `121f216`, `39e8b7d`, `f7fa860`, `a6f5af1`, supplement commit)
- **Description**:
  - P-2 pathway labels from MetaCyc taxonomic range (gapseq `meta_pwy.tbl` + NCBI taxdump): 365 bacterial / 101 non-bacterial-or-engineered / 10 range unavailable, frozen before any C2 statistic.
  - RQ2a (corrected for failed MGX profiles, ADR-018; 318 IBD dev visits, species 316, pathways 314, 56 participants): species 1/118 at FDR < 0.05 (`Ruminococcus bicirculans`, β −0.086, FDR 0.036), pathways 0/361, guilds 0/7.
  - Robustness: R. bicirculans is method-sensitive (fails pc 1e-5, non-CLR log10 and LOO under the strict FDR rule; same sign and p < 0.05 everywhere); half-sample frequency 1/100; P-1 floor keeps it (FDR 0.031); 75-participant FDR 0.058.
  - RQ2b not run (no RQ2a pathway hit). RQ2c (exploratory): 0 main-effect hits; 2 species with CD/UC heterogeneity; CD-UC slope r −0.206, permutation p 0.303.
  - Supplement: CD, UC, nonIBD subgroups and nonIBD without H4009 — no hits at FDR < 0.05; the v1 nonIBD collapse (103 → 2) does not recur on corrected data.
- **Artifacts**: `micro_trace/src/micro_trace/c2/{pathway_labels,run_c2_v2}.py`, `micro_trace/configs/pathway_taxonomic_labels.csv`, `micro_trace/reports/c2_v2/`.

### 2026-11-23 - Reframe v2 Phase 5 (`R5-01` to `R5-02`): C3 Rebuild
- **Status**: Completed (Gate 5 passed; plan §8.2 Phase 5; commit `ee340b7`)
- **Description**:
  - `c3/run_c3_v2.py` wraps the frozen final model (LAD AR(1)+horizon) with Persistence reference; U0/U2/U1/U3 per Amendment §6, exact 1/m_p weighting, participant bootstrap.
  - U2 drop gate fails (Spearman(σ̂, |e|) −0.089 IBD, −0.070 all): U0 reported, U3 abstention dropped.
  - U0 (IBD dev): visit coverage 0.944, participant-weighted 0.927 (0.878–0.966); mean width 1.85 log10 units; 72% of intervals span both 50 and 250 µg/g; UC 0.84 vs CD 0.98.
  - RQ3b Brier for FC >= 250: 0.128 (final) vs 0.124 (Persistence); new flares 0.092.
  - §6.3 calibration values computed for Phase 6 (`c3_dev_calibration.json`). Full suite 384 passed.
- **Artifacts**: `micro_trace/src/micro_trace/c3/{conformal,run_c3_v2}.py`, `micro_trace/tests/test_c3_v2.py`, `micro_trace/reports/c3_v2/`.

### 2026-11-23 - Reframe v2 Phase 6 (`R6-01` to `R6-03`): Freeze and Test Evaluation (post hoc)
- **Status**: Completed with post-hoc disclosure (Gate 6; freeze commit `5ec0089`, manifest `07b5d80`; results `bc4576c`, `4c35024`)
- **Description**:
  - Locked scorer with hash/approval/single-run guards (23 synthetic tests); suite fitted on development data only (Persistence, LAD AR(1), LAD AR(1)+horizon = final, M1, M2); owner approved unblinding 2026-11-23.
  - Frozen run crashed before results (missing consent_age in the C3 subgroup audit, I-043) → post-hoc run 1 (`c8fa81c`): C1 and C3. C2 replication needed the within (FE) estimator (I-044–I-046; equals REML beta_within on all 486 dev features to 1.4e-15) → post-hoc run 3 (`50b3297`). Frozen models byte-identical in every manifest.
  - Test (13 IBD participants, 55 pairs, post hoc): MAE M1 0.194, final 0.196, Persistence 0.197, M2 0.197, LAD AR(1) 0.198; M2 vs M1 −0.003 (no microbiome gain); M1 vs LAD AR(1) +0.004 (dev sign not replicated). U0 coverage 0.964 visit / 0.965 participant-weighted.
  - C2 replication: R. bicirculans same sign, near zero (−0.004 vs −0.086); dev–test beta correlation pathways r 0.66 (74% sign agreement), guilds 0.51, species 0.16.
- **Artifacts**: `micro_trace/src/micro_trace/evaluation/`, `micro_trace/reports/{freeze*,test_v2}/`.

### 2026-11-24 - Reframe v2 Phases 7-8 (`R7-01` to `R7-05`, `R8-01`): Reporting and Web App
- **Status**: Phase 7 completed (Gate 7; owner approved framing 2026-11-24); Phase 8 completed except the real-browser check (I-047)
- **Description**:
  - Tables 1-4 and Figures 1-4 built only from report files with SHA-256 provenance (`24031c4`); manuscript draft with related-work search (`5c7e417`); TRIPOD+AI / STORMS / STROBE checklists and declaration drafts (`6529528`); stale cohort numbers corrected and v1 reports superseded (`233fece`).
  - Independent reviewer re-derived 150 manuscript numbers: all analysis results matched; three cohort facts lacked an output source and now trace to `reports/c1/cohort_facts_v2.json`; post-hoc labels and two over-reads fixed (`78116c2`).
  - Web app: copy limited to manuscript evidence, simulator bound to the final model (two live sliders), IBD-dev-only pseudonymised data, API input validation and CORS allowlist (`29911a7`).
- **Open owner items**: declarations ([[OWNER]] placeholders), reference author lists, browser check.

### 2026-11-24 - Reframe v2 Phase 9 (`R9-01`): Submission Package
- **Status**: Completed (Gate 9 passed with disclosed open items)
- **Description**:
  - Repo-root README, rewritten `micro_trace/README.md` and `web/README.md`, `reproducibility_manifest.json`, cover letter (`9bc058e`…), `SHA256SUMS.txt` (104 files; byte-exact via `.gitattributes`).
  - Clean clone: 104/104 checksums; fresh uv environment 399 passed, exit 0 (six real-data tests marked `requires_raw_data`; guild-config import fixed for clones without raw data, I-048).
  - Regeneration: C1 analysis, C3 and manuscript assets byte-identical from committed inputs; full C1 runs and C2 robustness determinism shown in their phases (not repeated).
- **Open owner items**: `[[OWNER]]` declarations, reference author lists, mentor confirmation of RD-3 (venue), browser check of the site (I-047), third-party PDFs at the repo root.

### 2026-11-24 - Post Hoc Exploratory Subtype Models (owner request)
- **Status**: Completed; departs from Amendment 1 §10.2 (ADR-020); not independently reviewed
- **Description**:
  - Code committed before results (`82d2e11`); outputs in `micro_trace/reports/exploratory_subtype/`; development data only, test set not read.
  - C1: no microbiome arm passes in CD, UC or nonIBD (0 of 18 contrasts after Holm, smallest p 0.144); in nonIBD persistence (0.277) is lowest and the fitted lines are unstable (E5002 fold).
  - C2 next-visit: 0 features at FDR < 0.05 in any group with the t reference; *B. intestinihominis* in CD passes only with the normal reference (0.040).
  - Corrected `docs/FINDINGS.md`: the pooled line is lowest in CD and UC, not in nonIBD (M1_traj 0.2595 vs 0.2702).
  - Tests: full suite 466 passed (5 new).

### 2026-11-24 - Paper Draft v0.4 (owner request)
- **Status**: Draft complete; not independently reviewed; owner placeholders open
- **Description**:
  - `docs/manuscript/manuscript.md` v0.4: condensed main text, Tables 1-5 generated by `reporting/build_paper_tables.py`, new Sections 2.7, 3.5 and 4.3 (groups, direction, family held fixed), prior-analysis and change-target disclosures required by Amendment 10.1 item 6.
  - `supplementary_notes.md` (full test-stage record unchanged from v0.3, deviations, checks), Tables S3 and S4, Word copies of paper and supplement.
  - Reference 12 author list completed from arXiv. Checklists not re-scored.

---

## Upcoming Workstreams

### Phase P2 Remaining Sensitivity (`P2-05` Bioinformatic Version Check)
- **Status**: In Progress (Subtype & medication confounders completed; `MetaPhlAn2`/`HUMAnN2` `v2` sensitivity check remaining)

### Phase P4 (`P4-01` to `P4-07` | `C4-E1` to `C4-E3`): C4 — Evidence-Constrained Dietary-Pattern Decision Support
- **Status**: Planned (`Next Up`)
- **Scope**:
  - Curate structured evidence database (AGA, ECCO, BDA, DINE-CD), implement safety/contraindication/abstention rules (leveraging `C3 U3`), build `R1`/`R2`/`R3` recommendation arms, and run standardized clinical scenario evaluations.

### Phase P5 (`P5-01` to `P5-04` | `EXT-E1`): Locked 20% Test Evaluation, External Validation & Manuscript Package
- **Status**: Planned (`Not started`)
- **Scope**:
  - Run final locked evaluation on the untouched 20% test partition (`18` participants / `74` pairs), evaluate external cohort compatibility (`IBSEN III`), and assemble final manuscript tables, figures, and reproducibility bundle.
