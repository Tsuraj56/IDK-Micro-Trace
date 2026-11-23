# Key Project Facts & Configuration

This file stores verified non-sensitive constants, dataset metrics, file paths, and environment details for the **MICRO-TRACE** project.

---

## 0. Project Vision & Guiding Goal

- **Core Mission**: MICRO-TRACE is not just about building a predictive model or publishing a paper—the goal is to **make genuine contributions to both the IBD/microbiome domain and AI/ML methodology, and push the science further**.
- **Domain Contribution (IBD & Microbiome Science)**: Separate concurrent inflammation drivers (`Current FC`) from early-warning transition signals (`Future FC`), uncover subtype-specific biology (`CD` vs. `UC` vs. `nonIBD`) masked by pooled analyses, and bridge microbiome/uncertainty signals into safe, evidence-constrained clinical dietary-pattern decision support (`C4`).
- **AI/ML Contribution (Methodological Rigor)**: Advance strictly causal longitudinal modeling (`MicroTrace-Attn` with continuous-time encodings anchored on linear persistence), honest uncertainty quantification under flare-induced distribution shift (`U2` locally-weighted `CV+` + `U3` selective abstention), and zero-leakage evaluation standards for modest-N longitudinal cohorts.

---

## 1. Environments & Paths

### Local Windows Workspace
- **Project Root**: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace`
- **Python Package Root**: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace`
- **Local Virtual Environment**: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\.venv\Scripts\python.exe`
  - Installed packages include: `pandas`, `numpy`, `scipy`, `matplotlib`, `seaborn`, `pyyaml`, `pytest`, `openpyxl`, `python-docx`
- **Phase P0 Feasibility Reports & Figures**:
  - CSV/JSON/MD outputs: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\reports\feasibility\`
  - Figures (8 PNGs): `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\reports\feasibility\figures\`
- **Phase P1 (`C1`) Cohort, Split & Benchmark Reports**:
  - CSV/JSON outputs: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\reports\c1\`
- **Phase P2 (`C2`) Signature, Cross-Omic Attention & Subtype Reports**:
  - CSV/JSON outputs: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\reports\c2\`
- **Phase P3 (`C3`) Conformal Uncertainty & Abstention Reports**:
  - CSV/JSON outputs: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\reports\c3\`
- **Integrated Research Reports (Components `C1`–`C3`)**:
  - Technical Report: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\reports\MICRO_TRACE_C1_C2_C3_Research_Report.md`
  - Simple English Report: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\micro_trace\reports\MICRO_TRACE_C1_C2_C3_Simple_English_Report.md` (and `.pdf`)
- **Tracking & Protocol Documents**:
  - Excel Tracker: `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\MICRO_TRACE_Project_Tracker.xlsx` (and `.md`)
  - Research PRD & Protocol (`v1.1`): `d:\IDK-projects\IDK--PS-projects\IDK-Micro-Trace\MICRO_TRACE_Research_PRD_and_Protocol.docx` (and `.md`)

### Google Colab Pro & Google Drive Runtime
- **MCP Server**: `colab-mcp` (`open_colab_browser_connection`)
- **Google Drive Root**: `/content/drive/MyDrive/Micro-Trace`
- **Raw HMP2 Dataset Directory (`46` files, `1,453.02 MB`)**: `/content/drive/MyDrive/Micro-Trace/micro-trace-data/raw`
- **Download Manifest**: `/content/drive/MyDrive/Micro-Trace/micro-trace-data/download_manifest.csv`
- **Colab Package Mirror**: `/content/drive/MyDrive/Micro-Trace/micro_trace`

---

## 2. Verified HMP2 / IBDMDB Cohort & Audit Constants (Frozen from Phase P0)

### Overall Cohort & Metadata (`hmp2_metadata_2018-08-20.csv`)
- **Total Metadata Rows**: `5,533` rows across ~~`713`~~ `490` columns (corrected 2026-11-22, T-0.2: the file has 490 columns; 713 was wrong) and `11` `data_type` layers
- **Unique Participants**: `131` (`66` CD, `38` UC, `27` nonIBD -> `104` total IBD)
- **Unique Physical Collection Events (`site_sub_coll`)**: `2,302` (`1,769` stool collection events; `100%` have valid `date_of_receipt` with `0` temporal inversions against `week_num`)
- **Unique `External ID`s**: `2,892` across all layers (`100%` unique within a single `data_type`, e.g., `1,638/1,638` in `metagenomics`, but reused across omics layers)

### Fecal Calprotectin (FC) Outcome Semantics
- **Source Columns**: `fecalcal` (`1,883` non-null rows) and `fecalcal_ng_ml` (`121` non-null rows)
- **Harmonization Rule**: `fc_combined = df["fecalcal"].combine_first(df["fecalcal_ng_ml"])` (verified identical to `< 1e-4` across shared `site_sub_coll` visits; values `3.45–493.7` in standard ELISA $\mu\text{g/g}$ stool scale)
- **Unique Stool Collection Events with FC**: `636` visits across `98` participants (`median = 70.62`, `IQR = 17.00–218.20`; corrected 2026-11-23 from the cached visit store, numpy linear percentiles; `116` visits $\le 15.0$, `95` visits $\ge 250.0$)
- **Target Transformation**: $y = \log_{10}(\text{FC} + 1)$

### Shotgun Metagenomics (`MGX`) & Multi-Omics Availability
- **Raw `MGX` Samples**: `1,638` samples $\rightarrow$ **`1,595` unique `site_sub_coll` physical visits** after deduplicating `43` `_TR` / `_P` technical replicates
- **Taxonomic Tables (`100%` matched: `1,638/1,638` samples)**:
  - **Primary (`MetaPhlAn3`)**: `taxonomic_profiles_3.tsv.gz` (`932` clades: `578` species, `187` genera; `159` species $\ge 10\%$ prevalence; `2` zero-sum samples `MSM5LLDM`, `MSM5LLDS` excluded)
  - **Sensitivity (`MetaPhlAn2`)**: `taxonomic_profiles.tsv.gz` (`1,479` clades)
- **Functional Tables (`100%` matched: `1,638/1,638` samples)**:
  - **Primary (`HUMAnN3`)**: `pathabundances_3.tsv.gz` (`22,113` total features; **`478` unstratified MetaCyc pathways**, `410` at $\ge 10\%$ prevalence) & `ecs_3.tsv.gz` (`167,854` features)
  - **Sensitivity (`HUMAnN2`)**: `pathabundances.tsv.gz` (`10,884` features) & `ecs.tsv.gz` (`108,433` features)
- **Other Modalities**:
  - **`16S` (`taxonomic_profiles.tsv.gz`)**: `178` samples — `100%` `biopsy_16S` (`0` FC rows; excluded from stool FC modeling)
  - **`MTX` (Metatranscriptomics RNA)**: `833` samples (`795` unique `site_sub_coll` visits) — secondary expression sensitivity only

### Sample Matching & Longitudinal Forecast Pairs
- **Exact Same-Visit (`0d` via `site_sub_coll`) `MGX + FC` Matches**: **`503` unique visits** (`522` MGX runs) across **`95` participants** (Primary C2 Current-FC cohort & Primary C1 index cohort)
- **Causal Prior/Same-Day (`<=14d`) `MGX + FC` Matches**: **`686` unique visits** across **`96` participants** (Primary C1 matching sensitivity cohort)
- **Participants with $\ge 2$ Matched `MGX + FC` Visits**: **`90` participants** (`66` IBD: `44` CD, `22` UC; `24` nonIBD)
- **Consecutive Next-FC Forecast Pairs (Primary C1 & C2 Future-FC Cohort)**:
  - **`445` pairs across `93` participants** (`69` IBD [`42` CD (`216` pairs), `27` UC (`125` pairs) -> `341` IBD pairs]; `24` nonIBD [`104` pairs]; median gap `56.0d`, `IQR = 22.0–70.0d`)
- **Consecutive Next-FC Pairs with Causal Prior/Same-Day (`<=14d`) Index FC (`c1_cohort_consecutive_le14d.csv`)**:
  - **`611` pairs across `94` participants** (`506` dev pairs, `104` test pairs, `1` unassigned pair [`M2086`, who has no `0d` index visit])
- **All-Future Causal Pairs (`1,671` pairs across `93` participants) by Horizon Window**:
  - `7–21d`: `113` pairs (`36` participants, `26` IBD)
  - `14–35d`: `190` pairs (`44` participants, `35` IBD)
  - `14–56d`: `415` pairs (`84` participants, `63` IBD)
  - `30–90d`: `545` pairs (`88` participants, `65` IBD)

### Frozen Participant Partition (`seed = 42`, `split_audit_80_20.csv`)
- **80% Development Set**: **`75` participants** (`34` CD, `22` UC, `19` nonIBD; `371` consecutive `0d` pairs; partitioned into **5 diagnosis-stratified participant-grouped folds** `0..4` with exactly `15` participants per fold for CV tuning, C2 stability selection, and C3 `CV+` cross-conformal calibration)
- **20% Untouched Final Test Set**: **`18` participants** (`8` CD, `5` UC, `5` nonIBD; `74` consecutive `0d` pairs; `cv_fold = -1`, strictly held out until final evaluation)
- **Participant Overlap**: **`0` participants** shared between Development and Test sets (`split_audit_80_20.csv`)

---

## 3. Verified Phase P1 (`C1`) Feature Engineering & Trajectory Engine Constants

### Real HMP2 Data Execution (`c1_feature_audit.json`, timestamp `2026-11-11T07:45:37.267505+00:00`)
- **Execution Environment**: Google Colab Pro / Linux (`Python 3.13.18`), executed against raw HMP2 tables in `/content/drive/MyDrive/Micro-Trace/micro-trace-data/raw`.
- **Artifact Verification**:
  - `c1_feature_audit.json` (3,005 bytes, SHA-256: `6EEC14DB747ACC681D11E627EA86F6FBD0A39C7E27B17C4D2702AA4B81768A36`)
  - `c1_guild_definitions.csv` (12,560 bytes, SHA-256: `BCDA67503247ED2F188487DC2AA289CE438516606004A6FAF4283D207D05D381`)
- **Primary Cohort**: `c1_cohort_consecutive_0d.csv` (`445` pairs across `93` participants: `371` dev pairs [`75` participants], `74` test pairs [`18` participants]).
- **Prevalence Threshold**: $\ge 10\%$ in training development set (`dev_pairs`, `N=371`).
  - Total MetaPhlAn3 species: `578` (genera: `187`); **retained in dev**: `120` species.
  - Total HUMAnN3 unstratified MetaCyc pathways: `476`; **retained in dev**: `361` pathways.
  - 5-Fold retained species counts: `fold_0`: 122, `fold_1`: 121, `fold_2`: 124, `fold_3`: 121, `fold_4`: 122.
  - 5-Fold retained pathway counts: `fold_0`: 363, `fold_1`: 360, `fold_2`: 363, `fold_3`: 358, `fold_4`: 361.
- **CLR Simplex Pseudocounts**:
  - `species_pseudocount_train_dev`: $7.50 \times 10^{-7}$ (0.5 * min positive relative abundance in train dev)
  - `pathway_pseudocount_train_dev`: $5.85 \times 10^{-7}$ (0.5 * min positive relative abundance in train dev)
- **Biological Guild Matches (`c1_guild_definitions.csv`)**:
  - `guild_scfa_butyrate`: 19 species
  - `guild_pathobiont`: 53 species
  - `fguild_scfa_butanoate`: 21 pathways
  - `fguild_sulfur_h2s`: 6 pathways
  - `fguild_oxidative_stress`: 2 pathways
  - `fguild_mucin_hexuronide`: 8 pathways
  - `fguild_lps_enterobacterial`: 5 pathways
- **Arm Feature Dimensions**:
  - `M0` (Minimal Clinical): `2`
  - `M1` (Expanded Clinical): `29`
  - `M2` (Clinical + Alpha/Beta Diversity + Guilds): `158`
  - `M3` (Clinical + Filtered CLR Species): `396`
  - `M4` (Clinical + Filtered CLR Species + Filtered CLR Pathways): `524`
  - `M5` (M4 + Trajectory State Representation ADR-009): `646`
  - `B3` (Microbiome-Only Filtered CLR Species): `130`
  - `B4` (Microbiome-Only Filtered CLR Species + Filtered CLR Pathways): `368`
- **MicroTrace-Attn Tensor Dimensions**:
  - `max_seq_len`: 25
  - `d_seq`: 15
  - `d_anchor`: 6
  - `strictly_causal_temporal_deltas`: True (min $\Delta t = 0.0$ days)
- **Zero-Sum Sample Handling**:
  - Flagged zero-sum samples: `MSM5LLDM`, `MSM5LLDS` (imputed to geometric simplex center 0.0 with indicator `is_zero_sum_or_missing_omics=1`).

---

## 4. Verified Phase P1 (`C1`) Model Benchmark Constants (`T-003`, `2026-11-12`)

### Real GPU Execution (`c1_model_summary.json`, timestamp `2026-11-12T06:46:05.990664+00:00`)
- **Execution Environment**: Google Colab Pro (`account2` runtime on **Tesla T4 GPU**, `15.36 GB` VRAM, Driver `580.82.07`, CUDA `13.0`, PyTorch `2.6.0+cu124`).
- **Artifact Verification**:
  - `c1_model_benchmark_results.csv` (`1,786` bytes, SHA-256: `F0D11A7BB17BD60F2582F72B9735A75AEB049E5D9051EC9CA4E75E54784BE746`)
  - `c1_model_summary.json` (`8,154` bytes)
  - `t003_microtrace_attn_training.ipynb` (`310,488` bytes, fully executed with outputs)
  - `t003_c1_model_training.ipynb` (`310,488` bytes, fully executed with outputs)
- **Evaluated Modeling Arms (`8`)**: `M0`, `M1`, `M2`, `M3`, `M4`, `M5`, `B3`, `B4`.
- **Evaluated Model Families (`4`)**: `ElasticNetCV`, `RandomForestRegressor`, `HistGradientBoostingRegressor`, and `MicroTrace-Attn`.
- **Participant-Grouped 5-Fold Development Set**: `dev_pairs_count = 371` across `75` disjoint participants (folds `0..4`, `15` participants/fold).
- **Test Partition Status**: `test_pairs_count = 0`, `test_partition_status = "untouched_held_out"` (`18` participants, `74` pairs strictly preserved).
- **Benchmark Performance Metrics (Sorted by 5-Fold CV MAE on $\log_{10}(\text{FC}+1)$)**:
  - **$B_0$ (Mean Baseline)**: CV MAE = `0.4970`, RMSE = `0.5367`, $R^2$ = `0.0000`, Spearman $\rho$ = `0.0000`
  - **$B_1$ / $M_0$ (Persistence Baseline)**: CV MAE = `0.2687`, RMSE = `0.4233`, $R^2$ = `0.3778`, Spearman $\rho$ = `0.6958`
  - **Top Model — `MicroTrace-Attn` on Arm `M1`**: CV MAE = `0.2616` ($\pm$ `0.0340`), RMSE = `0.4140`, $R^2$ = `0.3878`, Spearman $\rho$ = `0.6863` (`-2.64%` error reduction vs persistence)
  - **`MicroTrace-Attn` on Arm `M5` (Trajectory Vectors)**: CV MAE = `0.2635` ($\pm$ `0.0324`), RMSE = `0.4144`, $R^2$ = `0.3879`, Spearman $\rho$ = `0.6870`
  - **`MicroTrace-Attn` on Arm `B3`**: CV MAE = `0.2640` ($\pm$ `0.0329`)
  - **`MicroTrace-Attn` on Arm `B4`**: CV MAE = `0.2641` ($\pm$ `0.0327`)
  - **`MicroTrace-Attn` on Arm `M4` (Full Multi-Omics)**: CV MAE = `0.2642` ($\pm$ `0.0323`)
  - **`MicroTrace-Attn` on Arm `M2`**: CV MAE = `0.2643` ($\pm$ `0.0326`)
  - **`MicroTrace-Attn` on Arm `M3`**: CV MAE = `0.2645` ($\pm$ `0.0331`)
  - **ElasticNet Top**: Arm `M1` CV MAE = `0.3116` ($\pm$ `0.0306`), Arm `M5` CV MAE = `0.3204`
  - **Random Forest Top**: Arm `M1` CV MAE = `0.3230` ($\pm$ `0.0342`), Arm `M5` CV MAE = `0.3313`
  - **HistGradientBoosting Top**: Arm `M1` CV MAE = `0.3359` ($\pm$ `0.0391`), Arm `M5` CV MAE = `0.3558`
  - **Non-Omics Tabular Baselines ($B_3$, $B_4$)**: Collapse without omics (CV MAE `0.4669`–`0.4922`, negative or near-zero $R^2$).
- **Test Suite Verification**: `37/37` pytest unit and leakage tests passed cleanly in the live Colab runtime (`8.00s`) and locally (`15.67s`).

---

## 5. Verified Phase P1 (`C1`) Optimization Trials (`Trials 1–4`, `Combos A–C`) & Subtype-Stratified Constants (`2026-11-13` & `2026-11-16`)

- **Artifacts**:
  - `c1_trial1_delta_summary.json` (`c1_trial1_delta_benchmark_results.csv`)
  - `c1_trials_combinations_summary.json` (`c1_trials_combinations_benchmark.csv`)
  - `c1_subtype_summary.json` (`c1_subtype_benchmark.csv`)
- **Guild Bottleneck Feature Dimensions**: `M_guild` = `43`, `M_guild_delta` = `70`, `M5` (with delta covariates) = `648`.
- **Top Pooled Optimization Models (`N = 371` dev pairs across `75` participants; `Persistence M0`: CV MAE = `0.2669`, $R^2$ = `0.3721`, Spearman $\rho$ = `0.6876`, DirAcc = `0.0%`)**:
  - **Best Overall MAE (`Combo C Full Stack`)**: `OOFStack(M_guild_PretrainAttnL1 + M5_ENet)` (`691` dim) -> CV MAE = `0.2604` ($\pm$ `0.0317`), DirAcc = `62.23%`, $R^2$ = `0.4289`, RMSE = `0.4003`, Spearman $\rho$ = `0.6878`.
  - **Compact Champion (`Combo C`, `70` dim)**: `OOFStack(M_guild_PretrainAttnL1 + M_guild_delta_ENet)` -> CV MAE = `0.2608` ($\pm$ `0.0312`), DirAcc = `62.34%`, $R^2$ = `0.4307`, RMSE = `0.3996`, Spearman $\rho$ = `0.6922`.
  - **Highest Single-Model $R^2$ & Lowest RMSE (`Combo A`)**: `M_guild_delta ElasticNetCV` (`70` dim) -> CV $R^2$ = `0.4801`, RMSE = `0.3821`, MAE = `0.2769`, DirAcc = `62.19%`, Spearman $\rho$ = `0.6854`.
  - **Highest Pooled Directional Accuracy**: `M1 MicroTrace-Attn-SmoothL1` (`63.15%`, MAE = `0.2618`) and `Combo B OOFStack(M5_AttnL1 + M5_ENet)` (`63.12%`, MAE = `0.2624`, $R^2$ = `0.4322`).
- **Subtype-Stratified Prediction (`c1_subtype_summary.json`, `84` rows across `CD`: `178` pairs / `34` pts; `UC`: `108` pairs / `22` pts; `nonIBD`: `85` pairs / `19` pts)**:
  - **Overall Weighted (`371` pairs / `75` pts)**: `Method4_SubtypeOOFStack` (`M_guild_delta`) -> CV MAE = `0.2619`, $R^2$ = `0.4290`, DirAcc = **`64.58%`**.
  - **`CD`**: Best MAE = `0.2239` (`Global_Pooled M1`), `Method2_PartialPooling M1` MAE = `0.2241`, `Method4_SubtypeOOFStack M1` MAE = `0.2245` / $R^2$ = `0.4789` (`M_guild_delta` DirAcc = `63.62%`).
  - **`UC`**: `Method4_SubtypeOOFStack` (`M_guild_delta`) -> CV MAE = **`0.3195`** (vs persistence `0.3249`), $R^2$ = **`0.1990`** (vs persistence `0.1335`, **+49% relative $R^2$**), DirAcc = `62.81%` (`M1` DirAcc = `65.51%`).
  - **`nonIBD`**: Best MAE = `0.2482` (`Global_Pooled M_guild_delta ENet`), `Method4_SubtypeOOFStack` (`M_guild_delta`) DirAcc = **`68.38%`** (MAE = `0.2554`).

---

## 6. Verified Phase P2 (`C2`) Biological Signatures, Stability & Subtype-Stratified Constants (`2026-11-13` & `2026-11-16`)

- **Artifacts**: `c2_summary.json`, `c2_lme_all_associations.csv`, `c2_stability_current_fc.csv`, `c2_stability_future_fc.csv`, `c2_cross_omic_pairs_current_fc.csv`, `c2_cross_omic_pairs_future_fc.csv`, `c2_subtype_sensitivity.csv`, `c2_subtype_comparison_summary.json`, `c2_subtype_full_lme.csv`, `c2_subtype_full_stability.csv`.
- **Clean Cohorts**:
  - `Current FC`: `502` total clean visits (`95` pts) -> `415` dev visits (`75` pts).
  - `Future FC`: `444` total clean pairs (`93` pts) -> `370` dev pairs (`75` pts).
- **Pooled `Current FC` LME (`BH-FDR < 0.05`)**: `2` guilds (`guild_pathobiont_log` $\beta = +0.0840$, `FDR = 0.0017`; `guild_protective_vs_pathobiont_logratio` $\beta = -0.0745$, `FDR = 0.0067`), `4` species (led by *Veillonella dispar* $\beta = +0.0883$, `FDR = 0.0157`), and `20` MetaCyc pathways (led by `KETOGLUCONMET-PWY` $\beta = +0.1003$, `FDR = 0.0005` and `PWY-5675` nitrate reduction V $\beta = +0.0976$, `FDR = 0.0005`). (`2` guilds, `9` species, `32` pathways at `FDR < 0.10`).
- **Pooled `Current FC` 5-Fold Stability ($\ge 4/5$ folds)**: `59` LME-stable (Jaccard `0.4636`), `31` ENet-stable (Jaccard `0.3203`), `17` RF-stable (Jaccard `0.3481`).
- **Pooled `Future FC` LME & Stability**: `0` individual features at `BH-FDR < 0.10`; `7` LME-stable (Jaccard `0.1607`, led by *Blautia obeum* `5/5` folds $\beta = -0.0665$, `COLANSYN-PWY` `4/5` folds, `PRPP-PWY` `4/5` folds), `11` ENet-stable, `12` RF-stable.
- **Cross-Omic Attention (`35` screened taxa $\times$ `50` screened pathways + Ridge clinical skip)**:
  - `Current FC`: OOF MAE = `0.4481`, OOF $R^2$ = `+0.0398` (`4/5` folds positive), Spearman $\rho$ = `0.3055`.
  - `Future FC`: OOF MAE = `0.2938`, OOF $R^2$ = `+0.4657` (`5/5` folds positive), Spearman $\rho$ = `0.6727`.
  - Pair-level attention weights: `0` pairs stable at $\ge 4/5$ folds.
- **Subtype-Stratified `Current FC` (`CD`: `196` visits / `34` pts; `UC`: `121` visits / `22` pts; `nonIBD`: `98` visits / `19` pts)**:
  - `CD`: `3` at `FDR < 0.05` (*Bacteroides fragilis* $\beta = +0.1383$, `FDR = 0.0107`; *Alistipes indistinctus* $\beta = -0.1205$, `FDR = 0.0107`; *Barnesiella intestinihominis* $\beta = -0.1346$, `FDR = 0.0398`), `14` at `FDR < 0.10`, `44` LME-stable.
  - `UC`: `1` at `FDR < 0.05` (`GOLPDLCAT-PWY` $\beta = -0.1923$, `FDR = 0.0099`), `22` LME-stable.
  - `nonIBD`: `106` at `FDR < 0.05` (`3` guilds, `103` pathways), `112` LME-stable (exploratory due to `N = 19` participants).
  - `CD` vs `UC` overlap: `3` shared LME-stable features (`PWY-5675`, *Ruminococcus bicirculans*, *Veillonella dispar*), overall beta correlation $r = +0.180$ ($p = 9.3 \times 10^{-5}$; guild $r = +0.594$).
- **Subtype-Stratified `Future FC` (`CD`: `177` pairs / `34` pts; `UC`: `108` pairs / `22` pts; `nonIBD`: `85` pairs / `19` pts)**:
  - `CD`: `2` species at `FDR < 0.05` (*Barnesiella intestinihominis* $\beta = -0.1618$, `FDR = 0.00059`, `5/5` folds across LME/ENet/RF; *Dialister invisus* $\beta = +0.0995$, `FDR = 0.0092`) + `PRPP-PWY` (`FDR = 0.0703`, `5/5` folds across LME/ENet/RF); `7` LME-stable.
  - `UC`: `1` species at `FDR < 0.05` (*Fusicatenibacter saccharivorans* $\beta = -0.1841$, `FDR = 0.0053`, `5/5` folds across LME/ENet/RF); `6` LME-stable.
  - `nonIBD`: `24` features at `FDR < 0.05` (led by `fguild_oxidative_stress_log` $\beta = -0.1175$, `FDR = 0.0021`); `39` LME-stable.
  - `CD` vs `UC` divergence: **`0`** shared `FDR < 0.10` or LME-stable features, with negative cross-subtype beta correlation ($r = -0.117$, $p = 0.011$).

---

## 7. Verified Phase P3 (`C3`) Conformal Uncertainty, Selective Abstention & Test Suite Status (`2026-11-13`–`2026-11-17`)

- **Artifacts**: `c3_summary.json`, `c3_oof_intervals_{M1,M_guild_delta,M5}.csv`, `c3_risk_coverage_{M1,M_guild_delta,M5}.csv`, `c3_subgroup_audit_{M1,M_guild_delta,M5}.csv`.
- **Nominal `90%` ($\alpha = 0.10$) 5-Fold `CV+` Empirical Coverage & Mean Width (`N = 371` dev pairs / `75` participants; `20%` test untouched)**:
  - `M1` (`29` dim): `U0` = `90.30%` (width `1.292`), `U1` Quantile = `71.43%` (width `0.929`), **`U2` Locally-Weighted `CV+`** = **`91.11%`** (width `1.327`, std `0.198`), `U2` Cluster-Weighted = `92.72%` (width `1.475`).
  - `M_guild_delta` (`70` dim): `U0` = `89.76%` (width `1.280`), `U1` Quantile = `69.81%` (width `0.922`), **`U2` Locally-Weighted `CV+`** = **`90.57%`** (width `1.321`, std `0.177`), `U2` Cluster-Weighted = `93.26%` (width `1.440`).
  - `M5` (`646` dim): `U0` = `90.03%` (width `1.253`), `U1` Quantile = `71.43%` (width `0.975`), **`U2` Locally-Weighted `CV+`** = **`90.57%`** (width `1.260`, std `0.193`), `U2` Cluster-Weighted = `91.64%` (width `1.365`).
- **Active Flare Subgroup Calibration (`M_guild_delta`, `FC >= 250`, $n = 61$)**: `U1` Quantile Regression collapses to **`37.70%` coverage** (width `0.930`), whereas `U2` Locally-Weighted `CV+` widens intervals (`1.379` vs `1.273` in remission) to recover **`88.52%` flare coverage** (`94.49%` on mild activity `50–250`, `93.82%` on `CD`).
- **Selective Abstention (`U3` on `M1`)**: Monotonically reduces MAE from `0.3115` (`100%` acceptance) $\to$ `0.3036` (`77.4%` acceptance, `90.24%` coverage) $\to$ `0.2899` (`59.6%` acceptance, `90.05%` coverage) $\to$ **`0.2828`** (`49.1%` acceptance, `90.11%` coverage).
- **Automated Test Suite Status**: **`66/66` pytest tests passing** across `test_joins.py`, `test_leakage.py`, `test_reports.py`, `test_c1_cohort.py`, `test_c1_features.py`, `test_c1_models.py`, `test_c2_signatures.py`, and `test_c3_uncertainty.py`.

---

## 8. 3D Web Presentation (`web/` + `micro_trace.webapp`, `2026-11-19`, ADR-015)

- **Run (local Windows)**:
  - Export (dev only): `$env:PYTHONPATH="micro_trace\src"; micro_trace\.venv\Scripts\python.exe -m micro_trace.webapp.export`
  - API: `micro_trace\.venv\Scripts\python.exe -m uvicorn micro_trace.webapp.api:app --app-dir micro_trace/src --port 8000` (venv now has `fastapi 0.115.6`, `uvicorn 0.32.1`, `httpx 0.28.1`)
  - Frontend: `cd web; npm install; npm run dev` (port `5173`, proxies `/api` to `8000`); production `npm run build; npm run preview` (port `4173`)
  - Assets: `node web/scripts/build-assets.mjs --bp3d <dir of BodyParts3D FJ*.obj>` (source: `partof_BP3D_4.0_obj_99.zip`, elements FJ2565-FJ2628)
- **Simulator reproduction (`export_audit.json`)**: ElasticNet point predictions match C3 OOF to `1.1e-15`; U2 bounds max diff `0.078` (RF sigma term, sklearn `1.9.1`); local U2 OOF coverage `90.84%` vs published `90.57%`.
- **Data served**: 75 dev participants / 371 pairs; test partition count-only (`18` = CD 8, UC 5, nonIBD 5); `site_data.json` ~`359 KB`.
- **Assets (2026-11-20)**: `human_gi_tract.glb` 647 KB / 75,496 tris; `mucosal_crypt_villi.glb` 506 KB (63k floor + 1,582 x 240 villi); `microbiome_species.glb` 400 KB / 47,096 tris. All MeshStandard (no clearcoat/sheen).
- **Story**: 19 scroll chapters (`web/src/world/chapters.js`); all copy and numbers in `web/src/content/story.js`.
- **Performance (2026-11-20, headless Chrome GPU, full-page wheel scroll, production build)**: 1920x1080 @ DPR 1.25 median frame 6.9 ms, p99 7.3 ms, 0 long tasks; quality tiers high/medium/low = DPR 1.5/1.2/1.0 (`web/src/world/quality.js`). QA scripts: `node web/.qa/bench.mjs <url> [w h] [--dsf]`, `web/.qa/capture.mjs`, `web/.qa/prof.mjs` (git-ignored).
- **Anatomy credit (required)**: "BodyParts3D, (c) The Database Center for Life Science licensed under CC Attribution-Share Alike 2.1 Japan".

---

## 9. Phase 0 §5.7 Metadata Audit (2026-11-22)

Read-only audit, script `.orchestrator/v2/scratch/t02_metadata_audit.py`, evidence in `.orchestrator/v2/tasks/T-0.2/evidence/{metadata_audit.json,med_columns_by_datatype.csv,med_transitions_ibd_dev.csv}`. Inputs: `hmp2_metadata_2018-08-20.csv` and `DataSet/hmp2/metadata/hmp2_metadata_2018-08-20.csv`, both SHA-256 `656b7bd97660ddb875548805e30bede31f2d1208293f7170d2d5755e33862ec9`, `5,533` rows x `490` columns (the earlier `713` figure is corrected in section 2).

### FC assay (kit, units, limits)
- **Kit (documented)**: Lloyd-Price et al., Nature 2019, Methods "Faecal calprotectin": "Calprotectin was quantified using QUANTA Lite Calprotectin ELISA (Inova Diagnostics 704770) following the manufacturer's protocol. Between 80 and 120 mg of stool was used for input. Incubation time before stopping the reaction was adjusted to obtain OD405 values in the suggested range for assay." Text read from the NCBI efetch XML of `PMC6650278` (article https://www.nature.com/articles/s41586-019-1237-9).
- **Units and LOQ (not documented)**: units of `fecalcal` vs `fecalcal_ng_ml` and any lower/upper quantification limit are not stated in any source reachable. `https://github.com/ibdmdc/ibdmdb-protocols` and `https://github.com/ibdmdb/ibdmdb-protocols` return HTTP 404; `https://ibdmdb.org` and `https://ibdmdb.org/protocols` list no calprotectin protocol; the Nature page requires login and the PMC web page is bot-blocked, so only the efetch XML was read; the Inova insert (`inovadx.com`, `werfen.com`) was unreachable. An upper limit near `500` is therefore UNVERIFIED (neither confirmed nor refuted).
- **Observed (non-test participants only: `113` participants, `18` test participants excluded before FC columns were read; `80` have FC)**: `1,679` rows with FC collapse to `529` events (`Participant ID` x `site_sub_coll`; `75` events have differing values across their rows, event value = minimum); min `3.45`, max `493.7`; events `>= 450`: `3`, `>= 490`: `1`, `<= 15`: `90`; `525` distinct values; no pile-up at the maximum (most frequent values occur twice: `14.3`, `15.1`, `198.84`, `218.73`).
- **Kit measuring range (secondary sources, added by orchestrator 2026-11-22)**: a clinical study gives the standard QUANTA Lite Calprotectin ELISA range as "15.6-1000 mcg/g" (Inflamm Bowel Dis 2024, https://doi.org/10.1093/ibd/izae005); the FDA 510(k) K170993 summary (p. 7, https://www.accessdata.fda.gov/cdrh_docs/pdf17/K170993.pdf) gives the *Extended Range* ELISA as `27.1 - 3,000.0 mg/kg`, units "mg/kg (milligram of calprotectin per kilogram of stool)" (= µg/g). Manufacturer IFU for kit 704770 not retrieved; the kit version used in HMP2 (2013-2016) may differ. Implication: max `493.7` is about half the nominal upper limit and shows no pile-up, so there is no evidence of upper censoring near 500; but `90` non-test events are `<= 15` µg/g, below the nominal `15.6` lower limit (values below LLOQ appear to be reported as extrapolated numbers). Lower-end censoring disposition goes to Amendment 1 (ledger I-004).
- **`fecalcal` vs `fecalcal_ng_ml`**: no row has both. The `75` "differing" events differ by at most `9.7e-05` (rounding between copies of the same value on different `data_type` rows; orchestrator check 2026-11-22). `fecalcal` `1,579` rows, range `3.45`-`493.7`; `fecalcal_ng_ml` `100` rows, range `12.05753465`-`446.5` (non-integer values; unit relation not documented).

### Medication fields (non-MGX)
- `Prednisone`, `Remicade (Infliximab)`, `Humira (Adalimumab)` (and every other drug-history column) are non-null on exactly `505` rows: `serology` `210`, `methylome` `209`, `host_genome` `86`; `0` on `metagenomics` and all other data types.
- Those `505` rows have `0` non-null `date_of_receipt` (`283` have `week_num`). They are undated, so no time-ordered status can be built from them; no dates imputed.
- Value sets: `Prednisone` and `Remicade (Infliximab)` = `Never taken` / `Taken prior to baseline` / `Current` / `Taken since last visit`; `Humira (Adalimumab)` = `Never taken` / `Taken prior to baseline` / `Current`.
- `5-ASA`/mesalamine fields (same `505` rows, same three data types, undated): `Asacol (mesalamine)`, `Pentasa (mesalamine)`, `Lialda (mesalamine)`, `Apriso (mesalamine)`, `Rowasa enemas (mesalamine enemas)`, `Canasa suppositories (mesalamine suppositories)`, plus `Colozal (balasalizide)`, `Sulfasalizine (Azulfidine)`, `Dipentum (olsalazine)`.
- Only dated medication fields: `Antibiotics` and `Immunosuppressants (e.g. oral corticosteroids)` (Yes/No on all `5,533` rows) and `1) In the past 2 weeks, have you received any of the following medications` (`4,180` rows). `Has the subject used any antibiotics since the last visit?` (`324` rows) is undated.

### P1-09 transition audit (`56` IBD dev participants, `286` pairs; asserted)
- Method as pre-specified (status at `index_date`/`future_date` = latest dated record on or before; transition = both known and different).
- `Antibiotics`: `26` transitions (`286` pairs known); `Immunosuppressants (e.g. oral corticosteroids)`: `33` (`286` known); `1) In the past 2 weeks...`: `40` (`284` known); `0` date conflicts. Union of Antibiotics/Immunosuppressants = `57` pairs.
- Cohort column `medication_changed_between_index_and_future` = `True` on `57` of the `286` pairs and agrees with the recomputation on all `286` (it flags a value difference in `Antibiotics` or `Immunosuppressants`). Caveat: these are visit-level Yes/No flag changes, not documented start/stop dates.
- All other medication columns: `0` pairs with both statuses known, `0` transitions, `0` stop-reason dates in window, because their rows are undated.
- **Disposition**: trigger P1-09 sensitivity in Phase 3, restricted to `Antibiotics`/`Immunosuppressants` (plus the dated `1)` item if wanted); biologics, `Prednisone` and `5-ASA` cannot support it.

### Schema-key dispositions (`micro_trace/configs/schema_mapping.yaml`; no edit in Phase 0)
- `Cimzia (Certolizumab)` -> real column `Cimzia (Certlizumab)` (`505` non-null); `Azathioprine` -> `Azathioprine (Imuran, Azasan)` (`505`); `Mercaptopurine` -> `Mercaptopurine (Purinethol, 6MP)` (`505`). These are name mismatches, not absent data: rename in Phase 2 (not remove), noting the columns are undated static history on `serology`/`methylome`/`host_genome` rows.
- All other configured medication keys match exactly.
