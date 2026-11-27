# MICRO-TRACE: Complete Team Briefing & Project Walkthrough

**Document Purpose:** A complete, plain-English guide to the **MICRO-TRACE** research project (*Microbiome-Informed Temporal and Reliable Analysis for Calprotectin Estimation*)—written so anyone on the team (clinical, biology, data science, or engineering) can understand what we asked, how we built and tested everything, what every model did, what we found, and how our work compares to prior published research.

> **Important Context Before Reading:**
> - This report covers our current, rigorous **v2 re-analysis** under **Protocol Amendment 1** (frozen `2026-11-23`). An earlier **v1** draft was retired after our own internal self-audit caught methodological flaws; v1 results are superseded and must not be cited as current findings.
> - All **Phase 6 test-set results** (13 held-out IBD patients) and **per-group models** (trained separately on Crohn's, Ulcerative Colitis, or non-IBD) are explicitly labelled **post hoc** (see Section 8 for the full transparent record).

---

## 1. Executive Summary & 60-Second Pitch

### The Medical Problem
People with **Inflammatory Bowel Disease (IBD)**—mainly **Crohn's Disease (CD)** and **Ulcerative Colitis (UC)**—experience unpredictable flare-ups of inflammation in their digestive tract. Doctors monitor this inflammation using a simple, inexpensive stool test called **fecal calprotectin (FC)**:
- **Below 50 µg/g:** Typically calm / in remission.
- **50 to < 250 µg/g:** Borderline / mild inflammation.
- **250 µg/g or higher:** Active intestinal inflammation / flare.

Today, doctors mostly react *after* FC rises. A major question in precision medicine is: **If we also sequence the DNA of the bacteria living in a patient's gut (stool shotgun metagenomics), can machine learning forecast their next-visit FC inflammation level better than today's FC test alone?**

### Our Headline Findings (v2)
We put that question through a strict, **no-cheating ("leak-free") stress test** on the NIH **IBDMDB / HMP2** longitudinal cohort (**56 IBD patients** for model development + **13 IBD patients** held out for testing):

1. **C1 — Forecasting Inflammation:** **No detectable added value from gut bacteria.** A dead-simple 2-input mathematical line (**Least Absolute Deviations Autoregressive Order 1 with Time Horizon, `LAD AR(1)+horizon`**) that only knows *today's FC* and *days until the next visit* beat every clinical and microbiome machine-learning model on development data (MAE **0.257** vs. **0.264–0.270** for microbiome arms; smallest Holm-adjusted $p = 0.296$). On the 13 post hoc test patients, all models performed within **0.004 MAE** of each other (`0.194` to `0.198`).
2. **C2 — Biological Markers:** **Only one fragile bacterial clue.** Using within-patient mixed-effects models across **118 species, 361 biological pathways, and 7 curated bacterial groups**, only **1 species** (*Ruminococcus bicirculans*) passed statistical significance ($\beta = -0.086$, FDR = `0.035`). However, it failed minor math/sensitivity checks and shrank to nearly zero (**−0.0035**) on the post hoc test set.
3. **C3 — Honest Uncertainty Ranges:** **Reliable coverage, but too wide to act on.** Our fixed-width conformal prediction intervals (**`U0`**) hit their 90% reliability target (**92.7%** participant-weighted coverage on development; **96.5%** on post hoc test). However, the median interval width was **1,228 µg/g** on development (**72.4%** of intervals spanned *both* the 50 µg/g remission cutoff and the 250 µg/g flare cutoff). Attempts to make intervals adapt per patient (**`U2`**) and abstain when uncertain (**`U3`**) failed their pre-set quality gate and were dropped.

### Why a Well-Controlled Negative Result Matters
In science, proving that a hyped approach fails under honest, leak-free conditions is just as valuable as a positive breakthrough. MICRO-TRACE shows that **today's simple FC test already captures the bulk of predictable signal**, warns against common evaluation traps (like mixing healthy controls or leaking visits from the same patient), and sets a clear benchmark for future larger studies.

---

## 2. Dataset, Cohort & Data Cleaning Rules (IBDMDB / HMP2)

We used the **Integrative Human Microbiome Project 2 (HMP2 / IBDMDB)** dataset (`hmp2_metadata_2018-08-20.csv`: **5,533 rows × 490 columns**) collected across **5 US academic centers** (Cedars-Sinai, Cincinnati Children's Hospital, Emory University Hospital, MGH Adult, and MGH Pediatrics), paired with **2018-05-04** shotgun metagenomic profiles:
- **Taxonomy ("who is there"):** `MetaPhlAn3` species abundances.
- **Function ("what they can do"):** `HUMAnN3` unstratified MetaCyc biological pathway abundances.

### Participant & Visit Flow
- **131** total participants in the metadata release (`66` CD, `38` UC, `27` non-IBD).
- **1,638** raw metagenomic (`MGX`) stool samples reduced to **1,595** unique physical collection events after removing `43` technical/pilot replicates (`_TR` / `_P`).
- Visits are matched strictly by their physical collection ID (**`site_sub_coll`**)—never by `External ID` (which is reused across omics layers) or `week_num`.
- **98** participants had at least one FC measurement (`636` total FC events).
- **95** participants had at least one **same-day (`0d`) `MGX + FC` visit** (`503` total visits).
- **93** participants had at least one **consecutive next-FC forecast pair** (`445` total pairs).

### Primary vs. Sensitivity Partition (`seed = 42`, Zero Participant Overlap)
We split participants **strictly by person** (80% development / 20% test), stratified by diagnosis:

| Characteristic | Development, IBD (Primary) | Development, All (Sensitivity) | Test, IBD (Post Hoc) | Test, All (Post Hoc) |
|---|---:|---:|---:|---:|
| **Participants** | **56** | **75** | **13** | **18** |
| **Consecutive Visit Pairs** | **286** | **371** | **55** | **74** |
| Diagnosis: Crohn's Disease (CD) | 34 (60.7%) | 34 (45.3%) | 8 (61.5%) | 8 (44.4%) |
| Diagnosis: Ulcerative Colitis (UC) | 22 (39.3%) | 22 (29.3%) | 5 (38.5%) | 5 (27.8%) |
| Diagnosis: non-IBD (controls) | — | 19 (25.3%) | — | 5 (27.8%) |
| Visit Pairs: CD / UC / non-IBD | 178 / 108 / — | 178 / 108 / 85 | 38 / 17 / — | 38 / 17 / 19 |
| Age Group: Pediatric (`<18`) | 26 (46.4%) | 36 (48.0%) | 5 (38.5%) | 8 (44.4%) |
| Age Group: Adult (`>=18`) | 30 (53.6%) | 39 (52.0%) | 5 (38.5%) | 7 (38.9%) |
| Age Group: Missing | 0 (0.0%) | 0 (0.0%) | 3 (23.1%) | 3 (16.7%) |
| Sex: Female / Male | 31 (55.4%) / 25 (44.6%) | 39 (52.0%) / 36 (48.0%) | 4 (30.8%) / 9 (69.2%) | 7 (38.9%) / 11 (61.1%) |
| Index FC, median (IQR) | 149.2 µg/g (23.2–236.0) | 76.9 µg/g (18.2–221.2) | not described | not described |
| Gap Between Visits, median (IQR) | 54 days (16–69) | 56 days (21–70) | not described | not described |

* **C2 Same-Visit Cohort:** `318` same-day `MGX + FC` visits across the `56` IBD development participants (`316` with non-empty species profiles, `314` with non-empty pathway profiles).

### Target Variable & Key Honest Disclosures
- **Target Transform:** Because FC spans orders of magnitude (from ~3 to ~494 µg/g in non-test data), models predict on the log scale:
  $$y = \log_{10}(\text{FC} + 1)$$
  Every forecasting model predicts the **change** $\Delta y = y_{\text{next}} - y_{\text{index}}$, and the predicted level is reconstructed as $\hat{y}_{\text{next}} = y_{\text{index}} + \hat{\Delta y}$.
- **Assay Facts:** FC was measured with the `QUANTA Lite Calprotectin ELISA (Inova 704770)`. In non-test data, values ranged from `3.45` to `493.7` µg/g with no upper pile-up, while `90` of `529` events were `<= 15` µg/g (addressed with a pre-specified `15.6` µg/g floor sensitivity analysis).
- **Lab Receipt Date Lag:** HMP2 records `date_of_receipt` (when the lab received the mail-in stool kit) rather than exact collection date, adding minor timing jitter to elapsed days.
- **Non-IBD Are Not "Healthy Controls":** HMP2 `nonIBD` participants were symptomatic GI referrals in whom IBD was ruled out—never true healthy controls. That is another reason our primary analysis is **IBD-only**.
- **Informative Testing:** The share of visits with FC measured declined from **51%** to **33%** over follow-up (Wilcoxon $p = 2.7 \times 10^{-5}$). To prevent participants with many visits from dominating results, we report **`1/m_p` participant-weighted** metrics alongside unweighted metrics.
- **Medication Limitations:** Only `Antibiotics` (`26/286` dev index visits) and `Immunosuppressants` (`72/286`) had dated records. Biologics, Prednisone, and 5-ASA columns in HMP2 are undated static history and could not be used as time-varying predictors.

---

## 3. Project Evolution: Why We Rebuilt Everything (`v1 → v2`)

Our project happened in two phases:

| Aspect | Earlier Draft (`v1`, Retired) | Current Study (`v2`, Protocol Amendment 1) |
|---|---|---|
| **Population** | Pooled `75` dev participants (mixed `56` IBD + `19` non-IBD controls). | **IBD-only primary (`56` dev / `13` test)**. Non-IBD isolated to sensitivity checks. |
| **Feature Hygiene** | Some cross-arm leakage; stale "empty sample" list dropped valid visits. | **Strict arm isolation** (`M1` has zero sequencing features); stale sample list fixed (`ADR-018`). |
| **Model Selection** | Best model picked directly on outer folds. | **3-layer nested CV** so every arm pays the cost of choosing its own model family. |
| **C2 Discovery** | Reported `2` guilds, `4` species, `20` pathways (and `103` pathways in non-IBD that collapsed to `2` when 1 person was removed). | **Within-participant REML** with Mundlak decomposition, site/depth adjustment, Wald-t (`df = G - p_between`), and LOO/half-sample stress tests. |
| **C3 Uncertainty** | Defined "active flare" using the **future** FC (unknown at forecast time); claimed `U2` & `U3` worked. | Evaluates using **today's** FC; enforces a pre-set Spearman `>= 0.20` gate before allowing `U2`/`U3`. |
| **C4 Diet Support** | Planned in `v1.1` PRD, never implemented. | **Removed/deferred** from this paper so the science stays focused and airtight. |

### Our Pre-Specified Conclusion Rule
Before running `v2`, we locked in a strict rule:
> Claim *"stool metagenomics adds value"* **only if** a microbiome arm beats the clean clinical arm (`M1` or `M1_traj`) on development after Holm multiple-testing correction (`p < 0.05`) **and** replicates in the same direction on the test set. Otherwise, report **"no detectable added value"** with the 95% confidence interval.

---

## 4. How We Prevented Cheating (Anti-Leakage & Validation Architecture)

In longitudinal medical AI, the #1 reason published papers look artificially good is **data leakage**:
- **Visit-level leakage:** Putting Patient A's Week 2 visit in training and Week 4 visit in testing lets the model memorize Patient A's personal baseline.
- **Preprocessing leakage:** Computing prevalence filters, averages, or scaling across the whole dataset before splitting leaks test-set information.

### Our 3-Layer Participant-Grouped Nested Cross-Validation
1. **Outer Loop (5 Frozen Participant-Grouped Folds):** The `56` IBD dev participants were divided into 5 disjoint folds (`12, 11, 11, 11, 11` participants). All visits from a given person stay together.
2. **Middle Loop (3-Fold `GroupKFold` for Model Family Choice):** Inside each outer training fold, we split participants into 3 groups to test our 4 ML model families and pick the winner for that arm (ties within `+0.002` MAE favor the simpler family).
3. **Inner Loop (3-Fold `GroupKFold` for Hyperparameters & Preprocessing):** Inside every training split only, we refit the `>=10%` prevalence filter, **Centered Log-Ratio (CLR)** transform (with half-minimum-positive pseudocount), median imputation, `StandardScaler`, and one-hot encoding.

### Statistical Rigor
- **Confidence Intervals & p-values:** Computed via **participant-cluster percentile bootstrap** (`B = 2,000` resamples, `seed = 42`), resampling whole patients rather than individual visits.
- **Multiple-Testing Control:** **Holm-Bonferroni correction** within each confirmatory claim family (`alpha = 0.05`).
- **`<10` Stratum Rule:** Whenever a subgroup has fewer than `10` participants or `10` events, we omit bootstrap CIs and report only counts and point metrics to avoid misleading intervals.

---

## 5. Component 1 (`C1`) — Forecasting Next-Visit Inflammation

### A. Plain-English Glossary: Every Model & Why We Used It

#### 1. Simple Baseline Models (The "Hard-to-Beat" Bars)
| Model Code | Full Name | What It Does (Plain English) | Why We Used It |
|---|---|---|---|
| **`B0`** | **Constant Mean Baseline** | Always predicts the average next-visit FC of the training patients, ignoring everything about the current patient. | Sanity-check floor. Any useful model must massively beat this. |
| **`Persistence`** | **Last-Value-Carried-Forward** | Predicts that next visit's FC will be **identical to today's FC** ($\hat{y}_{\text{next}} = y_{\text{index}}$). | In IBD, inflammation changes gradually. If AI can't beat copying today's lab result, it isn't useful. |
| **`LAD AR(1)`** | **Least Absolute Deviations Autoregressive Order 1** | A straight-line formula predicting next FC from today's FC, trained to minimize **typical (absolute) error (L1)**. | Captures **mean reversion** (very high FC drifts down; very low FC drifts up) without overreacting to rare extreme spikes, matching our MAE metric. |
| **`LAD AR(1)+horizon`** | **LAD AR(1) with Time-Horizon Interaction *(WINNER)*** | Same L1 line, plus **days until the next visit** ($\ln(1 + \text{days})$) and its interaction with today's FC. | Today's FC is reliable 2 weeks later, but less reliable 3 months later. Adding the time gap lets predictions shrink smoothly over longer gaps. |
| **`OLS AR(1)` & `+horizon`** | **Ordinary Least Squares AR(1) (with/without Horizon)** | Same simple formulas, trained to minimize **squared error (L2)** instead of absolute error. | Lets us compare L1 vs. L2 optimization directly. |

> **Our Winning Final Model (`LAD AR(1)+horizon`, fitted on all 56 IBD dev participants):**
> $$\hat{y}_{\text{next}} = 1.0381 + 0.5634 \, y_{\text{index}} - 0.2238 \, \ln(1 + \text{days}) + 0.0887 \, y_{\text{index}} \, \ln(1 + \text{days})$$
> It uses **only two numbers**: today's FC and how many days until the next visit.

#### 2. Four Primary Machine Learning Families (Tested on Arms `M1`–`M5`)
| Model Code | Full Name & Settings | What It Does (Plain English) | Why We Used It |
|---|---|---|---|
| **`QuantileRegressor(0.5)`** | **L1-Penalized Median Linear Regression** (`solver="highs"`, 13 log-spaced `alpha` from `1e-4` to `1`) | Predicts the 50th percentile (median) using a weighted sum of features while shrinking noisy features to zero. | Directly optimizes **MAE** and handles hundreds of microbiome features without overfitting. |
| **`ElasticNet`** | **Elastic Net Regularized Linear Regression** (`l1_ratio` in `{0.1, 0.5, 0.7, 0.9, 0.95, 1.0}` × 13 `alpha`s) | Combines Lasso (drops useless features) and Ridge (shares weight across correlated bacteria/pathways), optimizing squared error. | Gold-standard linear model for high-dimensional, correlated omics data. |
| **`HGB-L1`** | **Histogram-Based Gradient Boosting Regressor (Absolute Error / L1 Loss)** (`max_iter=120`, `depth=5`, `lr=0.05`, `min_samples_leaf=20`, `l2=1.0`) | Builds decision trees one after another to fix past errors, optimizing **MAE**. | Captures **non-linear interactions** (e.g., bacteria mattering only at certain FC levels) while staying aligned with MAE. |
| **`HGB-L2`** | **Histogram-Based Gradient Boosting Regressor (Squared Error / L2 Loss)** (same settings, `loss="squared_error"`) | Same boosted tree model, optimizing **RMSE / squared error**. | Standard boosting default; included to compare L2 vs. L1 trees fairly. |

#### 3. Two Secondary Models (Descriptive Benchmarks Only — Never Eligible for Final Winner)
| Model Code | Full Name & Settings | What It Does & Why We Used It |
|---|---|---|
| **`RandomForest`** | **Random Forest Regressor** (`150` trees, `max_depth=8`, `min_samples_leaf=3`) | Averages 150 independent decision trees. Included because it is one of the most common models in prior IBD microbiome papers. |
| **`MicroTrace-Attn`** | **Continuous-Time Residual Cross-Attention Network** (PyTorch, `L1` loss, `embed_dim=48`, `4` heads, `dropout=0.15`, tested on `M1_traj` & `M5` only) | A sequence neural network that attends across a patient's full visit history (`1..t`) with time-gap encodings. Tests whether deep sequence learning beats tabular ML and AR(1). |

#### 4. The Seven Feature Sets / "Arms" (`M1`–`M5` Ablation Ladder)
| Arm | What Features It Sees | Why We Included It |
|---|---|---|
| **`M1`** | **Clinical Only:** Index FC, horizon (days), age at consent/diagnosis, sex, diagnosis (CD/UC), HBI/SCCAI scores + missingness flags, parsed symptoms (bowel frequency, abdominal pain, wellbeing), dated antibiotics/immunosuppressants, study site. **Zero sequencing features.** | The realistic clinical baseline without any DNA sequencing. |
| **`M1+seq`** | `M1` + **4 sequencing-QC variables** (log10 filtered reads, human-read fraction, missingness flags). | **Negative-control check** to ensure any microbiome gain isn't just a technical sequencing-depth artifact. |
| **`M1_traj`** | `M1` + **causal clinical/FC history** (visit counts, days since first/previous visit, previous values, deltas, velocities, rolling mean/SD/min/max/slope). | Tests whether a patient's *clinical* history beats today's single snapshot. |
| **`M2`** | `M1` + **Taxonomy** (`>=10%` prevalent CLR `MetaPhlAn3` species, Shannon/Simpson/richness diversity, curated taxonomic guilds). | Tests whether *"who is there"* improves forecasting. |
| **`M3`** | `M1` + **Function** (`>=10%` prevalent CLR `HUMAnN3` MetaCyc pathways, curated functional guilds). | Tests whether *"what bacteria are doing"* improves forecasting. |
| **`M4`** | `M1` + **Taxonomy + Function** (`M2` + `M3`). | Tests whether combining both omics layers helps. |
| **`M5`** | `M4` + **Full Causal Trajectory** (Bray-Curtis dissimilarity from previous MGX visit, days since previous MGX, trajectory stats for diversity/guilds, top species/pathway changes). | The "everything we have" model—the strongest test of longitudinal metagenomics. |

*(Note: The 7 curated biological guilds—48 members total—were frozen with external non-HMP2 citations to avoid circular selection.)*

---

### B. C1 Development Results (56 IBD Participants, 286 Visit Pairs)

*Lower MAE, RMSE, and Median Error (µg/g) are better. Higher $R^2$ and Agreement are better.*

| Model / Arm | Nested Family Pick | MAE (`log10`) [95% CI] | RMSE | $R^2$ | Median Error (µg/g) | 3-Class Agree | Up/Down Sign Acc |
|---|---|---:|---:|---:|---:|---:|---:|
| `B0` (Train Mean) | Baseline | 0.5029 [0.4649, 0.5399] | 0.5422 | −0.0285 | 70.1 | 37.4% | — |
| `Persistence` | Baseline | 0.2662 [0.2186, 0.3171] | 0.4227 | 0.3748 | 32.2 | 67.1% | n/a |
| `LAD AR(1)` | Baseline | 0.2615 [0.2160, 0.3105] | 0.4089 | 0.4150 | 30.8 | 67.1% | 59.8% |
| **`LAD AR(1)+horizon` (WINNER)** | **Baseline** | **0.2569 [0.2117, 0.3045]** | **0.4051** | **0.4257** | **29.4** | **67.1%** | **63.3%** |
| `OLS AR(1)` | Baseline | 0.2969 [0.2621, 0.3342] | **0.3891** | **0.4703** | 52.9 | 59.8% | — |
| `OLS AR(1)+horizon` | Baseline | 0.2934 [0.2575, 0.3316] | 0.3901 | 0.4676 | 49.6 | 60.8% | — |
| `M1` (Clinical) | `HGB-L1` | 0.2748 [0.2286, 0.3233] | 0.4182 | 0.3881 | 31.3 | 67.5% | 59.1% |
| `M1+seq` (Clinical + QC) | `QuantileReg(0.5)` | 0.2631 [0.2170, 0.3134] | 0.4150 | 0.3974 | 31.1 | 67.5% | 55.6% |
| `M1_traj` (Clinical + History) | `HGB-L1` | 0.2658 [0.2195, 0.3154] | 0.4093 | 0.4137 | **28.5** | 67.1% | 58.4% |
| `M2` (+ Taxonomy) | `QuantileReg(0.5)` | 0.2643 [0.2173, 0.3150] | 0.4190 | 0.3858 | 30.4 | **69.2%** | 55.2% |
| `M3` (+ Pathways) | `QuantileReg(0.5)` | 0.2663 [0.2211, 0.3161] | 0.4135 | 0.4017 | 35.0 | 68.2% | 57.0% |
| `M4` (+ Both) | `QuantileReg(0.5)` | 0.2690 [0.2252, 0.3163] | 0.4070 | 0.4204 | 38.5 | 67.1% | 58.7% |
| `M5` (+ Both + History) | `QuantileReg(0.5)` | 0.2697 [0.2254, 0.3174] | 0.4086 | 0.4159 | 37.7 | 66.4% | 58.7% |

* **How Secondary & Fixed Families Performed:**
  - `RandomForest` had higher error across arms (MAE **0.2981–0.3329**).
  - `MicroTrace-Attn` scored MAE **0.2731** on `M1_traj` and **0.2641** on `M5` ($R^2$ **0.3866–0.3906**)—no better than simple linear models and worse than `LAD AR(1)+horizon`.
  - **Crucial Insight on Why `M2`–`M4` Looked Slightly Lower Than `M1__nested`:** Nested CV picked `HGB-L1` for `M1` (`0.2748`), whereas for `M2`–`M5` it picked `QuantileRegressor(0.5)` (`0.2643–0.2697`), which shrinks noisy microbiome coefficients to zero and collapses toward `AR(1)`. When `QuantileRegressor(0.5)` is held fixed across all arms, **`M1` (`0.2622`) actually beats `M2`–`M5` (`0.2643–0.2645`)**.

---

### C. Confirmatory Contrasts & Post Hoc Test Results

*Differences are `MAE(reference) - MAE(candidate)`, so **positive values favor the candidate**.*

| Confirmatory Contrast | Dev ΔMAE [95% CI] | Holm $p$ | Verdict | Test ΔMAE [95% CI] *(Post Hoc)* | Test MDE |
|---|---|---:|---|---|---:|
| **`M2` vs. `M1`** (Taxonomy vs. Clinical) | +0.0106 [−0.0008, +0.0247] | 0.296 | No win | −0.0027 [−0.0069, +0.0017] | 0.0379 |
| **`M3` vs. `M1`** (Pathways vs. Clinical) | +0.0086 [−0.0044, +0.0235] | 0.753 | No win | not in locked suite | 0.0422 |
| **`M4` vs. `M1`** (Both vs. Clinical) | +0.0059 [−0.0092, +0.0215] | 0.908 | No win | not in locked suite | 0.0459 |
| **`M5` vs. `M1_traj`** (Full vs. Clin History) | −0.0039 [−0.0154, +0.0068] | 0.908 | No win | not in locked suite | 0.0321 |
| **`M1` vs. `LAD AR(1)`** | **−0.0133 [−0.0283, −0.0021]** | **0.008** | **Clinical worse** | +0.0038 [−0.0008, +0.0100] *(not replicated)* | 0.0387 |
| **`M1` vs. `LAD AR(1)+horizon`** | **−0.0180 [−0.0350, −0.0045]** | **0.008** | **Clinical worse** | +0.0019 [−0.0049, +0.0088] *(not replicated)* | 0.0461 |

#### Post Hoc Test-Set Performance (13 IBD Participants, 55 Pairs)
All 5 locked models landed within **0.004 MAE** of each other:

| Locked Model | Test MAE [95% CI] | Test RMSE | Test $R^2$ | Median AE (µg/g) | 3-Class Agreement |
|---|---:|---:|---:|---:|---:|
| `M1` (Clinical) | 0.1943 [0.1253, 0.2671] | 0.3078 | 0.6143 | — | 76.4% |
| `LAD AR(1)+horizon` *(Final)* | 0.1962 [0.1292, 0.2648] | 0.3103 | 0.6081 | 21.7 | 78.2% |
| `Persistence` | 0.1966 [0.1255, 0.2734] | 0.3156 | 0.5945 | — | — |
| `M2` (+ Taxonomy) | 0.1970 [0.1270, 0.2709] | 0.3107 | 0.6072 | — | — |
| `LAD AR(1)` | 0.1980 [0.1321, 0.2682] | 0.3061 | 0.6186 | 20.8 | 76.4% |

- **Power Reality Check (`MDE`):** With 13 test participants, the Minimum Detectable Effect (`MDE`) is **0.032 to 0.046 MAE**—several times larger than the development differences. We can rule out a large benefit, but cannot exclude a small-to-moderate one.

---

### D. Sensitivity Checks, Clinical Endpoints & Subgroups

- **Sensitivity Checks (Development):**
  - **15.6 µg/g FC Floor:** Microbiome contrasts stayed non-significant (Holm $p = 0.488$); clinical contrasts also became non-significant ($p = 0.118, 0.165$).
  - **229 Medication-Stable Pairs (55 participants):** Microbiome contrasts remained non-significant (Holm $p = 0.336$ to $0.675$); clinical stayed worse than `LAD AR(1)` ($p = 0.022$).
  - **All 75 Participants (371 pairs, adding non-IBD):** `LAD AR(1)+horizon` had MAE **0.2604**; microbiome arms were slightly *worse* than clinical (e.g., `M3 vs M1` **−0.0023**, Holm $p = 0.084$).
- **Predicting Active Inflammation (`FC >= 250 µg/g`, `RQ1b`):**
  - *Overall (58/286 events):* `Persistence` AUROC **0.811**, `M1` **0.809**, `LAD AR(1)+horizon` **0.805** (Brier **0.124–0.128** vs. `0.162` constant).
  - *New Flares (index `FC < 250`, 23/225 events):* `M1` AUROC **0.694**, `Persistence` **0.680**, `LAD AR(1)+horizon` **0.667**; Brier **0.089–0.092**—no better than guessing constant prevalence (`0.092`).
- **Catching 2-Fold Rises (`RQ1d`, $\Delta\log_{10} \ge 0.30$):** Out of **32** real 2-fold rises, `LAD AR(1)+horizon` flagged **2** (both true; sensitivity **6.25%**, balanced accuracy **0.354** vs. **0.333** for chance). Every other model flagged **0** correctly. *(Why >60% up/down sign accuracy is misleading: half of all visit-to-visit changes are under 1.3-fold, and natural mean reversion alone gives ~60% sign accuracy.)*
- **Subgroups (`RQ1c`, `LAD AR(1)+horizon` Dev MAE):**
  - **Diagnosis:** CD **0.224** vs. UC **0.311**.
  - **Age:** Pediatric (`<18`) **0.268** vs. Adult (`>=18`) **0.249**.
  - **Horizon:** Short (`<=35d`) **0.213**, Mid (`36–70d`) **0.296**, Long (`>70d`) **0.245**.
  - **CD Montreal Location:** Colonic-involving **0.203** vs. Ileal-only **0.276** (`n=8`, no CI).
  - **Study Sites:** **0.218** (Cincinnati) to **0.400** (Emory, `n=3`).
- **Post Hoc Separate Per-Group Models (Dev Only, Exploratory):** Training separate models inside CD (`34` pts), UC (`22` pts), and non-IBD (`19` pts) gave **0 of 18** Holm-significant microbiome wins (smallest $p = 0.144$). `LAD AR(1)+horizon` stayed lowest in CD (`0.225`) and UC (`0.318`), while in non-IBD nothing beat `Persistence` (`0.277`) and fitted lines were unstable due to outlier participants (`E5002`, `H4008`).

---

## 6. Component 2 (`C2`) — Discovering Within-Participant Microbial Markers

### Models Used & Why
- **Primary Model (`RQ2a`) — `REML` Linear Mixed-Effects Model with Mundlak Within/Between Decomposition:**
  - *What it is:* A Restricted Maximum Likelihood (`REML`) mixed model with a random intercept per patient that splits every bacterial feature into:
    1. **`x_between`:** The patient's personal average abundance across all their visits.
    2. **`x_within`:** How much that bacterium rose or fell *on that specific day* compared to the patient's own average (standardized by within-patient SD).
  - *Confounders adjusted for:* Study site, `log10` read depth (within & between), dated `Antibiotics` and `Immunosuppressants` (within & between), diagnosis (CD/UC), age at consent, sex, and explicit missingness flags.
  - *Inference:* **Wald $t$-test** with conservative degrees of freedom $df = G - p_{\text{between}}$ (participants minus between-patient parameters) and **Benjamini–Hochberg False Discovery Rate (`BH-FDR < 0.05`)** within each feature family.
  - *Why we used it:* Standard correlation confuses *"Patient A has different bacteria than Patient B"* with *"when Bacteria X changes inside a patient, their inflammation changes."* Mundlak decomposition isolates true within-patient biology.
- **Secondary Model (`RQ2b`) — `HUMAnN3` Species-Stratified Contributors *(Not Run)*:** Planned to identify which specific bacteria carry any `FDR < 0.05` pathways. Since **0 pathways** passed in IBD-only, `RQ2b` was skipped per protocol.
- **Exploratory Next-Visit Model (`RQ2c`) — `GEE` (Generalized Estimating Equations):** Checks whether today's bacteria correlate with *next-visit* FC change, with a CD-vs-UC interaction term.
- **Test-Set Replication — Within-Participant Fixed-Effects (`FE`) Estimator:** Full REML failed to converge on only 13 test patients, so we used the mathematically equivalent `FE` estimator (verified to match REML's $\hat{\beta}_{\text{within}}$ on all 486 dev features to $1.4 \times 10^{-15}$).

### C2 Results (56 IBD Dev Participants, 318 Same-Day Visits)

| Feature Family | Features Tested | Hits at `FDR < 0.05` | Hits at `FDR < 0.10` | Lowest FDR | Post Hoc Test Pearson $r$ | Post Hoc Sign Concordance |
|---|---:|---:|---:|---:|---:|---:|
| **Species** (`MetaPhlAn3`) | 118 | **1** | 1 | **0.035** | 0.163 | 53.4% |
| **Pathways** (`HUMAnN3`) | 361 | **0** | 8 | 0.062 | 0.662 | 74.2% |
| **Curated Guilds** | 7 | **0** | 0 | 0.182 | 0.514 | 57.1% |

- **The Single Hit — *Ruminococcus bicirculans*:**
  - Development effect: $\beta_{\text{within}} = \mathbf{-0.086}$ (95% CI **−0.131 to −0.042**, **FDR = 0.035**) — lower abundance when same-visit FC is higher.
  - **Why it is labelled *method-sensitive* (fragile):** It kept its negative sign and unadjusted $p < 0.05$, **but failed FDR `< 0.05`** when we used a $10^{-5}$ pseudocount (`FDR = 0.055`), switched to non-CLR $\log_{10}$ (`FDR = 0.069`), or dropped 1 patient at a time (failed in **10 of 56** leave-one-out drops, worst FDR `0.146`). Across 100 random half-samples, it was selected only **1 time**. (With the 15.6 µg/g FC floor, it held at $\beta = -0.083$, FDR `0.031`.)
  - **Post hoc Test Replication:** Same negative sign, but shrank nearly to zero: **−0.0035** (vs. −0.086).
  - **Biological Context:** *R. bicirculans* is a colonic plant-glucan degrader with no prior species-level causal evidence in IBD; we describe it strictly as an inflammation-associated marker, never a driver.
- **Why Population Mixing Inflates Signals (75-Participant Sensitivity):** Adding the 19 non-IBD participants back caused **28 pathways** (23 bacterial, 5 non-bacterial/engineered) and the **pathobiont guild** to pass `FDR < 0.05`—demonstrating how mixing non-IBD referrals with IBD patients creates apparent associations.
- **Exploratory Next-Visit (`RQ2c`):** **0** main effects passed FDR. Two species showed opposite slopes between CD and UC: *Fusicatenibacter saccharivorans* (interaction −0.196, FDR `0.0004`) and *Barnesiella intestinihominis* (+0.215, FDR `0.0009`). Overall CD vs. UC slope correlation was $r = -0.206$ (permutation $p = 0.303$). Post hoc per-group next-visit models had **0 hits** under the small-sample $t$-reference.

---

## 7. Component 3 (`C3`) — Uncertainty Quantification & Honest Safety Ranges

Doctors don't just want a point prediction; they want a **90% prediction interval** (*"we are 90% sure the next FC will fall between X and Y"*). C3 wraps only our winning model (`LAD AR(1)+horizon`) plus `Persistence` as a reference.

### Methods Tested & Why
| Code | Full Name | How It Works (Plain English) | Why We Tested It & Outcome |
|---|---|---|---|
| **`U0`** *(Reported)* | **Fixed-Width Participant-Grouped Out-of-Fold Cross-Conformal Prediction** | Collects prediction errors from held-out patients across CV folds, weights each patient equally ($1/m_p$), takes the 90th-percentile error, and adds that fixed $\pm$ margin around every forecast. *(Not Barber's CV+.)* | Gives a distribution-free, finite-sample **90% coverage guarantee** on unseen patients. **Reported primary method.** |
| **`U1`** | **Uncalibrated Quantile Regression (5th–95th Percentile)** | Standard ML directly predicting 5th and 95th percentiles with no conformal calibration. | Benchmark showing why conformal calibration is essential—`U1` is **severely overconfident**. |
| **`U2`** *(Dropped)* | **Locally Weighted (Adaptive) Cross-Conformal Prediction** | Uses a secondary ridge-based scale model $\hat{\sigma}(x)$ to give wider ranges to unpredictable visits and narrower ranges to stable ones. | Tested whether we can shrink intervals on "easy" visits. **Dropped by pre-set gate:** $\hat{\sigma}(x)$ failed to rank actual errors (Spearman **−0.0895** on IBD, **−0.0697** on all 75, vs. **+0.20** required). |
| **`U3`** *(Dropped)* | **Interval-Width Selective Abstention** | Withholds the forecast whenever `U2`'s interval width exceeds threshold $\tau$, deferring to today's FC. | In medicine, refusing to guess when unsure is safer. **Dropped alongside `U2`** when the scale gate failed. |

### C3 Results (90% Nominal Target)

| System & Set | Visit Coverage | Participant-Weighted Coverage [95% CI] | Median Width (`log10` ; µg/g) | Intervals Spanning Both 50 & 250 µg/g |
|---|---:|---:|---:|---:|
| **`U0` Final Model (Dev, IBD)** | **94.4%** | **92.7%** [87.8%, 96.6%] | **1.864** ; **1,228 µg/g** | **72.4%** |
| `U0` Persistence (Dev, IBD) | 93.0% | 92.8% [88.5%, 96.5%] | 1.872 ; 1,338 µg/g | — |
| `U1` Quantile (Dev, IBD) | 66.1% | 69.0% [62.0%, 75.9%] | 0.860 ; 189 µg/g | — |
| `U2` Adaptive (Dev, IBD — *dropped*) | 92.3% | 92.1% [87.6%, 96.1%] | 1.838 ; 1,050 µg/g | — |
| `U0` Final Model (Dev, All 75) | 91.6% | 90.6% [85.8%, 94.6%] | 1.686 ; 511 µg/g | 61.2% |
| **`U0` Final Model (Test, IBD — *Post Hoc*)** | **96.4%** | **96.5%** [91.2%, 100.0%] | **1.812** ; **690 µg/g** | **72.7%** |
| `U0` Final Model (Test, All 18 — *Post Hoc*) | 97.3% | 97.5% [93.6%, 100.0%] | 1.643 ; 396 µg/g | 54.1% |

- **Why "Adequate Coverage ≠ Clinical Utility":** A width of `1.864` $\log_{10}$ units is a roughly **73-fold** range from lower to upper bound. Because **72.4%** of intervals span *both* `50` and `250 µg/g`, the interval tells the doctor *"the patient could be in remission or having an active flare."*
- **Subgroup Coverage Gaps on `U0` (Dev, IBD):** Coverage is uneven—**98.4%** in CD vs. **83.9%** in UC; **94.5%** under age 18 vs. **91.1%** in adults; and **91.4%** (`index FC < 50`), **95.0%** (`50 to <250`), dropping to **85.3%** (`>= 250`).
- **Risk-Coverage (`AURC`):** Area under the risk-coverage curve on IBD dev was **0.1398** for the final model vs. **0.1440** for `Persistence` (difference `0.0042`, 95% CI `−0.0003` to `0.0094`).

---

## 8. Phase 6 Vault Test — Full Transparent Post-Hoc Record

When we unblinded the 13 held-out IBD test participants on `2026-11-23`, we followed strict scientific transparency:
1. **What Was Frozen Before Opening:** All fitted models, thresholds, Platt probability calibrations, and the environment lock (`commit 5ec0089`, manifest `07b5d80`, 43 verified file hashes). Those model artifacts remained **byte-identical** across every run.
2. **Why Gate 6 Is Recorded as "Not Met":**
   - The **first frozen run crashed** before writing results because the C3 subgroup audit required `age at consent`, which is missing for **3 of 13** test participants.
   - Analysis/scorer code was fixed after the freeze (which Protocol Amendment 1 did not allow), and the scorer was invoked **5 times** (4 of which read test outcomes), with outputs routed to nested folders.
   - The planned C2 `REML` mixed-model replication was not estimable at `13` participants and was replaced—*before any C2 test estimate was written or seen*—by the mathematically equivalent within-participant `FE` estimator.
3. **Bottom Line for the Team:** All test numbers are **honestly labelled post hoc**, while the models themselves were never re-tuned or altered after the freeze.

---

## 9. Prior Published Research vs. MICRO-TRACE (`v2`)

### A. Head-to-Head Comparison

| Dimension | Prior Published Research (Field Standard) | Our Research (MICRO-TRACE v2) |
|---|---|---|
| **Core Question** | Can the microbiome *classify* IBD vs. controls, *separate* active vs. inactive disease, or *correlate* with dysbiosis / future flares? | Does stool metagenomics **forecast next-visit fecal calprotectin (FC) better than today's FC alone**? |
| **Target & Endpoint** | Mostly binary classification (IBD vs. healthy, active vs. remission, or relapse; typical AUCs **0.75–0.87**) or trajectory clustering. | Continuous next-visit **$\log_{10}(\text{FC}+1)$** forecasting (MAE, RMSE, $R^2$, 3-class agreement) + new-flare endpoint. |
| **Population Framing** | Often pools IBD with non-IBD controls (inflating contrast) or studies a single subtype without arm isolation. | **IBD-only primary** (56 dev / 13 test CD+UC). Non-IBD controls (19 dev / 5 test) kept strictly in sensitivity checks. |
| **Leakage Control** | Many ML benchmarks use **sample-level random CV**, leaking the same patient's visits across train/test and inflating scores. | **3-layer participant-grouped nested CV**, arm-isolated preprocessing, Holm-adjusted contrasts, frozen-model test check (post hoc). |
| **Clinical Baseline** | Microbiome models rarely compete against a simple autoregressive FC line, even though meta-analyses show FC alone predicts relapse well (AUC **0.82–0.85**). | Explicitly pitted against **`Persistence`**, **`LAD AR(1)`**, and **`LAD AR(1)+horizon`**. |
| **Forecasting Outcome** | Broad optimism that longitudinal ML (Random Forest, XGBoost, LSTM, DBN) on metagenomics forecasts flares/inflammation. | **Null result:** 2-input `LAD AR(1)+horizon` wins dev MAE (**0.257**, $R^2$ **0.426**); no microbiome arm beats clinical (`M2`–`M5` smallest Holm $p = 0.296$; test `M2 vs M1` **−0.003**). |
| **Longitudinal Markers** | Broad shifts (depleted obligate anaerobes/SCFAs, expanded *Enterobacteriaceae*, high volatility) largely from pooled/cross-sectional models. | **Within-participant REML** + LOO/half-sample/pseudocount checks: only **1/118 species** (*R. bicirculans*, $\beta = -0.086$) passes, is fragile, and shrinks to **−0.0035** on test; **0/361 pathways** pass. |
| **Uncertainty (UQ)** | Almost always omitted (point predictions only). | **Cross-conformal intervals (`U0`)** achieve **92.7% / 96.5%** coverage, but are too wide (~1,228 µg/g; 72% span 50 & 250 µg/g). `U2`/`U3` dropped by gate. |

### B. Study-by-Study Comparison Against Landmark Papers

| Prior Study | Cohort & Method | Key Finding in Prior Paper | How MICRO-TRACE (`v2`) Differs / Stress-Tests It |
|---|---|---|---|
| **Lloyd-Price et al. (2019, *Nature*)** | **IBDMDB / HMP2** (132 subjects, multi-omics). Longitudinal dysbiosis profiling. | Active disease tracks with obligate→facultative anaerobe shifts, SCFA/bile acid depletion, and temporal instability. | Uses the **exact same cohort**, shifting from *descriptive dysbiosis* to **out-of-participant forecasting of future FC**—showing those signals do not beat today's FC. |
| **Halfvarson et al. (2017, *Nat. Microbiol.*)** | Longitudinal IBD + controls (3-month intervals). "Healthy plane" volatility. | IBD microbiomes are far more volatile, **but distance from the healthy plane did not linearly track instantaneous FC**. | **Independently reinforces their caution:** even with biweekly shotgun metagenomics and modern ML, within-patient shifts weakly track same-visit FC and fail to forecast future FC. |
| **Braun et al. (2019, *Am. J. Gastroenterol.*)** | Prospective quiescent CD (up to 2 yrs). Individualized dynamics before flares. | Higher individualized microbial instability and taxa shifts precede clinical relapse. | Tests whether taxonomic/trajectory history (`M2`, `M5`) adds **predictive gain beyond current FC**; on HMP2 it does not (2-fold rise balanced accuracy **0.354** vs. 0.333 chance). |
| **Clooney et al. (2021, *Gut*)** | Intercontinental 16S (303 CD, 228 UC, 161 controls). Variance ranking + ML. | Geography & CD status dominate variance; ML separates IBD vs. controls and active vs. inactive states. | Adjusts C2 explicitly for **study site and read depth**, and excludes non-IBD controls from the primary analysis so control-vs-IBD separation cannot inflate results. |
| **Ruiz-Perez et al. (2021, *mSystems*, PALM)** | **IBDMDB / HMP2**. Dynamic Bayesian Networks aligning multi-omics. | Reconstructs temporal cross-omic regulatory interactions across taxa, genes, metabolites, and host transcripts. | Complements interaction discovery with a **clinical utility benchmark** against a 2-parameter clinical line and finite-sample uncertainty intervals. |
| **Hansen et al. (2025, *Inflamm. Bowel Dis.*, IBSEN III)** | Adult IBD inception cohort. Baseline microbiome vs. biochemical markers. | Baseline microbiome had limited diagnostic reach and improved UC classification over FC only mildly. | Mirrors this conclusion in a **longitudinal forecasting** setting and identifies IBSEN III as a natural external validation target. |
| **Constantine-Cooke et al. (2023+) & PREdiCCt (2026, *Gut*)** | Large clinical IBD cohorts (LCMMs, `landmaRk`) + FC relapse meta-analyses. | Baseline and longitudinal **FC itself** strongly predicts objective flares (meta-analysis SROC AUC **0.82–0.85**; optimal cutoff ~150 µg/g). | Validates why **today's FC + horizon** is the true benchmark to beat in IBD forecasting. |

---

## 10. Engineering, Reproducibility, Repository Map & Interactive Web App

### Repository Map
- `docs/MICRO_TRACE_Protocol_Amendment_1.md` — Frozen v2 scientific contract.
- `docs/FINDINGS.md` — Summary of v1 vs. v2 results.
- `docs/manuscript/manuscript.md` — Full paper draft (`v0.4`) + `tables/` & `figures/` (with SHA-256 provenance) + `checklists/` (`TRIPOD+AI`, `STORMS`, `STROBE`).
- `docs/project_notes/` — Institutional memory (`decisions.md` ADRs `001`–`020`, `bugs.md`, `key_facts.md`, `issues.md`).
- `micro_trace/src/micro_trace/` — Core Python pipeline (`c1`, `c2`, `c3`, `evaluation`, `reporting`, `webapp`).
- `micro_trace/reports/` — Committed outputs (`c1_v2/`, `c2_v2/`, `c3_v2/`, `test_v2/`, `exploratory_subtype/`).
- `web/` — Interactive 3D scroll-story presentation + FastAPI backend.

### Verification & Reproducibility Status
- **Checksums:** `SHA256SUMS.txt` verified **104 / 104** files in a clean clone.
- **Automated Tests:** **399 passed** (exit 0) in a fresh `uv` environment (`6` raw-data tests marked `requires_raw_data`); **466 passed** locally including post hoc subtype-model tests.
- **Independent Audit:** An independent reviewer re-derived **150 manuscript numbers**; all analysis numbers matched.
- **Interactive 3D Web App (`web/` + `micro_trace.webapp.api`):**
  - 19-chapter scroll story built with Three.js + BodyParts3D GI anatomy (*credit required: "BodyParts3D, (c) The Database Center for Life Science licensed under CC Attribution-Share Alike 2.1 Japan"*).
  - Live simulator bound strictly to the frozen **`LAD AR(1)+horizon`** model (two live sliders: index FC and elapsed days) using IBD-dev-only pseudonymised data, API validation, and CORS allowlist. *(Open QA item: final real-browser verification check.)*

---

## 11. Limitations, Open Items & Team Q&A Cheat Sheet

### Core Limitations to State Openly
1. **Small Sample Size:** `56` dev and `13` test IBD participants from a single US cohort. Test MDE (`0.032–0.046 MAE`) cannot rule out small or moderate microbiome benefits.
2. **Post Hoc Test Stage:** Test results are post hoc due to the frozen-run crash and post-freeze scorer fixes (Gate 6 not met).
3. **Prior Dev Exposure:** Amendment 1 was written after seeing `v1` development results on the same `56` participants.
4. **Cohort Demographics & Assay Gaps:** `46.4%` pediatric (`<18`), mostly European ancestry; `date_of_receipt` lag; unverified ELISA LOQ units; declining FC measurement rate (`51% → 33%`); and undated biologics/steroids/5-ASA.
5. **Research Only:** Not validated externally and not intended for clinical decision-making.

### Team Q&A Cheat Sheet (For Presentations & Reviews)

- **Q1: "If `M2` got 0.2643 MAE and `M1` got 0.2748, didn't gut bacteria help?"**
  *No.* Nested CV picked a weaker tree model (`HGB-L1`) for `M1` (`0.2748`) and a median linear model (`QuantileRegressor(0.5)`) for `M2` (`0.2643`). When you hold `QuantileRegressor(0.5)` fixed across both, `M1` (`0.2622`) actually beats `M2` (`0.2643`), and `LAD AR(1)+horizon` beats both (`0.2569`).
- **Q2: "Why did our 63.3% up/down accuracy fail to catch flares?"**
  Half of all visit-to-visit FC changes are tiny (<1.3-fold), and high/low values naturally drift back toward the average (*mean reversion*), giving ~60% sign accuracy even for simple rules. On real 2-fold rises (`32` events), the winning model only caught `2` (`6.25%` sensitivity).
- **Q3: "Does this prove the gut microbiome has no role in IBD?"**
  *Not at all.* It only shows that in **HMP2 (`n=56` dev / `13` test)**, stool shotgun metagenomics did not measurably improve **next-visit FC forecasting** beyond today's FC. It says nothing about diagnosis, treatment response, host genetics, or larger cohorts.
- **Q4: "Why did `v1` find 20 pathways and `v2` find 0?"**
  Two reasons: `v2` removed the 19 non-IBD controls from the primary analysis (adding them back recovers 28 pathways) and used a strict within-participant REML model adjusted for site, read depth, and conservative $t$-degrees of freedom.
- **Q5: "Why keep a negative result instead of tuning until something works?"**
  Tuning until something passes is overfitting/p-hacking. Freezing the protocol, reporting the exact null result, and disclosing the post hoc test hiccup makes our work scientifically credible and directly useful to the IBD AI community.
- **Q6: "What should we do next?"**
  Complete the remaining owner manuscript placeholders (`[[OWNER]]`), run the final real-browser check on the 3D web app, and validate this exact leak-free pipeline on larger prospective cohorts like **IBSEN III** or **PREdiCCt**.
