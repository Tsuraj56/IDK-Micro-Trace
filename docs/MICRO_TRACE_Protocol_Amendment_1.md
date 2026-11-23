# MICRO-TRACE Protocol Amendment 1

- **Version:** 1.0
- **Date:** 2026-11-23
- **Status:** FROZEN — approved by the owner at Gate 1 (2026-11-23)
- **Amends:** `MICRO_TRACE_Research_PRD_and_Protocol.md` Protocol v1.1 (2026-11-10). The v1.1 document stays unchanged as the historical record.
- **Basis:**
  - The reframe plan, `docs/MICRO_TRACE_Reframe_Plan.md` (v1.0, 2026-11-22), including its decisions `RD-1` to `RD-5` and project-memory record `ADR-016`.
  - The two audits of 2026-11-21: `docs/audits/MICRO_TRACE_PreSubmission_Audit_2026-11-21.md` (`A1-F*`) and `docs/audits/MICRO_TRACE_Second_Audit_2026-11-21.md` (`A2-F*`).
  - The Phase 0 read-only metadata audit of 2026-11-22 (`docs/project_notes/key_facts.md` section 9).
- **Scope of the freeze (plan section 6).** This Amendment freezes the *science*: research questions and tiers, estimands, populations, comparators, model families, the confirmatory family and multiplicity rule, the selection and conclusion rules, the guild member allowlist, and the test-set rule. It does not freeze implementation details (function names, file paths, code line references), which stay in the plan and may shift during Phase 2. Changing how frozen content is implemented needs no amendment. **Changing the frozen content needs a dated, owner-approved deviation**, logged against this Amendment. Once this Amendment is approved and committed, no sentence in sections 1 to 10 may change except through such a deviation.
- All section 11 proposals (P-1 to P-6), section 12 resolutions (O-1 to O-13) and section 7.4 decisions (G-1 to G-3) were approved by the owner on 2026-11-23 and are frozen.

---

## 1. Scope and primary claim

- **In scope:** three components on IBDMDB/HMP2, with one locked test-set evaluation.
  - **C1:** causal forecasting of next-visit fecal calprotectin (FC), as `log10(FC+1)`, and whether stool shotgun metagenomics adds forecasting value beyond today's FC and clinical history.
  - **C2:** within-participant microbial and pathway markers of same-visit inflammation, plus which bacteria carry the inflammation-associated pathways, plus an exploratory prospective association analysis.
  - **C3:** participant-aware conformal prediction intervals around the final C1 model, calibration at the clinical cutoffs of 50 and 250 µg/g, and width-based abstention.
- **Removed from this paper (Appendix B items 8 and 9 of the plan, section 10 below):** C4 dietary-pattern decision support (planned in v1.1, never implemented); cross-omic attention (replaced by RQ2b); `level`-mode `ElasticNet` re-runs and direct classifiers for `M2` to `M5`; `TabPFN v2`.
- **Deferred to future work:** external validation on IBSEN III (16S only, access pending; stated as a limitation); metatranscriptomics (`MTX`) sensitivity.
- **Out of scope:** any clinical deployment claim.
- **Provisional title (final wording after Phase 6 test results):** *Does the gut microbiome forecast intestinal inflammation beyond fecal calprotectin? A leak-free longitudinal evaluation of the IBDMDB/HMP2 cohort.*
- **Primary scientific claim structure.** The paper claims "stool metagenomics adds value" only under the two-stage conclusion rule of section 4.9. Otherwise it reports "no detectable added value" together with the confidence interval.

---

## 2. Data, population and outcome

### 2.1 Data release and cohort constants

- **Source:** HMP2/IBDMDB metadata release `hmp2_metadata_2018-08-20.csv` (`5,533` rows x `490` columns; the earlier figure of `713` columns was wrong and is corrected). Shotgun metagenomic products dated 2018-05-04 (`MetaPhlAn3` taxonomic profiles and `HUMAnN3` pathway abundances, "v3" profiles only).
- **Cohort:** `131` participants (`66` CD, `38` UC, `27` nonIBD); `1,638` metagenomic (MGX) samples reduce to `1,595` unique physical collection visits after removing `43` technical (`_TR`) and pilot (`_P`) replicates.
- **FC visits:** `636` stool collection events with FC across `98` participants.
- **Visit identity:** a visit is a physical collection event, identified by the HMP2 collection identifier `site_sub_coll`, never by `External ID` (which is reused across omics layers) and never by `week_num`.

### 2.2 Index and outcome definition (unchanged from v1.1 except as listed in section 10)

- **Same-collection (`0d`) matching:** an MGX sample is matched to FC only when both come from the same collection event. This gives `503` MGX+FC visits across `95` participants (the C2 current-FC cohort and the C1 index cohort).
- **Consecutive next-FC pairs:** each index visit (with MGX and FC) is paired with that participant's next visit that has FC. This gives `445` pairs across `93` participants (`341` IBD pairs from `69` IBD participants: `42` CD with `216` pairs and `27` UC with `125` pairs; `104` nonIBD pairs from `24` participants).
- **Target:** `y = log10(FC + 1)` with FC in µg/g stool. The forecast target is the change `Δy = y_next - y_index`; the level forecast is `ŷ_next = y_index + Δ̂y`.
- **Causality rule:** only information recorded on or before the index visit may be a predictor. Future FC, future medication and any post-index value are never predictors.
- **FC harmonisation:** `FC = fecalcal` where present, otherwise `fecalcal_ng_ml`. No row carries both columns. In the non-test audit, events recorded under both copies differ by at most `9.7e-05` (rounding), so the copies agree.
- **Event date:** the visit date is `date_of_receipt` (date the laboratory received the sample), not the date of collection. Shipping and intake lag therefore adds jitter to elapsed days between visits and to any velocity feature that divides by elapsed time. This is disclosed as a limitation.
- **Control group disclosure:** HMP2 `nonIBD` participants are symptomatic referrals in whom IBD was ruled out. They are not healthy controls and are never described as such.

### 2.3 Frozen participant partition

- **Split:** `75` development participants (`34` CD, `22` UC, `19` nonIBD; `371` consecutive pairs) and `18` untouched test participants (`8` CD, `5` UC, `5` nonIBD; `74` consecutive pairs), seed `42`, stratified by diagnosis, zero participant overlap. Development participants are assigned to `5` participant-grouped cross-validation folds (`15` participants per fold in the all-participant partition).
- **Test partition status:** untouched. No test outcome, test metric or test-derived quantity has been used for any decision (v1.1 section 4.4 rule retained).

### 2.4 Primary population: IBD only

- **Primary:** IBD (CD + UC) participants only.
  - **Development:** `56` participants (`34` CD, `22` UC); `286` consecutive pairs (`178` CD, `108` UC); `317` same-day current-FC visits (`196` CD, `121` UC; re-verified after the Phase 2 table rebuild).
  - **Test (counts only; outcomes untouched):** `13` IBD participants (`8` CD, `5` UC) with `55` consecutive pairs, within the `18`-participant (`74`-pair) test partition.
  - **Folds:** the frozen five fold assignment, restricted to the `56` IBD participants (counts only): fold `0`: `12` participants (`7` CD, `5` UC), `50` pairs; fold `1`: `11` (`7` CD, `4` UC), `50` pairs; fold `2`: `11` (`7` CD, `4` UC), `67` pairs; fold `3`: `11` (`7` CD, `4` UC), `57` pairs; fold `4`: `11` (`6` CD, `5` UC), `62` pairs.
  - **Horizon:** the all-cohort median inter-visit horizon is about `56` days. The exact IBD-only median and interquartile range are to be computed and reported (Phase 2 and Phase 7).
- **Sensitivity (all participants):** `75` development participants (adding `19` nonIBD participants with `85` pairs and `98` current-FC visits), scored on `18` test participants. All-participant results are secondary and carry no primary claim.
- **Event counts in IBD development (for power context):**
  - `58` next visits reach `FC >= 250 µg/g`.
  - `225` pairs have index FC below `250 µg/g`; of these, `23` become new flares, spread across `17` participants (per fold: `5`, `2`, `3`, `5`, `8`).
  - At the 2-fold change threshold: `32` rises, `206` stable, `48` falls (`286` pairs).
  - The new-flare analysis is therefore secondary and descriptive (section 4.11, `<10` stratum rule), never a headline.

### 2.5 Pediatric and adult reporting (RD-4)

- Pediatric participants (under `18` at consent) and adults (`18` or older) are reported separately as subgroup metrics within the same primary models. No adult-only primary cohort and no separate pediatric or adult models.
- IBD development: `26` pediatric participants (`123` pairs) and `30` adults (`163` pairs); the two sum to `56` participants and `286` pairs.

### 2.6 FC assay facts (Phase 0 audit, 2026-11-22)

- **Kit (documented):** QUANTA Lite Calprotectin ELISA (Inova Diagnostics `704770`), per Lloyd-Price et al., *Nature* 2019, Methods.
- **Not documented in any reachable source:** the units of `fecalcal` versus `fecalcal_ng_ml`, and any lower or upper quantification limit. The Inova package insert was not retrieved. Values are treated as µg/g stool on the standard ELISA scale.
- **Secondary-source range:** a clinical study states the standard QUANTA Lite range as `15.6-1000 µg/g` (Inflamm Bowel Dis 2024, `https://doi.org/10.1093/ibd/izae005`). The FDA 510(k) summary K170993 gives the Extended Range ELISA as `27.1-3,000.0 mg/kg`. The kit version used by HMP2 (2013-2016) may differ.
- **Observed values, non-test participants (`113` participants, `18` test participants excluded before FC columns were read; `80` have FC):** `1,679` rows with FC collapse to `529` events; minimum `3.45`, maximum `493.7`; events `>= 450 µg/g`: `3`; `>= 490 µg/g`: `1`; `<= 15 µg/g`: `90`; no pile-up at the maximum.
- **All-cohort floor clustering (plan Appendix A, `A2-F2`):** `116` of `636` FC visits (`18.2%`) are `<= 15 µg/g`.
- **FC distribution (all `636` visits, `98` participants):** median `70.62 µg/g`; interquartile range `17.00-218.20 µg/g` (plan Appendix A, `A1-F29/F30`).
- **Disposition:** see P-1 in section 11.

---

## 3. Research questions and tiers

Tiers: **P** primary (pre-specified, drives the conclusion), **S** secondary (pre-specified, supportive), **E** exploratory (hypothesis-generating only). All questions refer to the IBD primary population unless stated.

### 3.1 C1 forecasting

- **RQ1 (P).** In participants with IBD, does adding stool metagenomic features to today's FC and clinical history improve prediction of next-visit `log10(FC+1)` compared with (a) persistence, (b) `LAD AR(1)`, and (c) `LAD AR(1)+horizon`?
  - **Estimand:** the paired difference in unweighted pooled out-of-fold (OOF) mean absolute error (MAE) between two models, with a 95% participant-cluster percentile bootstrap CI (`B = 2,000`, `seed = 42`). Pre-specified sensitivity estimand: the `1/m_p` participant-weighted pooled OOF MAE (`m_p` = number of pairs of participant `p`), addressing informative FC testing (`A1-F13`: participant mean `log10(FC+1)` versus share of MGX visits with FC, Spearman `ρ = 0.31`, `p = 0.002`).
  - **Population:** `56` IBD development participants, `286` pairs.
  - **Comparators and metrics:** section 4.
  - **Pre-specified comparisons:**
    - `M1` versus `LAD AR(1)` and versus `LAD AR(1)+horizon`: does clinical history add value over index FC alone?
    - `M1+seq` versus `M1`: do sequencing-QC features add value?
    - `M2`, `M3`, `M4` versus `M1`: does taxonomy, function, or both add value?
    - `M5` versus `M4`, and `M5` versus `M1_traj`: does microbiome trajectory history add beyond clinical and FC trajectory history?
    - The chosen final model versus `LAD AR(1)` and versus `LAD AR(1)+horizon`.
- **RQ1b (S).** Can the models (i) classify next-visit `FC >= 250 µg/g`, and (ii) identify new flares (index `FC < 250` and next `FC >= 250`)?
  - **Metrics:** AUROC and AUPRC with CIs (subject to the `<10` stratum rule), calibration slope, intercept and curve, Brier score, and decision-curve net benefit across threshold probabilities `0.10` to `0.50` in steps of `0.01` with a pre-set reference threshold of `0.20`.
  - **Comparators:** persistence and `LAD AR(1)` residual-derived probabilities (same pipeline as RQ3b).
- **RQ1c (S).** Does error differ by subtype (CD, UC), age group (`<18`, `>=18`), study site, and horizon (`<= 35`, `36-70`, `> 70` days)? An additional descriptive stratum for CD by Montreal location is defined in P-3 (section 11).
- **RQ1d (S).** Can the models predict a clinically meaningful change in next-visit FC better than persistence and `LAD AR(1)`? Classes, metrics and thresholds are in section 4.8.

### 3.2 C2 microbial signatures

- **RQ2a (P).** Which species, MetaCyc pathways and literature-curated guilds are associated with same-visit `log10(FC+1)` *within participants*? Population: `56` IBD development participants, `317` visits. Model and inference: section 5.1.
- **RQ2b (S).** Which bacterial species contribute the FC-associated pathways? Method: HUMAnN3 species-stratified pathway abundances (section 5.3). Replaces cross-omic attention.
- **RQ2c (E).** Does any feature measured today relate to next-visit FC beyond today's FC, and does this differ between CD and UC? Method: section 5.4. Reported as exploratory.

### 3.3 C3 uncertainty and abstention

- **RQ3a (P).** Can participant-aware conformal prediction (weighted `1/m_p`) around the chosen C1 model achieve participant-weighted marginal `90%` coverage across unseen participants, reporting the per-participant coverage distribution? How informative are the intervals at `50` and `250 µg/g`?
  - **Metrics:** participant-level coverage (mean, median, interquartile range across participants); visit-level coverage; width in log units and µg/g; share of intervals spanning both cutoffs; coverage by subtype, age group, site, and index-FC stratum (`<50`, `50 to <250`, `>=250 µg/g`); and coverage by future-FC stratum (same three bins), labelled explicitly as a retrospective error-regime diagnostic and not a prospective calibration guarantee. The `150 µg/g` secondary cutoff is added per P-5(d).
- **RQ3b (S).** Is the predicted probability of next-visit `FC >= 250` calibrated? Metrics: Brier score and calibration curve; same pipeline as RQ1b. Three-class conformal prediction sets are dropped.
- **RQ3c (S).** Does width-based abstention (withholding the next-visit forecast when the interval width exceeds a threshold `τ`, and deferring to today's measured FC and standard clinical monitoring) reduce error on accepted forecasts, including relative to persistence, and which strata are abstained on?
  - **Metrics:** risk-coverage curve and area under the risk-coverage curve (`AURC`) with CI; persistence error on the accepted subset; abstention rate by index-FC stratum and subtype.

---

## 4. C1 methods

### 4.1 Shared rules (selection and inference)

- **Grouping:** every split is participant-grouped (outer cross-validation, middle family-choice cross-validation, inner hyperparameter tuning, stability selection, conformal calibration). Any inner cross-validation uses `GroupKFold` on participant with `n_splits = 3`, uniformly across C1 and C3.
- **Preprocessing:** every preprocessing step (prevalence filter, centered log-ratio transform, pseudocount, median imputation, scaling, one-hot categories) is fitted on training data only, refitted inside every outer, middle and inner training split, and applied unchanged to the validation part.
- **Inference:** participant-level cluster percentile bootstrap (`B = 2,000`, `seed = 42`) for every performance metric and every paired difference. Paired comparisons use the same OOF predictions. **Pooled OOF metrics are primary**; fold means are supplementary.
- **`<10` stratum rule:** on any stratum with fewer than `10` participants or fewer than `10` events, bootstrap CIs are omitted and counts plus point metrics are reported.
- **OOF predictions:** every reported metric must come from a stored OOF prediction table identifying pair, participant, fold, true value, prediction and model.

### 4.2 Baselines

- `B0`: training-fold mean of `y_next`.
- `Persistence`: `ŷ_next = y_index` (so `Δ̂y = 0`). Directional accuracy does not apply to persistence and is never reported for it.
- `AR(1)`: `y_next = a + b · y_index`, fitted by least absolute deviations (`LAD`, `QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs")`, the primary MAE comparator) and by ordinary least squares (`OLS`, `LinearRegression`) on training folds.
- `AR(1)+horizon`: `y_next = a + b · y_index + c · log1p(elapsed_days) + d · (y_index · log1p(elapsed_days))`, where `elapsed_days` is the number of days from the index visit to the next visit. Fitted by `LAD` (primary) and `OLS` on training folds.
- A mixed-effects `AR(1)` baseline is excluded to avoid Nickell dynamic-panel bias when conditioning on the lagged outcome.

### 4.3 Arms

All arms predict `Δy`. All feature definitions are cross-sectional at the index visit unless stated.

- **`M1` (clinical only).** Index FC; horizon (elapsed days); age at consent; age at diagnosis; sex (with a missingness indicator); diagnosis (CD or UC); `HBI` (CD) and `SCCAI` (UC), each with an explicit missingness indicator and training-median imputation; parsed symptom scales (bowel frequency, abdominal pain, general wellbeing); verified medications (dated `Antibiotics` and `Immunosuppressants` status at the index visit; see section 11, Phase 0 dispositions); and study site as training-fitted one-hot indicators plus an unknown-or-missing level. **Zero sequencing-derived features.**
  - Symptom scales are ordinal: bowel frequency bins `0-3`, `4-6`, `7-9`, `>9` coded `0`, `1`, `2`, `3` (the bins `4-6` and `7-9` appear in the source as Excel-mangled date strings and are mapped back); abdominal pain `none`, `mild`, `moderate`, `severe` coded `0`, `1`, `2`, `3`; general wellbeing `very well` (and `generally well`, which does not occur in HMP2) `0`, `slightly below par` `1`, `poor` `2`, `very poor` `3`, `terrible` `4`; matching is case-insensitive. Any non-null value that cannot be mapped is reported in a parse audit and is not silently dropped.
  - `Montreal` location is not an `M1` feature (P-3).
- **`M1+seq`:** `M1` plus four sequencing-QC variables: log10 of filtered read count, its missingness indicator, human-read fraction, and its missingness indicator.
- **`M1_traj`:** `M1` plus causal trajectory features of clinical variables and FC only (no microbiome change terms, no Bray-Curtis): visit counters (prior visit present, number of visits up to the index, days since first visit, days since previous visit) and, for FC, `HBI` and `SCCAI`: previous value, change from previous value, velocity (change divided by the days since the previous measurement visit; never the forecast horizon), rolling mean, SD, minimum, maximum and slope over visits up to and including the index.
- **`M2 = M1 + taxonomy`:** clean `M1` plus centered log-ratio (CLR) species (retained at `>= 10%` training prevalence), alpha diversity (Shannon, Simpson, species richness) and the curated taxonomic guilds of section 7.
- **`M3 = M1 + function`:** clean `M1` plus CLR unstratified MetaCyc pathways (`>= 10%` training prevalence) and the curated functional guilds of section 7.
- **`M4 = M1 + both`:** clean `M1` plus the `M2` and `M3` blocks.
- **`M5 = M4 + causal trajectory`:** `M4` plus Bray-Curtis dissimilarity from the previous MGX visit, days since the previous MGX visit, and the full causal trajectory features (same suffix set as `M1_traj`) for FC, clinical scores, diversity and curated guilds, plus the top-species and top-pathway change terms. The log-ratio change `log10((current+1)/(previous+1))` is used **only** for `HBI`, `SCCAI` and Shannon diversity, and is omitted for FC and for guild variables.
- **CLR zero handling:** the pseudocount is a training-data quantity (half the minimum positive relative abundance in the training partition).
- **Arm isolation:** each arm sees only its own features. In particular `M1` contains no sequencing-derived variable, and Bray-Curtis and days-since-previous-MGX appear only in `M5`.
- **Retired arms (not reported as headline):** `M0` as a separate arm (it is `Persistence`), `M_guild`, `M_guild_delta`, `B3`, `B4`.
- `M1_traj` and `M5` are the two longitudinal trajectory arms on which the secondary neural comparison runs (section 4.5).

### 4.4 Primary model families and nested family selection

- **Target mode:** `Δy` for every tabular and neural model. `level`-mode `ElasticNet` and direct `M2` to `M5` classifiers are dropped.
- **Four primary families**, each with its own inner hyperparameter search where it has a grid; `StandardScaler` is fitted inside every inner `GroupKFold(n_splits=3)` split via `GridSearchCV` with participant groups:
  - **`ElasticNet`:** `GridSearchCV(Pipeline([StandardScaler, ElasticNet(max_iter=5000)]))` over `l1_ratio` in `{0.1, 0.5, 0.7, 0.9, 0.95, 1.0}` and `alpha` in `13` log-spaced values from `1e-4` to `1` (`np.logspace(-4, 0, 13)`), scoring negative mean squared error.
  - **`QuantileRegressor(0.5)`:** `GridSearchCV(Pipeline([StandardScaler, QuantileRegressor(quantile=0.5, solver="highs")]))` over `alpha` in `np.logspace(-4, 0, 13)`, scoring negative mean absolute error.
  - **`HGB-L2`:** `HistGradientBoostingRegressor(loss="squared_error", max_iter=120, max_depth=5, learning_rate=0.05, min_samples_leaf=20, l2_regularization=1.0)`; fixed settings, no grid.
  - **`HGB-L1`:** the same with `loss="absolute_error"`.
- **Nested family selection (primary evaluation of every arm `M1`, `M1+seq`, `M1_traj`, `M2`, `M3`, `M4`, `M5`; owner decision 2026-11-22):**
  - **Outer:** the frozen `5` participant-grouped development folds.
  - **Middle (family choice):** inside each outer training fold, `GroupKFold(n_splits=3)` on participant. For each middle split and each of the four families, run that family's own hyperparameter search (inner grouped `GridSearchCV`, fitted on the middle-training part only), predict the middle-validation part, and pool the predictions into one middle-OOF MAE per family.
  - **Choice:** the family with the lowest middle-OOF MAE; ties within `+0.002` go to the simpler family under the order `ElasticNet < QuantileRegressor(0.5) < HGB-L2 < HGB-L1`.
  - **Refit and score:** refit the chosen family (with its hyperparameter search) on the whole outer training fold and predict the outer fold once. The arm's OOF predictions therefore include the cost of choosing a family; no arm is represented by a best-of-four family picked on the outer folds.
  - **Logging:** the chosen family and hyperparameters per outer fold are reported (family stability across folds).
- **Confirmatory contrasts use these nested-arm OOF predictions.** Fixed-family results (every family on every arm) are reported as descriptive only.

### 4.5 Secondary comparisons (descriptive only)

- `RandomForestRegressor(n_estimators=150, max_depth=8, min_samples_leaf=3, random_state=42+fold)`.
- **`MicroTrace-Attn`:** a continuous-time residual cross-attention network over visits `1..t`, predicting `Δy`, evaluated **only** on `M1_traj` and `M5`, with arm-gated inputs (no out-of-arm features), `loss = L1`, `embed_dim = 48`, `num_heads = 4`, `dropout = 0.15`, `lr = 1e-3`, `weight_decay = 1e-3`, `epochs = 35`, `batch_size = 32`, a `20%` participant-grouped inner validation split (`seed = 42 + fold`) used only to choose the stopping epoch, then refit on `100%` of the outer training fold at that epoch with a fixed cosine learning-rate schedule (`T_max = 35`), deterministic CPU execution. Static anchor inputs: index FC, elapsed days, age, and diagnosis indicators.
- Both are excluded from final-model winner selection. `TabPFN v2`, `mTAN` and `STraTS` are rejected comparators.

### 4.6 Unified residual-to-probability pipeline (RQ1b, RQ1d, RQ3b)

- **Applied to the key comparator suite:** `Persistence`, `LAD AR(1)`, `LAD AR(1)+horizon`, the best `M1`, and the final model. The same inner-OOF residuals serve C3.
- **Residuals:** inside each outer training fold, collect inner `GroupKFold(n_splits=3)` OOF residuals `e_j = y_j - ŷ_inner(X_j)`. For `Persistence`, the training-fold residual is `e_j = y_j - y_index,j`.
- **Raw probability:** `p_raw(c | X) = Σ_j w_j · 1(ŷ(X) + e_j >= c)`, with `w_j` proportional to `1/m_p` and normalised to sum to `1`; when scoring inner fold `k`, inner fold `k`'s own residuals are excluded.
- **Calibration:** Platt scaling by `LogisticRegression(penalty=None, solver="lbfgs")` on `logit(clip(p_raw, 1e-6, 1 - 1e-6))`, fitted on pooled inner-OOF `(p_raw, y)` pairs, separately for two binary targets only: `P(Y >= log10(251))` (that is `FC >= 250 µg/g`; fitted on all outer-training pairs and evaluated overall and on pairs with index `FC < 250`), and `P(Rise) = P(Δy >= +0.30)`.
- The same pipeline gives identical outputs for RQ1b and RQ3b.

### 4.7 Clinical endpoints (RQ1b)

- Calibrated probabilities for `FC >= 250 µg/g` and for new flares come from the section 4.6 pipeline. Decision curves cover threshold probabilities `0.10` to `0.50` in steps of `0.01` with reference threshold `0.20`.
- Comparators are `Persistence` and `LAD AR(1)`.
- Per the `<10` stratum rule, if new-flare events are too few for stable AUROC, report counts, sensitivity and specificity at the `20%` risk threshold, and CIs where permitted; make no model-comparison claim.

### 4.8 Direction and change classes (RQ1d)

- **Classes (on `Δlog10`):** Rise `>= +0.30` (a 2-fold increase of `FC+1`); Stable `|Δlog10| < 0.30`; Fall `<= -0.30`.
- **Sensitivity thresholds:** `0.18` (1.5-fold) and `0.48` (3-fold).
- **Discrete metrics** from hard thresholding of point predictions (`Δ̂y >= +0.30` Rise; `<= -0.30` Fall; else Stable): balanced accuracy, macro-F1, rise sensitivity, rise positive predictive value. Reported alongside Brier score and AUROC on the Platt-calibrated `P(Rise)`, with bootstrap CIs and under the `<10` rule. Also reported for participants not in active flare (index `FC < 250 µg/g`).
- **Comparators:** persistence ("always stable") and `LAD AR(1)`.
- **Reference (IBD development, `286` pairs):** `LAD AR(1)` catches `2` of `32` rises (`6.25%`); balanced accuracy `0.35` versus `0.33` for "always stable".
- **Why this replaces the old metric:** sign-only directional accuracy counted every change; half of IBD development changes are below 1.3-fold (median `|Δlog10| = 0.12`) and mean reversion alone gives about `60%`. The old metric may appear only as supplementary, with `LAD AR(1)` alongside and persistence marked not applicable.

### 4.9 Reporting metrics, confirmatory family and conclusion rule

- **Reported metrics:** unweighted pooled OOF MAE (primary); `1/m_p`-weighted pooled OOF MAE (sensitivity); RMSE and R² on the `log10(FC+1)` scale; median absolute error in µg/g; three-class agreement at `{<50, 50 to <250, >=250 µg/g}` (plus the `150 µg/g` descriptive addition of P-5(d)); binary `FC >= 250` logistic calibration slope and intercept; continuous OLS calibration `y_true ~ a + b · y_pred`.
- **Confirmatory contrasts (frozen), computed on nested-arm OOF predictions, with Holm correction within each claim family:**
  - **Microbiome family (4 contrasts):** `M2` vs `M1`; `M3` vs `M1`; `M4` vs `M1`; `M5` vs `M1_traj`.
  - **Clinical family (2 contrasts):** `M1` vs `LAD AR(1)`; `M1` vs `LAD AR(1)+horizon`.
  - **p-value:** for each contrast, the two-sided bootstrap `p = min(1, 2 · min(P*(ΔMAE <= 0), P*(ΔMAE >= 0)))` over the `B = 2,000` participant-cluster resamples. Holm adjustment within each family at family-wise `α = 0.05`. The dev-stage criterion is Holm-adjusted `p < 0.05`; unadjusted 95% CIs are reported alongside.
  - `ΔMAE` is defined as MAE of the reference model minus MAE of the candidate model, so a positive value favours the candidate. A contrast counts as a win for the candidate only if `ΔMAE` is positive and the criterion is met.
  - **Secondary and unadjusted:** `M1+seq` vs `M1`; `M5` vs `M4`; the final model vs `LAD AR(1)` and vs `LAD AR(1)+horizon`; all comparisons with `Persistence` and `B0`.
- **Conclusion rule:** "stool metagenomics adds value" is claimed only if a microbiome arm beats clean `M1` (`M2`, `M3` or `M4` vs `M1`, or `M5` vs `M1_traj`) on the development confirmatory criterion **and** shows same-direction replication on the locked test set (test replication rule below). "Clinical or overall modelling adds value over index FC" is claimed under the same two-stage criterion against `LAD AR(1)` and `LAD AR(1)+horizon`. Otherwise the report states "no detectable added value" with the CI. The development criterion for the six family contrasts is Holm-adjusted `p < 0.05`. With the bootstrap `p` defined above, an unadjusted `p < 0.05` holds exactly when the 95% percentile CI excludes zero, so the Holm criterion implies the CI condition of the conclusion rule; it is the operative, stricter rule.
- **Test replication rule:** on the `13` IBD test participants, a contrast that passes on development replicates if its point estimate has the same sign. No test-set significance is required or claimed (power statement, section 9).
- **New flares:** a microbiome benefit for new flares is reported as a secondary finding that needs external replication and is never promoted to a primary claim.

### 4.10 Final-model selection rule

- **Candidates:** `B0`, `Persistence`, `LAD AR(1)`, `OLS AR(1)`, `LAD AR(1)+horizon`, `OLS AR(1)+horizon`, and the arms `M1`, `M1+seq`, `M1_traj`, `M2`, `M3`, `M4`, `M5`, each arm entering as its nested-family procedure (not as separate arm-by-family combinations). Only torch-free baselines and the four primary tabular families are eligible. `RandomForestRegressor` and `MicroTrace-Attn` are never eligible.
- **Rule:** the lowest pooled OOF MAE. Ties satisfying `oof_mae <= min_oof_mae + 0.002` go to the simpler candidate under the strict lexicographic complexity order (arm rank first, then family rank within an arm, the latter relevant only inside nested family selection):
  - **Arm order (simpler to complex):** `B0 < Persistence < LAD AR(1) < OLS AR(1) < LAD AR(1)+horizon < OLS AR(1)+horizon < M1 < M1+seq < M1_traj < M2 ~= M3 < M4 < M5`. If `M2` and `M3` tie within the band, prefer the arm with fewer total features.
  - **Family order within an arm:** `ElasticNet < QuantileRegressor(0.5) < HGB-L2 < HGB-L1`.
- **Final refit (Phase 6):** the selected arm's family is chosen by the same procedure run on the full development set (middle `GroupKFold(n_splits=3)`), and that family and its hyperparameters are frozen.

### 4.11 Additional C1 reporting rules

- Report the `1/m_p`-weighted estimand wherever the unweighted pooled OOF MAE is reported.
- Apply the `<10` stratum rule to every stratum.
- Report the informative-testing descriptive analysis of P-5(b).
- Report both the P-1 (below-LLOQ) and P-4 (medication-change) sensitivities (section 11).

---

## 5. C2 methods

### 5.1 RQ2a: within-participant association (primary)

- **Population and outcome:** `56` IBD development participants, `317` same-day visits; outcome `log10(FC+1)` at the same visit.
- **Feature retention and zero handling:** species and pathways present (nonzero) in at least `10%` of the `317` IBD development current-FC visits are retained. Primary zero handling is the half-minimum-positive pseudocount followed by CLR; the other three variants of section 5.2 item 1 are the robustness sweep.
- **Model:** linear mixed-effects model with a participant random intercept, fitted by restricted maximum likelihood (REML). For each microbiome feature `x`, the fixed effects are the Mundlak decomposition:
  - `x_within` (feature minus the participant's mean) and `x_between` (the participant mean);
  - the same within/between pair for each time-varying covariate: `log_read_depth = log10(reads_filtered + 1)`, antibiotics, immunosuppressants/steroids (dated `Antibiotics` and `Immunosuppressants`);
  - uncentered time-invariant covariates: diagnosis (CD vs UC), age at consent, sex, `site_name`;
  - missingness indicators (`_is_missing`) for any covariate with missing values (never silent zero imputation);
  - dummy coding of `diagnosis` and `site_name` over the observed levels with the reference level dropped (`drop_first`).
  - Participants with a single visit contribute `x_within = 0` and inform the between-participant terms only.
- **Standardisation:** `x_within` is divided by its pooled within-participant SD.
- **Covariates deliberately absent:** biologics, `5-ASA`/mesalamine, `Prednisone` as a dated variable, BMI, NSAIDs, disease extent (unavailable as dated, usable data; section 11, Phase 0 dispositions and P-3).
- **Inference:** Wald-`t`. `t = β̂_within / SE`, referred to a t-distribution with **`df = G - p_between`**, where `G` is the number of participants in the fit and `p_between` is the count of: the intercept; all time-invariant covariates and their dummy columns; all `_between` terms (the feature's and those of the time-varying covariates); and all `_is_missing` indicators. This replaces the asymptotic `z` reference.
- **Stated limitation:** this cluster-level `G - p_between` t-reference is a conservative approximation. It is not a Satterthwaite or Kenward-Roger correction.
- **Exact computation:** a one-dimensional profile REML for the random-intercept variance, cross-checked to within `1e-6` against `statsmodels` `MixedLM(reml=True)` on the primary fits (about `490` IBD development features; approximate, to be fixed after Phase 2). The cross-check compares `β̂` and `SE` only, because `statsmodels` reports a `z` statistic.
- **Multiplicity:** Benjamini-Hochberg (BH) FDR applied to `p_within`, separately within each pre-specified family: guilds, species, pathways. Fits on the boundary (random-intercept variance equal to zero) are logged. Features whose fit does not converge are retained in the BH denominator and logged.
- **Pathway set:** all retained unstratified pathways are tested (no data-driven pre-filter), so the BH family is fixed before results (P-2).
- **Interpretation rule:** results are described as "inflammation-associated markers", never "drivers".

### 5.2 Robustness of RQ2a (all reported)

1. **Zero handling and transform sensitivity** (the half-minimum pseudocount is primary; these are the sweep): `1e-5`; the Martin-Fernandez et al. (2003) simple multiplicative replacement with `δ = 0.65 · min_pos` using the global minimum positive value across the retained training matrix; and a non-CLR transform `log10(relab + 1e-6)`.
2. **Leave-one-participant-out (LOO):** across the `56` single-participant drops, report the minimum total number of FDR-significant hits, and for each primary hit its minimum `|β|` and maximum FDR.
3. **All-participant sensitivity:** `75` development participants (adding the `19` nonIBD participants).
4. **Half-sample stability:** `50` complementary participant-split pairs (`100` CD/UC-stratified half-samples, `seed = 42`), refitting prevalence filter and CLR within each half-sample, dropping zero-variance or collinear covariates per half-sample, and reporting the selection frequency (`BH-FDR < 0.05` on `p_within`) over denominator `100` alongside the number of converged fits. Frequencies are descriptive; no stability threshold is frozen, and "robust" is defined only by the method-sensitivity rule of section 9.1.
5. **One-shot directional replication (Phase 6):** evaluate RQ2a development hits on the `13` IBD test participants, reusing the development-fitted retained feature lists and CLR pseudocounts (no test-set prevalence leakage), dynamically dropping zero-variance or collinear covariates at `N = 13`. Report sign concordance and Pearson and Spearman `r` of `β_within`. No standalone test-set FDR, because `N = 13` is underpowered for it.

### 5.3 RQ2b: bacterial contributors to FC-associated pathways

- **Scope:** only the pathways that are FDR-significant in RQ2a.
- **Data:** HUMAnN3 species-stratified pathway abundances (copies per million, CPM), excluding `UNMAPPED` and `UNINTEGRATED` rows. `pathway|g__X.s__Y` rows are joined to MetaPhlAn3 species by the species name after `s__`; `|unclassified` rows are kept separate.
- **Model:** the same within/between REML model as RQ2a, on `pathway|species` rows, with the named species' person-mean-centered `log10(relab + 1e-6)` marginal abundance added as an adjustment (omitted and logged for `|unclassified` or unmatched taxa).
- **Retention:** `>= 10%` prevalence; for the relative share of a species within a pathway (conditioned on the unstratified pathway being `> 0`), also `>= 10` non-zero participants.
- **Multiplicity:** separate BH-FDR families for `log10(CPM + 1e-3)` and for relative share.

### 5.4 RQ2c: next-visit association (exploratory)

- **Population and outcome:** IBD development pairs (`286`); outcome `Δy`.
- **Main-effects model:** population-averaged generalised estimating equation (`GEE`), `Δy ~ feature_t + y_index + log1p(elapsed_days) + diagnosis + covariates`, BH-FDR over `feature_t`.
- **Heterogeneity model:** the same plus `feature_t:diagnosis`, BH-FDR over `feature_t:diagnosis`, testing CD versus UC differences.
- **Why not a dynamic panel model:** conditioning on the lagged outcome in a mixed or Mundlak model introduces Nickell dynamic-panel bias at the short panel length (about `5.1` pairs per participant); the GEE avoids it.
- **Settings (both models):** independence working correlation; observations sorted by participant so clusters are contiguous; standardised uncentered `feature_t`; at least `3` non-zero participants required for binary or missingness-indicator features; bias-reduced (`CR2`-type) cluster-robust covariance with a logged fall-back to standard robust covariance if the bias-reduction matrix `(I - H_i)` is singular.
- **Cross-subtype correlation:** Pearson `r` between CD and UC RQ2c slopes across all retained species, pathways and guilds, tested by `B = 2,000` participant-label permutations (`seed = 42`) using closed-form OLS (matching the independence-working-correlation GEE point estimates), two-sided `p_perm = (1 + Σ 1(|r_perm| >= |r_obs|)) / (B + 1)`. This replaces the earlier test that treated about `500` correlated features as independent.
- **Covariates:** the index-visit values of the RQ2a time-varying covariates (uncentered), age at consent, sex and site.
- **Status:** exploratory; no FDR family is shared with RQ2a.

### 5.5 Supplement and interpretation

- **nonIBD and subtype-stratified C2 results move to the supplement** with their caveats: the nonIBD current-FC result falls from `103` to `2` pathway hits when one participant (`H4009`) is dropped (a CLR geometric-mean shift: `log_geomean` correlation with FC `r = +0.393`, `p = 6.3e-5`); exploratory status; small subtype sample sizes. These supplementary analyses carry no FDR-based claims (P-5(c)).
- **Literature check:** each reported primary hit receives a supporting-or-contradicting literature note (for example *Dialister invisus* versus Joossens et al., 2011).
- **Method sensitivity:** if the primary CLR model and a robustness check (non-CLR, pseudocount or LOO) disagree on a hit, report it as method-sensitive; only hits supported across the primary model and the sensitivity checks are called robust.
- **Pathway annotation flag:** P-2 (section 11).
- **Removed:** cross-omic attention; overlapping-fold "stability" selection; `SHAP`; the five-fold stability-selection experiments of v1.1 section 6.4.

---

## 6. C3 methods

### 6.1 Base model and procedure naming

- **Base model:** the single torch-free final C1 model of section 4.10 (which may be a baseline), refitted from raw data inside every inner fold so that preprocessing never sees outer-fold data. C3 wraps the final C1 model only, plus `Persistence` as a reference (P-5(e)).
- **Naming:** the procedure is called **participant-grouped OOF cross-conformal prediction**. Barber et al. (2021) `CV+` is not re-implemented and the label `CV+` is not used.
- **Nominal level:** `90%` (`α = 0.10`). Intervals are formed on the `log10(FC+1)` scale and converted to µg/g by `10^x - 1`.

### 6.2 Conformal systems

- **`U0` (homoscedastic):** the participant-cluster `1/m_p`-weighted conformal quantile `q_u0` of `|y - ŷ|` over pooled OOF residuals. The weighted quantile is defined as follows (frozen): give each of `G` participants total weight `1/G`, split equally over that participant's scores; sort scores ascending; set the target level to `min(1, 1 - α + 1/(G + 1))`; take the smallest score whose cumulative weight reaches the target (the largest score if none does).
- **`U2` (locally weighted):** nonconformity score `s_i = |y_i - ŷ_i| / σ̂(x_i)`; interval `ŷ ± q_u2 · σ̂(x)`.
  - **Scale model:** `σ̂(x) = max(expm1(clip(pred_log1p, 0.0, 10.0)), σ_floor)`, where `pred_log1p` predicts `log1p(|e|)` from standardised `X_sigma` by `GridSearchCV(Pipeline([StandardScaler, Ridge]))`, `alpha` in `np.logspace(-2, 3, 12)`, `GroupKFold(n_splits=3)`, scoring negative mean squared error. `σ_floor = max(0.05, 5th percentile of σ̂ on training data)`.
  - **`X_sigma`:** the `M1` clinical covariates if a baseline wins, otherwise the winner's tabular features. Random-forest tree spread is not used inside `σ̂` (cross-platform drift of up to `0.078` in `U2` bounds was verified).
  - **Cross-fitting:** `σ̂` predictions used to scale residuals come from a second, deterministically participant-shuffled `3`-fold grouped partition, distinct from the C1 inner residual partition (finite-sample cross-fitted residual coupling is an acknowledged approximation).
  - **Drop gate:** pooled development OOF `Spearman(σ̂, |e|) >= 0.2`. If it is below `0.2`, `U2` is dropped as a contribution and `U0` is reported as the method, with width-based `U3` abstention also dropped (section 9).
- **`U1` (diagnostic only):** uncalibrated `HistGradientBoostingRegressor` quantile regression at `0.05`, `0.50`, `0.95` on `X_sigma`, targeting `y_next`. Never presented as a competing "standard" method. `CQR` and three-class conformal sets are dropped.
- **Weighting:** exact `1/m_p` weighting is used uniformly in `U0`, `U2`, the `U3` thresholds, risk-coverage curves and subgroup audits (age, site, index-FC stratum, diagnosis, retrospective future-FC stratum), preserving all `286` pairs deterministically.

### 6.3 Dev-to-test calibration quantities (Phase 6, locked)

- **Leak-free `σ̂_oof`:** each outer fold's inner-trained `σ̂` scored on that outer fold (no fold-`k` target information).
- **Frozen quantities** from pooled outer-development OOF residuals `e_dev = y_dev - ŷ_oof_dev`:
  - `q_u0` = participant-cluster weighted quantile of `|e_dev|`;
  - `σ_floor = max(0.05, 5th percentile of σ̂_oof)`;
  - `q_u2` = participant-cluster weighted quantile of `|e_dev| / max(σ̂_oof, σ_floor)`;
  - `τ`-grid = left-continuous `1/m_p`-weighted empirical quantiles of `2 · q_u2 · max(σ̂_oof, σ_floor)` (no `+1` conformal bump).
- **Fitted artifacts:** the test-scoring `σ̂_dev` fitted on `(X_sigma_dev, log1p(|e_dev|))`, and the test-scoring Platt calibrators fitted on pooled outer-development OOF `(p_raw, y)`.
- **Separate blocks:** `primary_ibd` (`N = 56`) and `sensitivity_all` (`N = 75`).

### 6.4 Probability output (RQ3b)

- Shared with RQ1b: the Platt-calibrated inner-OOF empirical residual CDF pipeline of section 4.6.

### 6.5 Abstention (RQ3c, `U3`)

- Thresholds `τ` for training folds are left-continuous `1/m_p`-weighted empirical quantiles of the training-fold conformal width `2 · q_u2 · σ̂` (no `+1` bump) across the acceptance grid `(1.0, 0.9, 0.8, 0.7, 0.6, 0.5)`.
- **Abstain** when width `> τ`: the next-visit forecast is withheld and the user is deferred to today's measured FC and standard clinical monitoring.
- **Reporting:** risk-coverage curve and `AURC` (trapezoidal area under pooled OOF MAE on `log10(FC+1)` versus observed acceptance over `[0.5, 1.0]`) with CI; abstention rates by index-FC stratum and subtype; persistence error on accepted subsets.
- RQ3a to RQ3c are descriptive with participant-bootstrap CIs; no pass or fail criterion is pre-specified. RQ3a reports, descriptively, whether the 95% CI of participant-weighted coverage contains `0.90`.

---

## 7. Guild allowlist (frozen)

### 7.1 Definition and parsing rules

- **Aggregation:** each guild's value for a sample is `log10(S + 1e-6)`, where `S` is the sum of its members' relative abundances on the `0-1` scale (for taxonomic guilds, MetaPhlAn3 species relative abundance; for functional guilds, the HUMAnN3 unstratified pathway relative abundance used in the same pipeline).
- **Derived ratio:** the protective-to-pathobiont log-ratio is `log10((S_prot + 1e-5) / (S_path + 1e-5))`, where `S_prot` and `S_path` are the summed member relative abundances (`0-1` scale) of the SCFA/butyrate-producer guild and the pathobiont guild respectively (the same form as v1).
- **Exact token rules (no substring matching):**
  - A taxonomic member matches a MetaPhlAn3 clade only if the species name, taken as the text after the final `|s__` rank marker of the clade string with surrounding whitespace removed, equals the member's species name exactly.
  - A functional member matches a HUMAnN3 feature only if the pathway identifier, taken as the text before the first colon of the feature name with surrounding whitespace removed, equals the member's MetaCyc identifier exactly.
- **Curation rules (deterministic):**
  - Exclude uncharacterised `*_sp_*` and `*_CAG_*` species; non-human or animal-only taxa (`Enterococcus_asini`, `Veillonella_rodentium`, `Fusobacterium_equinum`); biosynthesis pathways in degradation guilds (`PWY-6145`); non-butanoate, non-propanoate, engineered or algal pathways in the butanoate SCFA guild; peptidoglycan recycling (`PWY0-1261`); non-gut archaeal, yeast, amino-acid or chondroitin-sulfur pathways in the sulfur/`H2S` guild (`PWY-5304`, `PWY-821`, `PWY-5347`, `PWY-6572`); and the malformed token `Subdoligranulum_`.
  - Candidate oxidative-stress MetaCyc identifiers to test against HMP2 (gate: at least `1` matched feature): `GLUTATHIONESYN-PWY`, `PWY-4081`, `DETOX1-PWY`, `DETOX1-PWY-1`.
  - Every guild must match at least `1` feature in HMP2 (`>= 1` feature gate).
  - **Evidence independence:** each member has at least one supporting citation that does not analyse IBDMDB/HMP2 data; HMP2-derived papers (e.g. Lloyd-Price 2019) may appear only as additional support. Selecting members from disease differences in the study's own samples would be circular.
- **Guilds to be defined** (names from v1.1 and the plan): SCFA/butyrate-producer taxa; pathobiont/Proteobacteria-bloom taxa; protective-to-pathobiont log-ratio; butanoate/propanoate SCFA fermentation pathways; sulfur/`H2S` metabolism pathways; oxidative-stress pathways; mucin/hexuronide degradation pathways; lipopolysaccharide (enterobacterial) pathways.

### 7.2 Allowlist (members and citations)

Members are listed exactly as in the verified allowlist (`48` members: `29` species, `19` pathways; guild sizes `16`, `13`, `7`, `1`, `1`, `6`, `4`). No member was chosen using FC or outcome data. Aggregation for every guild is `log10(S + 1e-6)` (section 7.1).

#### `guild_scfa_butyrate`: SCFA & Butyrate Producers

- **Type:** taxonomic
- **Aggregation:** log10 of the summed member relative abundances (`0-1` scale) plus `1e-6`
- **Members (16):**
  - `Faecalibacterium_prausnitzii`; citations: duncan2002_fprau, duncan2004_lactate
  - `Roseburia_intestinalis`; citations: duncan2002_rint, duncan2004_lactate
  - `Roseburia_hominis`; citations: kort2021
  - `Roseburia_faecis`; citations: louis2010
  - `Eubacterium_rectale`; citations: duncan2004_lactate, louis2010
  - `Eubacterium_hallii`; citations: duncan2004_lactate, louis2010
  - `Anaerostipes_caccae`; citations: schwiertz2002, duncan2004_lactate
  - `Anaerostipes_hadrus`; citations: allenvercoe2012
  - `Coprococcus_eutactus`; citations: notting2023
  - `Coprococcus_comes`; citations: munte2025
  - `Coprococcus_catus`; citations: sabater2026
  - `Roseburia_inulinivorans`; citations: naghibi2026
  - `Butyricicoccus_pullicaecorum`; citations: eeckhaut2008, eeckhaut2013
  - `Intestinimonas_butyriciproducens`; citations: bui2015
  - `Agathobaculum_butyriciproducens`; citations: ahn2016
  - `Anaerotruncus_colihominis`; citations: lawson2004

#### `guild_pathobiont`: Pathobionts & Proteobacteria

- **Type:** taxonomic
- **Aggregation:** log10 of the summed member relative abundances (`0-1` scale) plus `1e-6`
- **Members (13):**
  - `Escherichia_coli`; citations: gevers2014, darfeuille2004, lloydprice2019
  - `Klebsiella_pneumoniae`; citations: garrett2010, atarashi2017
  - `Proteus_mirabilis`; citations: garrett2010, jiang2025
  - `Haemophilus_parainfluenzae`; citations: gevers2014
  - `Fusobacterium_nucleatum`; citations: gevers2014, strauss2011
  - `Veillonella_parvula`; citations: gevers2014, she2026
  - `Ruminococcus_gnavus`; citations: henke2019
  - `Enterococcus_faecalis`; citations: balish2002
  - `Clostridioides_difficile`; citations: ananthakrishnan2010, ng2013
  - `Bilophila_wadsworthia`; citations: devkota2012
  - `Desulfovibrio_piger`; citations: loubinoux2002
  - `Desulfovibrio_fairfieldensis`; citations: loubinoux2002, rowan2010
  - `Campylobacter_concisus`; citations: zhang2014

#### `fguild_scfa_butanoate`: SCFA (Butanoate & Propanoate) Production Pathways

- **Type:** functional
- **Aggregation:** log10 of the summed member relative abundances (`0-1` scale) plus `1e-6`
- **Members (7):**
  - `CENTFERM-PWY`; HMP2 label: "CENTFERM-PWY: pyruvate fermentation to butanoate"; citations: louis2017, vital2014
  - `PWY-5676`; HMP2 label: "PWY-5676: acetyl-CoA fermentation to butanoate II"; citations: louis2017, vital2014
  - `P163-PWY`; HMP2 label: "P163-PWY: L-lysine fermentation to acetate and butanoate"; citations: louis2017, vital2014
  - `PWY-5677`; HMP2 label: "PWY-5677: succinate fermentation to butanoate"; citations: louis2017
  - `P108-PWY`; HMP2 label: "P108-PWY: pyruvate fermentation to propanoate I"; citations: louis2017
  - `PROPFERM-PWY`; HMP2 label: "PROPFERM-PWY: L-alanine fermentation to propanoate and acetate"; citations: louis2017
  - `PWY-5088`; HMP2 label: "PWY-5088: L-glutamate degradation VIII (to propanoate)"; citations: louis2017

#### `fguild_sulfur_h2s`: Sulfur-Compound Degradation to Sulfide (H2S)

- **Type:** functional
- **Aggregation:** log10 of the summed member relative abundances (`0-1` scale) plus `1e-6`
- **Members (1):**
  - `PWY-1541`; HMP2 label: "PWY-1541: superpathway of taurine degradation"; citations: laue2001, devkota2012, carbonero2012

#### `fguild_oxidative_stress`: Glutathione Metabolism (gamma-glutamyl cycle)

- **Type:** functional
- **Aggregation:** log10 of the summed member relative abundances (`0-1` scale) plus `1e-6`
- **Members (1):**
  - `PWY-4041`; HMP2 label: "PWY-4041: γ-glutamyl cycle"; citations: meister1974, smirnova2005, masip2006, geertsema2026

#### `fguild_mucin_hexuronide`: Mucin-Glycan & Hexuronide Degradation

- **Type:** functional
- **Aggregation:** log10 of the summed member relative abundances (`0-1` scale) plus `1e-6`
- **Members (6):**
  - `FUCCAT-PWY`; HMP2 label: "FUCCAT-PWY: fucose degradation"; citations: tailford2015, pacheco2012
  - `FUC-RHAMCAT-PWY`; HMP2 label: "FUC-RHAMCAT-PWY: superpathway of fucose and rhamnose degradation"; citations: tailford2015, ng2013
  - `P441-PWY`; HMP2 label: "P441-PWY: superpathway of N-acetylneuraminate degradation"; citations: tailford2015, ng2013
  - `GLCMANNANAUT-PWY`; HMP2 label: "GLCMANNANAUT-PWY: superpathway of N-acetylglucosamine, N-acetylmannosamine and N-acetylneuraminate degradation"; citations: tailford2015, ng2013
  - `GLUCUROCAT-PWY`; HMP2 label: "GLUCUROCAT-PWY: superpathway of β-D-glucuronide and D-glucuronate degradation"; citations: pellock2017
  - `GALACT-GLUCUROCAT-PWY`; HMP2 label: "GALACT-GLUCUROCAT-PWY: superpathway of hexuronide and hexuronate degradation"; citations: pellock2017

#### `fguild_lps_enterobacterial`: Lipid A / LPS & Enterobacterial Common Antigen Biosynthesis

- **Type:** functional
- **Aggregation:** log10 of the summed member relative abundances (`0-1` scale) plus `1e-6`
- **Members (4):**
  - `NAGLIPASYN-PWY`; HMP2 label: "NAGLIPASYN-PWY: lipid IVA biosynthesis"; citations: raetz2002, gevers2014_abs
  - `KDO-NAGLIPASYN-PWY`; HMP2 label: "KDO-NAGLIPASYN-PWY: superpathway of (Kdo)2-lipid A biosynthesis"; citations: raetz2002, gevers2014_abs
  - `LPSSYN-PWY`; HMP2 label: "LPSSYN-PWY: superpathway of lipopolysaccharide biosynthesis"; citations: raetz2002, gevers2014_abs
  - `ECASYN-PWY`; HMP2 label: "ECASYN-PWY: enterobacterial common antigen biosynthesis"; citations: rai2020, gevers2014_abs

#### Derived ratio: `guild_protective_vs_pathobiont_logratio`

- **Numerator:** `guild_scfa_butyrate` (summed member relative abundances `S_prot`).
- **Denominator:** `guild_pathobiont` (summed member relative abundances `S_path`).
- **Pseudocount:** `1e-5`.
- **Definition:** `log10((S_prot + 1e-5) / (S_path + 1e-5))`.

### 7.3 References

Pathway identity is taken from the HMP2 HUMAnN3 pathway label (quoted above), with the MetaCyc database (Caspi et al. 2020) as the reference, because MetaCyc pathway pages could not be fetched on 2026-11-23. Keys are listed alphabetically.

- `ahn2016`: Ahn S, Jin TE, Chang DH, Rhee MS, Kim HJ, Lee SJ, Park DS, Kim BC. (2016). Agathobaculum butyriciproducens gen. nov. sp. nov., a strict anaerobic, butyrate-producing gut bacterium isolated from human faeces and reclassification of Eubacterium desmolans as Agathobaculum desmolans comb. nov. *International journal of systematic and evolutionary microbiology*. https://pubmed.ncbi.nlm.nih.gov/27334534/
- `allenvercoe2012`: Allen-Vercoe E, Daigneault M, White A, Panaccione R, Duncan SH, Flint HJ, O'Neal L, Lawson PA. (2012). Anaerostipes hadrus comb. nov., a dominant species within the human colonic microbiota; reclassification of Eubacterium hadrum Moore et al. 1976. *Anaerobe*. https://pubmed.ncbi.nlm.nih.gov/22982042/
- `ananthakrishnan2010`: Ananthakrishnan AN, Issa M, Binion DG. (2010). Clostridium difficile and inflammatory bowel disease. *The Medical clinics of North America*. https://pubmed.ncbi.nlm.nih.gov/19944802/
- `atarashi2017`: Atarashi K, Suda W, Luo C, Kawaguchi T, Motoo I, Narushima S, Kiguchi Y, Yasuma K, Watanabe E, Tanoue T, Thaiss CA, Sato M, Toyooka K, Said HS, Yamagami H, Rice SA, Gevers D, Johnson RC, Segre JA, Chen K, Kolls JK, Elinav E, Morita H, Xavier RJ, Hattori M, Honda K. (2017). Ectopic colonization of oral bacteria in the intestine drives TH1 cell induction and inflammation. *Science (New York, N.Y.)*. https://pubmed.ncbi.nlm.nih.gov/29051379/
- `balish2002`: Balish E, Warner T. (2002). Enterococcus faecalis induces inflammatory bowel disease in interleukin-10 knockout mice. *The American journal of pathology*. https://pubmed.ncbi.nlm.nih.gov/12057927/
- `bui2015`: Bui TP, Ritari J, Boeren S, de Waard P, Plugge CM, de Vos WM. (2015). Production of butyrate from lysine and the Amadori product fructoselysine by a human gut commensal. *Nature communications*. https://pubmed.ncbi.nlm.nih.gov/26620920/
- `carbonero2012`: Carbonero F, Benefiel AC, Alizadeh-Ghamsari AH, Gaskins HR. (2012). Microbial pathways in colonic sulfur metabolism and links with health and disease. *Frontiers in physiology*. https://pubmed.ncbi.nlm.nih.gov/23226130/
- `caspi2020`: Caspi R, Billington R, Keseler IM, Kothari A, Krummenacker M, Midford PE, Ong WK, Paley S, Subhraveti P, Karp PD. (2020). The MetaCyc database of metabolic pathways and enzymes - a 2019 update. *Nucleic acids research*. https://pubmed.ncbi.nlm.nih.gov/31586394/
- `darfeuille2004`: Darfeuille-Michaud A, Boudeau J, Bulois P, Neut C, Glasser AL, Barnich N, Bringer MA, Swidsinski A, Beaugerie L, Colombel JF. (2004). High prevalence of adherent-invasive Escherichia coli associated with ileal mucosa in Crohn's disease. *Gastroenterology*. https://pubmed.ncbi.nlm.nih.gov/15300573/
- `devkota2012`: Devkota S, Wang Y, Musch MW, Leone V, Fehlner-Peach H, Nadimpalli A, Antonopoulos DA, Jabri B, Chang EB. (2012). Dietary-fat-induced taurocholic acid promotes pathobiont expansion and colitis in Il10-/- mice. *Nature*. https://pubmed.ncbi.nlm.nih.gov/22722865/
- `duncan2002_fprau`: Duncan SH, Hold GL, Harmsen HJM, Stewart CS, Flint HJ. (2002). Growth requirements and fermentation products of Fusobacterium prausnitzii, and a proposal to reclassify it as Faecalibacterium prausnitzii gen. nov., comb. nov. *International journal of systematic and evolutionary microbiology*. https://pubmed.ncbi.nlm.nih.gov/12508881/
- `duncan2002_rint`: Duncan SH, Hold GL, Barcenilla A, Stewart CS, Flint HJ. (2002). Roseburia intestinalis sp. nov., a novel saccharolytic, butyrate-producing bacterium from human faeces. *International journal of systematic and evolutionary microbiology*. https://pubmed.ncbi.nlm.nih.gov/12361264/
- `duncan2004_lactate`: Duncan SH, Louis P, Flint HJ. (2004). Lactate-utilizing bacteria, isolated from human feces, that produce butyrate as a major fermentation product. *Applied and environmental microbiology*. https://pubmed.ncbi.nlm.nih.gov/15466518/
- `eeckhaut2008`: Eeckhaut V, Van Immerseel F, Teirlynck E, Pasmans F, Fievez V, Snauwaert C, Haesebrouck F, Ducatelle R, Louis P, Vandamme P. (2008). Butyricicoccus pullicaecorum gen. nov., sp. nov., an anaerobic, butyrate-producing bacterium isolated from the caecal content of a broiler chicken. *International journal of systematic and evolutionary microbiology*. https://pubmed.ncbi.nlm.nih.gov/19060061/
- `eeckhaut2013`: Eeckhaut V, Machiels K, Perrier C, Romero C, Maes S, Flahou B, Steppe M, Haesebrouck F, Sas B, Ducatelle R, Vermeire S, Van Immerseel F. (2013). Butyricicoccus pullicaecorum in inflammatory bowel disease. *Gut*. https://pubmed.ncbi.nlm.nih.gov/23263527/
- `garrett2010`: Garrett WS, Gallini CA, Yatsunenko T, Michaud M, DuBois A, Delaney ML, Punit S, Karlsson M, Bry L, Glickman JN, Gordon JI, Onderdonk AB, Glimcher LH. (2010). Enterobacteriaceae act in concert with the gut microbiota to induce spontaneous and maternally transmitted colitis. *Cell host & microbe*. https://pubmed.ncbi.nlm.nih.gov/20833380/
- `geertsema2026`: Geertsema S, Holstein HJ, Bulthuis MLC, de Jong S, Reinders-Luinge M, Koerts-Steijn K, Muller Kobold AC, Faber KN, van Goor H, Dijkstra G, Bourgonje AR. (2026). Elevated serum glutathione reflects endoscopic disease activity in inflammatory bowel disease. *Free radical biology & medicine*. https://pubmed.ncbi.nlm.nih.gov/41317929/
- `gevers2014`: Gevers D, Kugathasan S, Denson LA, Vázquez-Baeza Y, Van Treuren W, Ren B, Schwager E, Knights D, Song SJ, Yassour M, Morgan XC, Kostic AD, Luo C, González A, McDonald D, Haberman Y, Walters T, Baker S, Rosh J, Stephens M, Heyman M, Markowitz J, Baldassano R, Griffiths A, Sylvester F, Mack D, Kim S, Crandall W, Hyams J, Huttenhower C, Knight R, Xavier RJ. (2014). The treatment-naive microbiome in new-onset Crohn's disease. *Cell host & microbe*. https://pubmed.ncbi.nlm.nih.gov/24629344/
- `gevers2014_abs`: Gevers D, Kugathasan S, Denson LA, Vázquez-Baeza Y, Van Treuren W, Ren B, Schwager E, Knights D, Song SJ, Yassour M, Morgan XC, Kostic AD, Luo C, González A, McDonald D, Haberman Y, Walters T, Baker S, Rosh J, Stephens M, Heyman M, Markowitz J, Baldassano R, Griffiths A, Sylvester F, Mack D, Kim S, Crandall W, Hyams J, Huttenhower C, Knight R, Xavier RJ. (2014). The treatment-naive microbiome in new-onset Crohn's disease. *Cell host & microbe*. https://pubmed.ncbi.nlm.nih.gov/24629344/
- `henke2019`: Henke MT, Kenny DJ, Cassilly CD, Vlamakis H, Xavier RJ, Clardy J. (2019). Ruminococcus gnavus, a member of the human gut microbiome associated with Crohn's disease, produces an inflammatory polysaccharide. *Proceedings of the National Academy of Sciences of the United States of America*. https://pubmed.ncbi.nlm.nih.gov/31182571/
- `jiang2025`: Jiang Z, Li P, Qiu K, Liao Y, Chen X, Xuan J, Wang F, Ma H, Wang Y, Zhu M. (2025). <i>Proteus mirabilis</i> exacerbates ulcerative colitis by inhibiting mucin production. *Frontiers in microbiology*. https://pubmed.ncbi.nlm.nih.gov/40201443/
- `kort2021`: Kort R, Schlösser J, Vazquez AR, Atukunda P, Muhoozi GKM, Wacoo AP, Sybesma WFH, Westerberg AC, Iversen PO, Schoen ED. (2021). Model Selection Reveals the Butyrate-Producing Gut Bacterium Coprococcus eutactus as Predictor for Language Development in 3-Year-Old Rural Ugandan Children. *Frontiers in microbiology*. https://pubmed.ncbi.nlm.nih.gov/34149673/
- `laue2001`: Laue H, Friedrich M, Ruff J, Cook AM. (2001). Dissimilatory sulfite reductase (desulfoviridin) of the taurine-degrading, non-sulfate-reducing bacterium Bilophila wadsworthia RZATAU contains a fused DsrB-DsrD subunit. *Journal of bacteriology*. https://pubmed.ncbi.nlm.nih.gov/11160104/
- `lawson2004`: Lawson PA, Song Y, Liu C, Molitoris DR, Vaisanen ML, Collins MD, Finegold SM. (2004). Anaerotruncus colihominis gen. nov., sp. nov., from human faeces. *International journal of systematic and evolutionary microbiology*. https://pubmed.ncbi.nlm.nih.gov/15023953/
- `lloydprice2019`: Lloyd-Price J, Arze C, Ananthakrishnan AN, Schirmer M, Avila-Pacheco J, Poon TW, Andrews E, Ajami NJ, Bonham KS, Brislawn CJ, Casero D, Courtney H, Gonzalez A, Graeber TG, Hall AB, Lake K, Landers CJ, Mallick H, Plichta DR, Prasad M, Rahnavard G, Sauk J, Shungin D, Vázquez-Baeza Y, White RA, IBDMDB Investigators, Braun J, Denson LA, Jansson JK, Knight R, Kugathasan S, McGovern DPB, Petrosino JF, Stappenbeck TS, Winter HS, Clish CB, Franzosa EA, Vlamakis H, Xavier RJ, Huttenhower C. (2019). Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases. *Nature*. https://pubmed.ncbi.nlm.nih.gov/31142855/
- `loubinoux2002`: Loubinoux J, Bronowicki JP, Pereira IA, Mougenel JL, Faou AE. (2002). Sulfate-reducing bacteria in human feces and their association with inflammatory bowel diseases. *FEMS microbiology ecology*. https://pubmed.ncbi.nlm.nih.gov/19709217/
- `louis2010`: Louis P, Young P, Holtrop G, Flint HJ. (2010). Diversity of human colonic butyrate-producing bacteria revealed by analysis of the butyryl-CoA:acetate CoA-transferase gene. *Environmental microbiology*. https://pubmed.ncbi.nlm.nih.gov/19807780/
- `louis2017`: Louis P, Flint HJ. (2017). Formation of propionate and butyrate by the human colonic microbiota. *Environmental microbiology*. https://pubmed.ncbi.nlm.nih.gov/27928878/
- `masip2006`: Masip L, Veeravalli K, Georgiou G. (2006). The many faces of glutathione in bacteria. *Antioxidants & redox signaling*. https://pubmed.ncbi.nlm.nih.gov/16771667/
- `meister1974`: Meister A. (1974). Glutathione, metabolism and function via the gamma-glutamyl cycle. *Life sciences*. https://pubmed.ncbi.nlm.nih.gov/4620960/
- `munte2025`: Münte E, Viebahn G, Khurana A, Fujiki J, Nakamura T, Lang S, Demir M, Schnabl B, Hartmann P. (2025). <i>Faecalibacterium prausnitzii</i> Is Associated with Disease Severity in MASLD but Its Supplementation Does Not Improve Diet-Induced Steatohepatitis in Mice. *Microorganisms*. https://pubmed.ncbi.nlm.nih.gov/40142567/
- `naghibi2026`: Naghibi M, Climent Sanz E, Rodenes-Gavidia A, Illescas-Armijo V, Jouve A, Vijayakumar V, Lamelas A, Martinez-Blanch JF, Theodoridou M, Tselou P, Day R. (2026). Effects of a multistrain probiotic formulation on immune response and microbiome modulation following influenza vaccination in adults: a randomised, triple-blind, placebo-controlled trial. *Frontiers in immunology*. https://pubmed.ncbi.nlm.nih.gov/43041926/
- `ng2013`: Ng KM, Ferreyra JA, Higginbottom SK, Lynch JB, Kashyap PC, Gopinath S, Naidu N, Choudhury B, Weimer BC, Monack DM, Sonnenburg JL. (2013). Microbiota-liberated host sugars facilitate post-antibiotic expansion of enteric pathogens. *Nature*. https://pubmed.ncbi.nlm.nih.gov/23995682/
- `notting2023`: Notting F, Pirovano W, Sybesma W, Kort R. (2023). The butyrate-producing and spore-forming bacterial genus Coprococcus as a potential biomarker for neurological disorders. *Gut microbiome (Cambridge, England)*. https://pubmed.ncbi.nlm.nih.gov/39295905/
- `pacheco2012`: Pacheco AR, Curtis MM, Ritchie JM, Munera D, Waldor MK, Moreira CG, Sperandio V. (2012). Fucose sensing regulates bacterial intestinal colonization. *Nature*. https://pubmed.ncbi.nlm.nih.gov/23160491/
- `pellock2017`: Pellock SJ, Redinbo MR. (2017). Glucuronides in the gut: Sugar-driven symbioses between microbe and host. *The Journal of biological chemistry*. https://pubmed.ncbi.nlm.nih.gov/28389557/
- `raetz2002`: Raetz CR, Whitfield C. (2002). Lipopolysaccharide endotoxins. *Annual review of biochemistry*. https://pubmed.ncbi.nlm.nih.gov/12045108/
- `rai2020`: Rai AK, Mitchell AM. (2020). Enterobacterial Common Antigen: Synthesis and Function of an Enigmatic Molecule. *mBio*. https://pubmed.ncbi.nlm.nih.gov/32788387/
- `rowan2010`: Rowan F, Docherty NG, Murphy M, Murphy B, Calvin Coffey J, O'Connell PR. (2010). Desulfovibrio bacterial species are increased in ulcerative colitis. *Diseases of the colon and rectum*. https://pubmed.ncbi.nlm.nih.gov/20940602/
- `sabater2026`: Sabater C, Vázquez X, Duncan SH. (2026). The role of lactate metabolism in shaping intestinal microbiota and health. *AIMS microbiology*. https://pubmed.ncbi.nlm.nih.gov/42859530/
- `schwiertz2002`: Schwiertz A, Hold GL, Duncan SH, Gruhl B, Collins MD, Lawson PA, Flint HJ, Blaut M. (2002). Anaerostipes caccae gen. nov., sp. nov., a new saccharolytic, acetate-utilising, butyrate-producing bacterium from human faeces. *Systematic and applied microbiology*. https://pubmed.ncbi.nlm.nih.gov/12086188/
- `she2026`: She M, Dai X, Wang X, Wang Z, Zhang J, Shi Z, Peng Y, Li X, Chen T, Tang X. (2026). Modified gegen qinlian decoction ameliorates <i>Veillonella parvula</i>-exacerbated ulcerative colitis via restoration of intestinal mucosal barrier function. *Frontiers in pharmacology*. https://pubmed.ncbi.nlm.nih.gov/42093894/
- `smirnova2005`: Smirnova GV, Oktyabrsky ON. (2005). Glutathione in bacteria. *Biochemistry. Biokhimiia*. https://pubmed.ncbi.nlm.nih.gov/16336178/
- `strauss2011`: Strauss J, Kaplan GG, Beck PL, Rioux K, Panaccione R, Devinney R, Lynch T, Allen-Vercoe E. (2011). Invasive potential of gut mucosa-derived Fusobacterium nucleatum positively correlates with IBD status of the host. *Inflammatory bowel diseases*. https://pubmed.ncbi.nlm.nih.gov/21830275/
- `tailford2015`: Tailford LE, Crost EH, Kavanaugh D, Juge N. (2015). Mucin glycan foraging in the human gut microbiome. *Frontiers in genetics*. https://pubmed.ncbi.nlm.nih.gov/25852737/
- `vital2014`: Vital M, Howe AC, Tiedje JM. (2014). Revealing the bacterial butyrate synthesis pathways by analyzing (meta)genomic data. *mBio*. https://pubmed.ncbi.nlm.nih.gov/24757212/
- `zhang2014`: Zhang L, Lee H, Grimm MC, Riordan SM, Day AS, Lemberg DA. (2014). Campylobacter concisus and inflammatory bowel disease. *World journal of gastroenterology*. https://pubmed.ncbi.nlm.nih.gov/24574800/

### 7.4 Curation notes (owner decisions at Gate 1)

- **G-1. Single-member guilds. [Owner decision, Gate 1, 2026-11-23]** `fguild_oxidative_stress` has only `PWY-4041` (γ-glutamyl cycle): none of the four IDs listed in the plan (`GLUTATHIONESYN-PWY`, `PWY-4081`, `DETOX1-PWY`, `DETOX1-PWY-1`) exists in HMP2, and no superoxide dismutase, catalase or thioredoxin pathway is in the table. `fguild_sulfur_h2s` has only `PWY-1541` (superpathway of taurine degradation), which is nonzero in `33` of `1,638` samples and therefore falls below the `10%` retention rule. **Outcome: approved as the default.** Both guilds are kept as defined; each is subject to the same `>= 10%` prevalence retention rule as every feature, so the sulfur guild is subject to the `10%` retention rule and is reported as "insufficient prevalence".
- **G-2. Nested superpathways. [Owner decision, Gate 1, 2026-11-23]** `LPSSYN-PWY` contains `NAGLIPASYN-PWY` and `KDO-NAGLIPASYN-PWY`; `FUC-RHAMCAT-PWY` contains `FUCCAT-PWY`; `GLCMANNANAUT-PWY` contains `P441-PWY` (nesting from MetaCyc pathway structure; the pages were not fetched). Summing nested pathways double-weights shared reactions. **Outcome: approved as the default.** All members are kept (log of the sum); the double-weighting is disclosed as a limitation.
- **G-3. Citation coverage. [Owner decision, Gate 1, 2026-11-23]** One focused species-level citation search was run before freezing. **Outcome:** `Coprococcus_comes`, `Coprococcus_catus` and `Roseburia_inulinivorans` were added to `guild_scfa_butyrate`. `Eubacterium_ventriosum`, `Eubacterium_eligens` and `Enterobacter` species remain out (no species-level source found). Five `Citrobacter` species were rejected under the evidence-independence rule of section 7.1 (their only source analysed HMP2 data).

---

## 8. Test-set rule and Phase 6 locked scoring rule

### 8.1 Test-set rule

- The test set is opened **once** for primary evaluation, after the Phase 6 freeze.
- Every model, threshold and calibration is fixed before opening.
- Results are reported whatever they show.
- Any re-run after opening (for example if a bug is uncovered post-freeze) is labelled `post hoc`; both the frozen and the corrected results are reported.
- If test results disagree with development cross-validation, report both; the test result is primary for generalisation, and with `13` to `18` test participants its CIs are stated to be wide.

### 8.2 Locked scoring rule

- **Locked comparator suite:** `Persistence`, `LAD AR(1)`, `LAD AR(1)+horizon`, clean `M1`, the selected final model, and the best microbiome arm if it differs from the final model.
- **Refit:** each suite member is refitted once on the full development set (`N = 56` for the primary IBD analysis; a separate full refit on `N = 75` for the all-participant sensitivity) and scores the untouched test partition (`N = 13` IBD primary; `N = 18` all-participant).
- **Conformal pairing:** the final model is paired with the leak-free development-OOF conformal quantiles (`q_u0`, `q_u2`), `σ_floor`, the development-fitted `σ̂_dev`, the `τ`-grid and the development-OOF Platt calibrators of section 6.3, stored under separate `primary_ibd` and `sensitivity_all` blocks of one frozen record.
- **Order of evaluation:** `primary_ibd` first (`13` participants, `55` pairs), including the one-shot C2 sign-concordance and effect-size-correlation check (section 5.2, item 5); then `sensitivity_all` (`18` participants, `74` pairs).
- **Reporting:** every pre-specified metric is reported under the `<10` stratum rule; the frozen record, commit hash and date are logged.
- **Freeze condition:** no analysis code, configuration, environment lock file or frozen record changes after the freeze.

---

## 9. Decision rules, contingencies and power statement

### 9.1 Decision rules and contingencies (plan section 9.1, updated by P-1)

- **Test results disagree with development CV:** report both. The test result is primary for generalisation; with `13` to `18` participants, state that CIs are wide.
- **New-flare events too few for stable AUROC:** report counts, sensitivity and specificity at the pre-set `20%` risk threshold, and CIs subject to the `<10` stratum rule. Make no model-comparison claim.
- **Primary CLR LME and robustness checks disagree on a hit:** report the hit as method-sensitive; call it robust only if supported across the primary model and the sensitivity checks.
- **`σ̂` does not rank error (`Spearman < 0.2` on development):** drop `U2` as a contribution and report `U0` as the method; drop width-based `U3` abstention (constant `U0` width across visits) as non-informative.
- **FC assay has an upper quantification limit near `500 µg/g`:** originally a censored-outcome sensitivity (such as Tobit regression) with notes on C2 attenuated high-FC slopes, C3 interval truncation and RQ1d near `500`. **Updated by P-1:** this contingency is closed as not triggered (maximum observed `493.7 µg/g`, no pile-up, nominal upper limit `1000 µg/g` per a secondary source). The state of the assay limits (kit documented; limits not verified from the manufacturer) is stated in the methods. The replacement pre-specified sensitivity is the lower-limit rule of P-1.
- **A new bug is found after the freeze:** fix it, re-run, and report both the frozen and corrected test results, labelled `post hoc` (section 8.1).
- **Microbiome shows value for new flares:** report as a secondary finding that needs external replication; do not promote it to a primary claim.

### 9.2 Power statement (plan section 9.3)

- The development set has `56` IBD participants and the test set `13`. Test-set comparisons are underpowered. The paper therefore (a) reports the minimum detectable effect (MDE) for `N = 13` test comparisons, (b) claims replication on the test set only as same-direction agreement of point estimates, and (c) relies on sign concordance and effect-size correlation rather than standalone test-set FDR for C2 replication. The MDE method (frozen): for each confirmatory contrast, `MDE_test = (z_0.975 + z_0.80) × SE_dev × sqrt(G_dev / G_test)`, where `SE_dev` is the standard deviation of the `B = 2,000` development participant-bootstrap `ΔMAE` values, `G_dev = 56` and `G_test = 13` (all-participant sensitivity: `75` and `18`). It is computed and recorded in the frozen record before the test set is opened, reported for context, and never used as a pass criterion.

---

## 10. Deviations from Protocol v1.1

### 10.1 Appendix B items 1 to 9 of the plan

1. **IBD-only primary.** v1.1 section 4.2 required confirmed CD or UC, but nonIBD participants were included in C1 to C3. **Correction:** IBD-only primary (`56` development, `13` test); nonIBD participants appear only in the all-participant sensitivity and in the supplement.
2. **Horizon windows dropped.** The co-primary horizon windows of v1.1 section 4.1 (`30-90` days, `545` pairs; `14-56` days, `415` pairs) were never modelled and are formally dropped. RQ1c stratifies error by horizon (`<= 35`, `36-70`, `> 70` days) and `LAD AR(1)+horizon` is a comparator.
3. **`<= 14`-day matching sensitivity dropped.** The `611`-pair causal prior or same-day matching sensitivity of v1.1 section 4.3 was never modelled and is formally dropped. Same-collection (`0d`) matching preserves concurrent biological coupling between stool metagenomics and FC.
4. **Medication-change sensitivity (`P1-09`).** It was marked "Done" in the tracker but was not run. **Correction:** re-opened conditionally on the Phase 0 audit; the audit found the trigger met (`57` of `286` IBD development pairs). Disposition and procedure: P-4 (section 11).
5. **C2 resampling and `SHAP`.** The v1.1 `100`-resample cluster bootstrap and `SHAP` analysis were not done. **Correction:** replace the cluster bootstrap with `50` complementary participant-split pairs (`100` half-samples) (section 5.2, item 4), and formally drop `SHAP`.
6. **Post-hoc adoption disclosed.** The C1 `Δy` reformulation (`ADR-011`) and the subtype analyses (`ADR-014`) were adopted after results were seen. Both are disclosed as post hoc relative to v1.1. The `Δy` target mode is now pre-specified for the re-analysis; subtype analyses are RQ1c strata and the C2 supplement.
7. **`v2` sensitivity dropped.** The `MetaPhlAn2`/`HUMAnN2` sensitivity check (`P2-05`) is formally dropped; `v3` profiles supersede `v2` across C1 to C3.
8. **Removed or deferred.** Cross-omic attention, C4 and `level`-mode `ElasticNet` re-runs are removed from scope. `IBSEN III` external validation (v1.1 section 9.2) and `MTX` metatranscriptomics sensitivity (v1.1 section 6.2) are deferred to future work. The conformal procedure is accurately renamed participant-grouped OOF cross-conformal with `1/m_p` weighting.
9. **Additions before the freeze.** `LAD AR(1)`, `LAD AR(1)+horizon`, the clinical endpoints RQ1b and RQ1d, `GEE` for RQ2c, and a pre-registered one-shot C2 directional replication check on the `13` IBD test participants are added before the Amendment freeze and before any test-set use.

### 10.2 Further changes found between v1.1 sections 4 to 7 and this Amendment

- **Test-set size and role.** v1.1 section 4.4 and 7.2 used `18` test participants; the primary test analysis is now the `13` IBD participants, with `18` as sensitivity.
- **Model arms and baselines (v1.1 sections 4.6 and 5.3).** v1.1 `B3` (taxonomy only), `B4` (function only), `B5`/`B6`/`B7` labelling and `M0` as an arm are replaced by `B0`, `Persistence`, the `AR(1)` baselines, and arms `M1`, `M1+seq`, `M1_traj`, `M2` to `M5`. `M1` is redefined to exclude sequencing-QC features. `M1`/`M2`/`M3`/`M4` no longer attend over visit history; trajectory features appear in `M1_traj` and `M5` only. v1.1 `M1` listed "medications"; only dated `Antibiotics` and `Immunosuppressants` are available (section 11).
- **Model families (v1.1 section 4.6).** v1.1 evaluated `ElasticNet`, `RandomForest`, `HGB` and `MicroTrace-Attn` as four co-equal families. Now: four primary tabular families (`ElasticNet`, `QuantileRegressor(0.5)`, `HGB-L2`, `HGB-L1`) with nested family selection; `RandomForest` and `MicroTrace-Attn` are secondary and descriptive only. The v1.1 statement that `MicroTrace-Attn` "cannot underperform the persistence baseline" is not retained as a claim.
- **Primary comparison (v1.1 sections 5.1 and 5.6).** v1.1 required `M2`/`M3`/`M4` to be compared with `M1` on the untouched test participants. Now: development Holm-corrected confirmatory family plus same-sign test replication (section 4.9).
- **Added metrics.** Pooled OOF primary and `1/m_p` sensitivity; µg/g errors; three-class agreement; decision curves; Platt-calibrated probabilities; change classes. v1.1 section 4.7's Spearman correlation is not a pre-specified C1 metric in this Amendment (it may be reported descriptively).
- **Sensitivity analyses (v1.1 section 5.5).** "Fit subtype-specific models only if participant counts are adequate" is replaced by RQ1c subtype strata; no subtype-specific models. "Compare strict and relaxed matching windows" and "compare short and longer horizons" are replaced as in items 2 and 3 above.
- **C2 design (v1.1 sections 6.1 to 6.5).** v1.1 ran LME on both current and future FC, plus predictive-contribution and cross-omic-attention experiments and five-fold `>= 80%` stability selection. Now: RQ2a within/between REML on current FC (primary); future-FC association becomes exploratory RQ2c using `GEE`; stability is half-sample selection frequency; v1.1 guild definitions (species lists in section 6.1) are replaced by the frozen allowlist; guild text matching is replaced by exact tokens. C2 inference is Wald-`t` with `df = G - p_between` rather than a profile-ML asymptotic `z`.
- **C2 covariates.** Site and read depth are added to the model; the within/between decomposition is added; missing covariates are never silently set to zero.
- **C3 (v1.1 sections 7.1 to 7.4).** v1.1 `U0` (point regression), `U1` (quantile interval), `U2` (`CV+` locally weighted), `U3` (conformal plus abstention) are redefined: `U0` homoscedastic conformal, `U1` diagnostic quantile regression, `U2` locally weighted OOF cross-conformal, `U3` abstention. The `σ̂` scaler is a grouped `Ridge` model on `log1p(|e|)` (not ensemble spread or quantile width); `τ` comes from training-fold width quantiles. Calibration and intervals are evaluated on development OOF residuals and then on the locked IBD test set, not on `18` test participants only. Coverage is participant-weighted.
- **C3 wraps the final C1 model only,** not every arm.
- **Test-set evaluation.** v1.1's "evaluated alongside participant-cluster quantiles on the `18` untouched test participants" is replaced by the locked full-development-refit rule of section 8.
- **v1.1 section 4.5 retained.** Training-only fitting of all preprocessing and the causality rule stand unchanged.

---

## 11. Phase 0 audit dispositions and orchestrator proposals

### 11.1 Phase 0 audit dispositions (plan section 5.7, `key_facts.md` section 9)

- **FC assay (kit, units, limits):** kit documented; units and limits not documented in any reachable source; maximum `493.7 µg/g`; no evidence of upper censoring. Disposition: P-1 below.
- **Medication availability:** `Prednisone`, `Remicade (Infliximab)`, `Humira (Adalimumab)` and all `5-ASA`/mesalamine fields are non-null on exactly `505` undated rows (`serology` `210`, `methylome` `209`, `host_genome` `86`), with `0` on metagenomics rows and `0` with `date_of_receipt`. They cannot show transitions and **are not used as covariates**. The only dated medication fields are `Antibiotics` and `Immunosuppressants (e.g. oral corticosteroids)` (Yes/No on all `5,533` rows) and the visit item "In the past 2 weeks, have you received any of the following medications" (`4,180` rows; not used: it is a non-specific "any of the following medications" question and is not in the covariate lists). Biologics, `Prednisone` and `5-ASA` are therefore unavailable as dated covariates; this is stated as a limitation.
- **`P1-09` transition audit:** triggered. See P-4.
- **Schema keys:** see P-6.
- **nonIBD counts reconciled (`A2-F10`):** `24` nonIBD participants and `104` consecutive pairs in the full cohort, of whom `19` participants and `85` pairs are in the development partition and `5` participants are in test. The counts used in this Amendment are consistent with these.
- **Findings registered to Amendment 1 in plan Appendix A:** `A1-F13` informative testing (`1/m_p` sensitivity, section 4.1, and P-5(b)); `A1-F14` site and leave-one-site-out (site covariate in `M1` and RQ2a; P-5(a)); `A1-F16` multiplicity and post-hoc subtype analyses (P-5(c) and section 5.5); `A1-F11` and CQR (P-5(e)); `A2-F2` censoring (P-1); `A2-F5` engineered and eukaryotic pathways (P-2); `A2-F9` extra covariates (P-3); `A2-F11` guild mis-assignment (section 7); `A2-F12` clinical cutoffs (P-5(d)); `A1-F22` undisclosed deviations (section 10).

### 11.2 Orchestrator proposals

Each of P-1 to P-6 is tagged **[Approved by owner, Gate 1, 2026-11-23]**.

- **P-1. FC quantification limits (ledger I-004). [Approved by owner, Gate 1, 2026-11-23]**
  - The kit is the QUANTA Lite Calprotectin ELISA (Inova `704770`; Lloyd-Price 2019). Its nominal range per a secondary source is `15.6-1000 µg/g`; the manufacturer's instructions were not retrieved. The source of the `15.6` value is disclosed as secondary.
  - Observed maximum `493.7 µg/g` with no pile-up: no upper-censoring analysis. The section 9.1 upper-limit contingency is closed as not triggered.
  - `90` of `529` non-test FC events are `<= 15 µg/g`, below the nominal lower limit. Primary analyses use FC as reported.
  - **Pre-specified sensitivity:** set all FC values `< 15.6 µg/g` to `15.6 µg/g` (index FC, next-visit FC and same-visit FC) and repeat (a) the C1 primary confirmatory contrasts and (b) RQ2a. Report both the primary and the sensitivity results.
- **P-2. Non-bacterial pathway annotation (ledger I-005). [Approved by owner, Gate 1, 2026-11-23]**
  - RQ2a tests all retained unstratified pathways, with no data-driven pre-filter, so the BH family is fixed before results.
  - Before any C2 result is computed (Phase 2), each pathway is labelled from its MetaCyc expected taxonomic range as bacterial or non-bacterial-or-engineered. FDR hits labelled non-bacterial-or-engineered are reported with that flag and are not interpreted as gut-bacterial biology (for example `PWY-7392`, `CALVIN-PWY`, `PWY-5723`, `PWY-1042`, `PWY4FS-7`, `COA-PWY-1` named in `A2-F5`).
- **P-3. Montreal location (ledger I-006). [Approved by owner, Gate 1, 2026-11-23]**
  - `baseline_montreal_location` is available for `30` of `34` CD development participants and `0` of `22` UC participants (no UC extent field with usable coverage).
  - It is time-invariant, so it cannot confound C2 within-participant effects.
  - It is added as a descriptive RQ1c error stratum for CD only: ileal-only (`L1`, `L1+L4`) versus colonic-involving (`L2`, `L3` and their `+L4` forms); missing reported.
  - It is **not** added to the `M1` feature set; arm definitions stay as in section 4.3.
  - BMI, NSAID use and disease extent are sparse undated non-MGX fields: unavailable, stated as a limitation.
- **P-4. `P1-09` medication change (ledger I-009). [Approved by owner, Gate 1, 2026-11-23]**
  - **Triggered:** `57` of `286` IBD development pairs (`26` antibiotics and `33` immunosuppressant status changes, overlap `2`) change visit-level medication status between the index and next visit.
  - **Pre-specified sensitivity:** re-score the C1 primary confirmatory contrasts on the `229` pairs without a status change, using the same OOF predictions (no refit) and the same bootstrap.
  - Detailed drug histories (`Prednisone`, biologics, `5-ASA`) are recorded only on undated rows and are not used; stated as a limitation. The changes are visit-level Yes/No flag changes, not documented start or stop dates.
- **P-5. Unplanned audit items (ledger I-007). [Approved by owner, Gate 1, 2026-11-23]**
  - **(a) Leave-one-site-out C1 sensitivity: not added**, a deviation from the audit's suggestion. RQ1c site strata and C2 site adjustment cover site effects.
  - **(b) Informative FC testing:** add a descriptive missingness analysis to the reporting (FC-testing share versus participant mean FC; testing rate over follow-up). The `1/m_p` estimand is the pre-specified sensitivity. Inverse-probability-of-testing weighting is not done.
  - **(c) Multiplicity:** BH within each pre-specified C2 family (guild, species, pathway) for RQ2a, and separately for RQ2c terms; supplementary nonIBD and subtype analyses carry no FDR-based claims; no global FDR across families.
  - **(d) Clinical cutoffs:** `50` and `250 µg/g` are primary; `150 µg/g` is added as a secondary descriptive cutoff for the RQ3a cutoff-spanning share and the three-class agreement table (form: the share of intervals that contain `150 µg/g`, and a four-class descriptive agreement table with boundaries at `50`, `150` and `250 µg/g`).
  - **(e) CQR and all-arm C3 reporting: not done** (plan section 5.8 rationale: about `11` tail samples per fold for `5th`/`95th` quantile estimation on about `228` training pairs, and overlap of three-class sets with RQ3a and RQ3b). C3 wraps the final C1 model only, plus persistence as reference.
- **P-6. Schema keys (ledger I-002). [Approved by owner, Gate 1, 2026-11-23]**
  - The three medication keys reported "absent" in v1.1-era audits are name mismatches with real columns (`Cimzia (Certlizumab)`, `Azathioprine (Imuran, Azasan)`, `Mercaptopurine (Purinethol, 6MP)`, each non-null on `505` rows). They hold undated history only and are not used as covariates.
  - Scientific consequence: these drugs are unavailable as dated covariates. (The implementation fix happens in Phase 2.)

---

## 12. Clarifications of the plan (approved at Gate 1)

Items below were contradictions or gaps found in the sources while drafting. Each keeps its question text and carries the orchestrator's resolution, which the body sections above already state directly.

- **O-1. Development criterion for the confirmatory family (contradiction in plan section 4.2).** The conclusion rule says a microbiome arm must beat `M1` "with the 95% CI of the dev-CV MAE difference excluding zero". The confirmatory-family paragraph and `ADR-016` say the dev-stage criterion is "Holm-adjusted `p < 0.05` with unadjusted 95% CIs reported". These can disagree (a CI that excludes zero need not survive Holm). **Provisional reading in this draft:** for the six family contrasts the operative criterion is Holm-adjusted `p < 0.05` (section 4.9); for non-family secondary comparisons, the unadjusted CI. Confirmation requested of the owner, or to require both conditions. Related: `ΔMAE` is defined here as reference minus candidate, and the conclusion rule requires the candidate to be the better model; the plan does not state a sign convention.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** The development criterion for the six family contrasts is Holm-adjusted `p < 0.05`. With the stated percentile-bootstrap `p` definition, an unadjusted `p < 0.05` holds exactly when the 95% percentile CI excludes zero, so the Holm criterion implies the conclusion rule's CI condition; the two plan texts are consistent and Holm is the operative (stricter) rule. Sign convention kept: reference minus candidate.
- **O-2. Comparisons listed but not placed in a family.** Plan section 4.2 lists `M5` vs `M4` and the final model vs `LAD AR(1)`/`LAD AR(1)+horizon` as pre-specified comparisons, and lists `M1+seq` vs `M1` and the final model vs baselines as secondary and unadjusted. It does not place `M5` vs `M4` in either confirmatory family or state its status; `M1_traj` vs `M1` and any comparison with `Persistence` are not listed at all. **Provisional reading:** `M5` vs `M4` is secondary and unadjusted; `M1_traj` vs `M1` and persistence comparisons are descriptive. Confirmation requested of the owner.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted: `M5` vs `M4` is secondary and unadjusted; `M1_traj` vs `M1` and persistence comparisons are descriptive.
- **O-3. Weighted conformal quantile definition.** The plan names the participant-cluster `1/m_p`-weighted conformal quantile but does not define it in words. The definition used by the existing implementation (read for this Amendment) is: give each of `G` participants total weight `1/G` split equally over that participant's scores; sort scores ascending; target level `min(1, 1 - α + 1/(G + 1))`; take the smallest score whose cumulative weight reaches the target (the largest score if none does). Confirmation requested of the owner that this definition is the frozen one. The `τ`-grid and fold-`τ` quantiles use left-continuous weighted empirical quantiles with no `+1` bump, as stated in the plan.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted as the frozen definition; it is stated in section 6.2 (`U0`).
- **O-4. IBD-only fold structure.** The plan keeps "the frozen `5` participant-grouped development folds" and gives per-fold new-flare counts for IBD (`5`, `2`, `3`, `5`, `8`), implying the five folds restricted to the `56` IBD participants (diagnosis-stratified fold sizes are therefore not exactly `15`). The plan does not state this explicitly or give the IBD-only fold sizes. Confirmation requested of the owner the reading.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Confirmed. IBD-only primary uses the frozen fold assignment restricted to the `56` IBD participants; fold sizes are in section 2.4.
- **O-5. RQ2a feature retention and primary zero handling.** The plan states the `>= 10%` prevalence filter for C1 CLR features and for RQ2b, but not explicitly for RQ2a features on the IBD-only development set; and it lists four zero-handling variants as robustness checks without naming which is primary. **Provisional reading:** RQ2a retains features present in `>= 10%` of IBD development visits and uses the half-minimum-positive pseudocount as primary (the v1.1 pipeline convention); the other three variants are the robustness sweep. Confirmation requested of the owner.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted: RQ2a retains species and pathways nonzero in at least `10%` of the `317` IBD development current-FC visits; primary zero handling is the half-minimum-positive pseudocount followed by CLR; the other three variants are the robustness sweep (section 5.1).
- **O-6. Form of the `150 µg/g` addition (P-5(d)).** The proposal adds `150 µg/g` as a descriptive cutoff for the cutoff-spanning share and the three-class agreement table but does not state the exact table. **Provisional reading:** report the share of intervals that contain `150 µg/g` and a four-class descriptive agreement table with boundaries at `50`, `150`, `250 µg/g`. Confirmation requested of the owner.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted: share of intervals containing `150 µg/g` plus a four-class descriptive agreement table with boundaries at `50`, `150`, `250 µg/g` (section 11.2, P-5(d)).
- **O-7. MDE computation (plan section 9.3).** The plan requires the MDE for `N = 13` test comparisons but gives no method or number. The method must be fixed before Phase 6.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** MDE method frozen in section 9.2 (formula using the development bootstrap SD, `G_dev = 56`, `G_test = 13`); recorded before the test set is opened and never a pass criterion.
- **O-8. No pass or fail criteria for C3.** The plan defines RQ3a and RQ3c metrics but no criterion for "achieves participant-weighted marginal 90% coverage", for "informative at the cutoffs", or for abstention "reducing error". This draft treats RQ3a to RQ3c as descriptive with participant-bootstrap CIs. Decision requested of the owner whether a pass criterion is wanted.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted: RQ3a to RQ3c are descriptive with participant-bootstrap CIs; no pass criterion. RQ3a reports descriptively whether the 95% CI of participant-weighted coverage contains `0.90` (section 6.5).
- **O-9. Derived-ratio formula.** The plan specifies only a pseudocount of `1e-5` for the protective-to-pathobiont log-ratio guild, with no formula or log base. The block in section 7.2 must state it; the T-1.1 allowlist was not available when this draft was written.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Ratio is `log10((S_prot + 1e-5) / (S_path + 1e-5))` with `S_prot` and `S_path` the summed member relative abundances of the SCFA/butyrate-producer and pathobiont guilds (section 7.1).
- **O-10. Optional dated medication item.** The dated item "In the past 2 weeks, have you received any of the following medications" (`4,180` rows) was noted in the Phase 0 audit as usable "if wanted". It is not in the plan's `M1` or RQ2a covariate lists, so it is not used. Decision requested of the owner whether to add it.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Not added: the item is a non-specific "any of the following medications" question and is not in the plan's covariate lists.
- **O-11. RQ2c covariate set.** The plan gives `Δy ~ feature_t + y_index + log1p(elapsed_days) + diagnosis + covariates` without naming the covariates. **Provisional reading:** the index-visit values of the RQ2a time-varying covariates (uncentered), age at consent, sex and site.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted (section 5.4).
- **O-12. "Stable" threshold for half-sample selection.** The plan reports half-sample selection frequency over denominator `100` but states no threshold above which a hit is called stable (v1.1 used `>= 80%`). No threshold is frozen here; frequencies are reported descriptively. Decision requested of the owner.
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted: half-sample frequencies are descriptive; no stability threshold is frozen; "robust" is defined only by the section 9.1 method-sensitivity rule (section 5.2 item 4).
- **O-13. Source discrepancy for FC median and interquartile range.** `docs/project_notes/key_facts.md` section 2 still lists the interquartile range as `19.39-192.63 µg/g`; plan Appendix A (`A1-F29/F30`) gives the verified `17.00-218.20 µg/g`, scheduled for correction in Phase 7. This Amendment uses the plan's verified value. The all-cohort floor counts also differ by subset and are not contradictory: `116` of `636` visits `<= 15 µg/g` (all cohort) versus `90` of `529` events (non-test participants only).
  **Resolution (orchestrator, 2026-11-23; approved by owner at Gate 1):** Accepted as written; no change.
