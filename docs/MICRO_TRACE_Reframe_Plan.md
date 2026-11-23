# MICRO-TRACE Reframe Plan (v1.0)

- **Date:** 2026-11-22
- **Status:** Owner-approved design plan (`RD-1`, `RD-2`, `RD-4`, `RD-5` locked; `RD-3` provisional pending mentor review). Execution has not started yet; Phase 0 logs locked decisions (`ADR-016`, `D-016+`) into project memory before code changes begin.
- **Supersedes:** The C1–C4 framing in `MICRO_TRACE_Research_PRD_and_Protocol.md` v1.1 (2026-11-10). The protocol document stays as the historical record. Its changes will be formalized in Protocol Amendment 1 (Phase 1 below).
- **Inputs:** The pre-submission audit (`docs/audits/MICRO_TRACE_PreSubmission_Audit_2026-11-21.md`), the second independent AI audit (`docs/audits/MICRO_TRACE_Second_Audit_2026-11-21.md`), and the follow-up checks (2026-11-22). All findings referenced here were re-checked in code or data, unless marked *assumed*.

---

## 1. Summary

We are turning MICRO-TRACE from a four-part "microbiome forecasts flares and drives diet advice" project into a single-paper design covering C1–C3:

> Working question / provisional title (finalized after Phase 6 test results): *Does the gut microbiome forecast intestinal inflammation beyond fecal calprotectin? A leak-free longitudinal evaluation of the IBDMDB/HMP2 cohort.*

The paper has three parts:

- **C1** tests, using participant-grouped splits and arm-isolated features, whether stool metagenomics adds forecasting value beyond today's fecal calprotectin (FC). It includes a clinically relevant endpoint not previously evaluated: new flares among participants not in active flare (index `FC < 250 µg/g`).
- **C2** reports within-participant microbial and pathway markers of inflammation using pure-Python REML mixed-effects models adjusted for study site, read depth, and clinical confounders, validated with leave-one-participant-out, half-sample subsampling, and non-CLR/pseudocount robustness checks. It also identifies which bacteria carry the inflammation-associated pathways.
- **C3** asks whether participant-aware uncertainty can achieve participant-weighted marginal 90% coverage across unseen participants and produce intervals informative at the clinical cutoffs (50 and 250 µg/g). Width-based abstention (`U3`) withholds unreliable next-visit forecasts ([§5.5](#55-c3-methods)).

C4 (diet decision support; planned in protocol v1.1, not implemented) is removed from this paper. See [Appendix C](#appendix-c-glossary-acronyms-and-references) for terminology, acronyms, and references.

## 2. Why we are reframing

Two independent audits found that the current results do not support the current claims.

### 2.1 Verified audit findings

1. **No held-out evidence.** Every result is 5-fold development CV on 75 participants. The 18-participant test set has never been used.
2. **In existing dev-CV runs (untested on held-out data and without CIs), the best stacked microbiome model differs from a 2-parameter `LAD AR(1)` index-FC baseline by `0.0018` fold-mean MAE (`0.2604` vs `0.2622`).**
   - A two-parameter LAD AR(1) model using today's FC alone on the 75-participant (`371`-pair) dev set reaches fold-mean MAE 0.2622, R² 0.4145 and 60.4% directional accuracy (`OLS AR(1)` reaches R² 0.4726).
   - The best stacked model (`Combo C`: an out-of-fold `α`-weighted blend of multi-horizon pre-trained `MicroTrace-Attn-L1` and `M5 ElasticNetCV`) reaches fold-mean MAE 0.2604, R² 0.4289 and 62.23% directional accuracy.
   - The reported "0% directional accuracy for persistence" is hard-coded; the metric does not apply to persistence.
3. **The ablations are contaminated.**
   - `build_causal_sequences` ignores the arm, so every `MicroTrace-Attn` arm (continuous-time residual cross-attention neural network over visits `1..t` anchored on index FC) sees the full microbiome guild history and today's FC.
   - `M1` ("clinical-only") contains four sequencing-derived features (`reads_filtered_log10`, `reads_filtered_is_missing`, `reads_human_frac`, `reads_human_is_missing`).
   - The level benchmark still selects its training epoch using the outer validation fold (`micro_trace/src/micro_trace/c1/models.py:878`).
4. **Guild memberships are misassigned.** Guild membership comes from loose text matching (`micro_trace/src/micro_trace/c1/features.py:426-437`).
   - The "oxidative stress" guild contains only `DHGLUCONATE-PYR-CAT-PWY` and `NONOXIPENT-PWY` (non-oxidative pentose phosphate).
   - The butanoate guild includes engineered and algal pathways.
   - The sulfur/`H₂S` guild (`fguild_sulfur_h2s`) includes non-gut archaeal and yeast pathways (`PWY-5304` *Acidianus ambivalens*, `PWY-821` *Saccharomyces cerevisiae*).
   - `Subdoligranulum_` matches no species.
5. **Clinical inputs are silently lost.**
   - `Bowel frequency during the day` is stored as text bins; 0 of 1,338 non-null values parse under `pd.to_numeric`.
   - `General wellbeing` already maps lowercase `Very poor` (`micro_trace/src/micro_trace/c1/features.py:785, 962`), but capitalized `Very Well` and `Very Poor` are missing from the mapping. HMP2 contains no `Generally well` value at all (`Very Well` 1,249; `Slightly below par` 659; `Poor` 209; `Very Poor` 91; `Terrible` 16), so `1,340` of `2,224` non-null answers (`60%`) are lost (verified 2026-11-22).
6. **C3 wraps a model worse than persistence.**
   - On arm `M_guild_delta` (`micro_trace/reports/c3/c3_summary.json`), the C3 point model is a level-mode `ElasticNetCV`: MAE 0.3093 (`0.3115` on `M1`, `0.3234` on `M5`) vs pooled persistence 0.2687 (participant-bootstrap 95% CI of the difference: +0.015 to +0.064).
   - It never predicts `FC >= 250`.
   - Median 90% interval: 12–332 µg/g. 53% of intervals span both clinical cutoffs.
   - The method labeled "CV+" in `micro_trace/src/micro_trace/c3/conformal.py:113-224` performs inner-OOF split-style residual calibration per outer fold rather than Barber et al. (2021) CV+.
   - On arm `M_guild_delta` (`micro_trace/reports/c3/c3_subgroup_audit_M_guild_delta.csv`), `U2` covers only 1 more flare than plain conformal `U0` (54 vs 53 of 61).
7. **Several C2 claims are artifacts or post hoc.**
   - The nonIBD current-FC result falls from 103 pathway hits to 2 when one participant (`H4009`) is dropped.
   - The future-FC subtype hits were added after the pooled null result.
   - The CD vs UC correlation p-value treats about 500 correlated features as independent.
   - Cross-omic attention (bipartite species-to-pathway attention anchored on a `RidgeCV` clinical skip connection) gets its `R²` from its today's-FC skip term.

The full findings register is in [Appendix A](#appendix-a-findings-register-from-both-audits).

### 2.2 What survives

- The `site_sub_coll` join logic, replicate deduplication, causal timestamp filtering, and leak-free participant split (`75` dev / `18` test, seed 42).
- The current-FC species and pathway associations: committed `micro_trace/reports/c2/c2_summary.json` reports `2` guilds, `4` species, and `20` pathways at `BH-FDR < 0.05` across all `75` dev participants (`415` visits) using profile ML without site, read-depth, or person-mean centering. Two separate checks in the `2026-11-21` pre-submission audit (`docs/audits/MICRO_TRACE_PreSubmission_Audit_2026-11-21.md`) on all `75` dev participants confirmed that (a) adding site and log read depth (`A1-F14`, without within-participant decomposition) retains `2` species and `16` pathways at `FDR < 0.05` with the same top hits, and (b) a separate within/between decomposition check in that audit holds on the top current-FC hits (for example, `KETOGLUCONMET-PWY` within-participant `β = 0.092, p = 8e-5`). Joint IBD-only (`N = 56`) within-participant REML counts adjusted for site and read depth are pending Phase 4.

## 3. Scope

**In scope:** C1, C2 and C3 as defined in `§4`, on IBDMDB/HMP2, with a single locked test-set evaluation.

**Out of scope for this paper:**

- C4 diet decision support (planned in v1.1, not implemented).
- External validation. IBSEN III is 16S-only and access is pending; it is stated as a limitation.
- Any clinical deployment claim.
- `MicroTrace-Attn` as a headline method or primary `final_model.json` winner. It is retained strictly as a secondary temporal-attention neural comparison on longitudinal trajectory arms (`M1_traj`, `M5`) with arm-gated inputs (`TabPFN v2` is dropped); see decision `RD-2` ([§7](#7-decisions)).
- Legacy C1 arms (`M0` persistence alias, `M_guild`, `M_guild_delta`, `B3`, `B4` in `micro_trace/src/micro_trace/c1/features.py:726`) and legacy experimental runners (`micro_trace/src/micro_trace/c1/{benchmark_delta,trials_combinations,subtype_models}.py`), which are retired from primary headline reporting.

**Unchanged from protocol v1.1:**

- Target `log10(FC+1)`.
- Consecutive next-FC pairs, with same-collection (`0d`) matching.
- The frozen participant split: 75 dev / 18 test, seed 42, 5 dev folds.
- MAE as the pre-specified primary C1 metric.

## 4. Research questions (to be frozen in Amendment 1)

Each question has a tier:

- **P** (primary): pre-specified, drives the conclusion.
- **S** (secondary): pre-specified, supportive.
- **E** (exploratory): reported as hypothesis-generating only.

### 4.1 Primary population and sample sizes (dev set, measured 2026-11-22)

**IBD-only (CD + UC) is primary.** NonIBD participants are a sensitivity analysis only.

**Dev set, IBD only:**

- 56 participants (34 CD, 22 UC); 286 consecutive forecast pairs (all-cohort median inter-visit horizon ~56 days; exact IBD-only median and IQR verified in Phase 2 and Phase 7 per `A1-F30`); `317` same-day `Current FC` visits (`196` CD, `121` UC per `docs/project_notes/key_facts.md`, re-verified after Phase 2 table rebuild).
- 26 pediatric participants (under 18 at consent) and 30 adults; 123 of the consecutive pairs are pediatric.
- 58 next visits reach `FC >= 250 µg/g`.
- 225 pairs have index FC below 250 µg/g. Of these, 23 become new flares, spread across 17 participants. Per fold: 5, 2, 3, 5, 8.

**Test set, IBD only (counts only; outcomes untouched):** 13 IBD participants (8 CD, 5 UC; 55 consecutive pairs) within the 18-participant (74-pair) full test partition.

**Consequence:** the new-flare analysis has low event count. It is reported as a secondary, descriptive analysis under the `§5.2` `<10` stratum rule (omit degenerate bootstrap CIs and report counts + point metrics when `<10` participants or `<10` events exist), never as a headline.

### 4.2 C1: forecasting

*(See [§5.3](#53-c1-methods) for exact arm definitions `M1`–`M5`, `M1+seq`, `M1_traj`.)*

**RQ1 (P).** In participants with IBD, does adding stool metagenomic features to today's FC and clinical history improve prediction of next-visit `log10(FC+1)` compared with (a) persistence, (b) `LAD AR(1)`, and (c) `LAD AR(1)+horizon`?

- **Estimand:** primary paired difference in unweighted pooled OOF MAE between models, from participant-level cluster percentile bootstrap (`B = 2,000`, `seed = 42`) with 95% CI, plus `1/m_p` participant-weighted pooled OOF MAE as a pre-specified sensitivity estimand addressing `A1-F13` informative sampling (`ρ = 0.31, p = 0.002`).
- **Comparisons (pre-specified):**
  - `M1` vs `LAD AR(1)` and `LAD AR(1)+horizon`: does clinical history add predictive value?
  - `M1+seq` vs `M1`: do sequencing-QC features add predictive value?
  - `M2`/`M3`/`M4` vs `M1`: do taxonomy, function, or both add predictive value?
  - `M5` vs `M4` and `M5` vs `M1_traj`: does microbiome trajectory history add beyond clinical/FC trajectory history?
  - The chosen final model vs `LAD AR(1)` and `LAD AR(1)+horizon`.
- **Conclusion rule:** we claim "stool metagenomics adds value" only if a microbiome arm beats clean `M1` (`M2`/`M3`/`M4` vs `M1`, or `M5` vs `M1_traj`) with the 95% CI of the dev-CV MAE difference excluding zero *and* same-direction replication on the locked test set. We claim "clinical or overall modeling adds value over index FC" under the same two-stage criterion against `LAD AR(1)` and `LAD AR(1)+horizon`. Otherwise we report "no detectable added value" with the CI.
- **Confirmatory family and multiplicity (frozen in Amendment 1):**
  - *Nested family selection per arm (owner decision 2026-11-22, statistically cleaner option).* Each arm is evaluated as a full procedure: inside every outer training fold, the model family is chosen among the 4 primary families (`ElasticNet`, `QuantileRegressor(0.5)`, `HGB-L2`, `HGB-L1`) by inner participant-grouped CV, then refit on the whole outer training fold and scored once on the outer fold (`§5.3`). The arm's OOF predictions therefore already include the cost of choosing a family, and no arm is represented by its best-of-four family picked on the outer folds (the `A1-F5` selection problem). Confirmatory contrasts use these nested-arm OOF predictions. Fixed-family results (each family on each arm), `RandomForest`, and `MicroTrace-Attn` are reported as descriptive only.
  - *Holm correction within each claim family.* Microbiome family (4 contrasts): `M2` vs `M1`, `M3` vs `M1`, `M4` vs `M1`, `M5` vs `M1_traj`. Clinical family (2 contrasts): `M1` vs `LAD AR(1)`, `M1` vs `LAD AR(1)+horizon`. Holm-adjusted two-sided bootstrap p-values (`p = min(1, 2 · min(P*(ΔMAE ≤ 0), P*(ΔMAE ≥ 0)))` over the `B = 2,000` participant-cluster resamples) at family-wise `α = 0.05`; the dev-stage criterion is "Holm-adjusted `p < 0.05`" with unadjusted 95% CIs reported. `M1+seq` vs `M1` and `final_model` vs baselines are secondary and unadjusted.
  - *Test-set replication:* on the `13` IBD test participants, a contrast that passes on dev replicates if its point estimate has the same sign; no test-set significance is required or claimed (`§9.3` MDE).

**RQ1b (S).** Can the models (i) classify next-visit `FC >= 250 µg/g`, and (ii) identify new flares (`index FC < 250 -> next >= 250`)?

- **Metrics:** AUROC and AUPRC with CIs (subject to the `§5.2` `<10` stratum rule), calibration (slope, intercept, curve), Brier score, and decision-curve net benefit (`10–50%`, pre-set decision threshold `20%`). Comparators: `Persistence` and `LAD AR(1)` residual-derived probabilities (unified with `§5.3` and `RQ3b`).

**RQ1c (S).** Does error differ by subtype (CD/UC), age group (`<18` / `>=18`), site, and horizon (`<=35`, `36–70`, `>70` days)?

**RQ1d (S).** Can the models predict a clinically meaningful change in next-visit FC better than persistence and `LAD AR(1)`?

- **Classes:**
  - Rise: `Δlog10 >= +0.30` (a 2-fold increase).
  - Stable: `|Δlog10| < 0.30`.
  - Fall: `Δlog10 <= -0.30`.
- **Sensitivity thresholds:** 1.5-fold (`0.18`) and 3-fold (`0.48`).
- **Metrics:** balanced accuracy, macro-F1, and sensitivity and PPV for rises (from discrete thresholding of `Δ̂y`), alongside Brier score and AUROC on calibrated `P(Rise)`. Results are also reported for participants not in active flare (index `FC < 250 µg/g`).
- **Comparators:** persistence ("always stable") and `LAD AR(1)`.
- **Why this replaces the old metric:** the old "directional accuracy" counted the sign of every change. Half of IBD dev changes are below 1.3-fold (median `|Δlog10| = 0.12`), and mean reversion alone gives about 60%.
- **Dev IBD counts at 2-fold:** 32 rises, 206 stable, 48 falls (`286` pairs).
- **LAD AR(1) reference (IBD dev CV, 286 pairs):** it catches `2 of 32` rises (`6.25%`); balanced accuracy `0.35` vs `0.33` for "always stable".
- The old sign-only directional accuracy may be reported as supplementary only, with `LAD AR(1)` alongside and persistence marked `N/A`.

### 4.3 C2: microbial signatures

**RQ2a (P).** Which species, MetaCyc pathways and literature-curated guilds are associated with same-visit `log10(FC+1)` *within participants*?

- **Model:** LME with participant random intercept on the `56` IBD dev participants. Covariates:
  - diagnosis (`CD` vs `UC` indicator in IBD-only primary; `CD`/`UC`/`nonIBD` in all-participant sensitivity), age, sex, `site_name`
  - log read depth
  - antibiotics, immunosuppressants/steroids (plus biologics and `5-ASA` if Phase 0 metadata audit confirms non-null linkage)
  - within/between-participant decomposition (person-mean centering applied to microbiome features and time-varying covariates; single-visit participants contribute `x_within = 0` to between-effects only)
- **Testing:** BH-FDR within pre-specified families (guild, species, pathway).
- **Interpretation rule:** results are "inflammation-associated markers", never "drivers".

**RQ2b (S).** Which bacterial species contribute the FC-associated pathways?

- **Method:** HUMAnN3 species-stratified pathway abundances (`CPM` and within-pathway relative share). This replaces cross-omic attention.

**RQ2c (E).** Does any feature measured today relate to next-visit FC beyond today's FC, and does this differ between CD and UC?

- **Model:** a population-averaged main-effects GEE for overall IBD association plus a `feature_t:diagnosis` interaction GEE for CD vs UC heterogeneity, avoiding lagged-outcome dynamic-panel bias (see [§5.4](#54-c2-methods)). Reported as exploratory.

### 4.4 C3: uncertainty and abstention

**RQ3a (P).** Can participant-aware conformal prediction (weighted `1/m_p`, where `m_p` is the number of visit pairs for participant `p`) around the chosen C1 model achieve participant-weighted marginal 90% coverage across unseen participants (while reporting the per-participant coverage distribution)? How informative are the intervals at 50 and 250 µg/g?

- **Metrics:**
  - participant-level coverage (mean, median, and IQR across participants)
  - visit-level coverage
  - width in log and µg/g units
  - share of intervals spanning both cutoffs
  - coverage by subtype, age (`<18` / `>=18`), site, index-FC stratum (`{<50, 50 to <250, >=250} µg/g`), plus `future-FC stratum` (`{<50, 50 to <250, >=250} µg/g`) explicitly labeled as a retrospective error-regime diagnostic only (not a prospective calibration guarantee)

**RQ3b (S).** Is the predicted probability of next-visit `FC >= 250` calibrated?

- **Metrics:** Brier score and calibration curve (unified with `RQ1b` in [§5.3](#53-c1-methods); 3-class conformal prediction sets are dropped).

**RQ3c (S).** Does width-based abstention (withholding the next-visit forecast when the predicted interval width exceeds `τ` and deferring to today's measured FC and standard clinical monitoring; [§5.5](#55-c3-methods)) reduce prediction error on accepted next-visit forecasts, including relative to persistence, and which strata are abstained on?

- **Metrics:** risk–coverage curves and `AURC` with CI ([§5.5](#55-c3-methods)), persistence error on the accepted subset, and abstention rate by index-FC stratum and subtype.

## 5. How we will do it (methods)

### 5.1 Proposed architecture and data flow

*(Repo-root relative paths throughout; `micro-trace-data/` denotes the workspace-mounted external data root; `omics_dict` is an in-memory dict loaded from the `.csv.gz` caches below.)*

| Stage | Module(s) | Inputs | Key Outputs (Repo-Root Relative) |
| --- | --- | --- | --- |
| Cohort & Split | `micro_trace/src/micro_trace/c1/cohort.py` | Raw HMP2 metadata + `micro_trace/configs/schema_mapping.yaml` | `micro_trace/reports/c1/c1_cohort_consecutive_0d.csv`, `micro_trace/reports/c1/c2_current_fc_cohort.csv`, `micro_trace/reports/c1/split_audit_80_20.csv`, `micro_trace/reports/c1/cohort_demographics_and_flow.json` |
| Shared Features & Guilds | `micro_trace/src/micro_trace/c1/features.py`, `micro_trace/configs/guilds_v2.yaml` | `micro_trace/reports/c1/{c1_cohort_consecutive_0d,c2_current_fc_cohort}.csv` + `products/HMP2/MGX/2018-05-04/{taxonomic_profiles_3,pathabundances_3}.tsv.gz` | `micro-trace-data/processed/c1/{visit_trajectory_store,species_relab,genus_relab,pathways_unstrat_relab}.csv.gz`, `micro_trace/reports/data_quality/categorical_parse_audit.csv`, `micro_trace/reports/c1/{c1_guild_definitions.csv,c1_feature_audit.json}` |
| C1 Forecasting | `micro_trace/src/micro_trace/c1/{models,neural,run_c1_v2}.py` | `micro_trace/reports/c1/c1_cohort_consecutive_0d.csv` + `micro-trace-data/processed/c1/visit_trajectory_store.csv.gz` + `omics_dict` | `micro_trace/reports/c1_v2/{c1_oof_predictions.csv.gz,c1_benchmark_summary.json,final_model.json}` |
| C2 Signatures | `micro_trace/src/micro_trace/c2/{lme_signatures,run_c2_v2}.py` | Clean `micro_trace/reports/c1/{c2_current_fc_cohort,c1_cohort_consecutive_0d}.csv` + `micro-trace-data/processed/c1/visit_trajectory_store.csv.gz` + `omics_dict` + `micro_trace/configs/guilds_v2.yaml` + streamed `products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz` (`RQ2b`) | `micro_trace/reports/c2_v2/{c2_summary.json,c2_lme_all.csv,c2_rq2b_stratified.csv,c2_rq2c_exploratory.csv}` |
| C3 Uncertainty | `micro_trace/src/micro_trace/c3/{conformal,run_c3_v2}.py` | [§5.5](#55-c3-methods) raw-data `C1->C3` adapter on `micro_trace/reports/c1_v2/final_model.json` + `micro_trace/reports/c1_v2/c1_oof_predictions.csv.gz` + `X_sigma` | `micro_trace/reports/c3_v2/{c3_summary.json,c3_oof_intervals.csv,c3_risk_coverage.csv,c3_subgroup_audit.csv}` |
| Locked Test Evaluation | `micro_trace/src/micro_trace/evaluation/run_locked_test.py` | `micro_trace/reports/freeze_manifest.json` + frozen comparator suite + `micro_trace/reports/c1_v2/final_model.json` + dev-fitted `σ̂_dev`/Platt artifacts | `micro_trace/reports/test_v2/{test_c1_summary.json,test_c2_replication.csv,test_c3_summary.json}` |
| Reporting & Web | `micro_trace/src/micro_trace/reporting/build_manuscript_assets.py`, `micro_trace/src/micro_trace/webapp/{export,simulator,api}.py`, `web/` | `micro_trace/reports/c1/cohort_demographics_and_flow.json` + `micro_trace/reports/{c1_v2,c2_v2,c3_v2,test_v2}/*` + `micro_trace/reports/c1_v2/final_model.json` | `docs/manuscript/{tables,figures}/*`, `micro_trace/reports/webapp/{simulator_bundle.joblib,export_audit.json}`, `web/public/data/site_data.json` |

### 5.2 Shared rules

- Splits are participant-grouped everywhere: outer CV, inner tuning, stability selection and conformal calibration. Any inner CV uses `GroupKFold` on `participant_id` (`n_splits=3` uniformly across C1 and C3).
- All preprocessing is fitted on training folds only.
- **Statistical inference:**
  - Participant-level cluster percentile bootstrap (`B = 2,000`, `seed = 42`) for every performance metric and paired difference (on strata with `<10` participants or `<10` events, omit degenerate bootstrap CIs and report counts + point metrics - the `<10` stratum rule).
  - Paired comparisons on the same out-of-fold (OOF) predictions.
  - Pooled OOF metrics as primary; fold means reported as supplementary (C1 runners refactored from fold-mean aggregation to pooled OOF calculation).
- **Save OOF predictions** for every model (`micro_trace/reports/c1_v2/c1_oof_predictions.csv.gz`): `pair_id`, `participant_id`, `fold`, `y_true`, `prediction`, `model_id` (plus `delta_true`/`delta_pred` where applicable). No metric may be reported without its OOF file.
- **One command per component** (executed from `micro_trace/` via `uv run python -m ...`) regenerates all outputs:
  - `python -m micro_trace.c1.cohort` (cohort, split, and demographics JSON build)
  - `python -m micro_trace.c1.features --force-recompute` (visit store, feature audit, and clean omics caches)
  - `python -m micro_trace.c1.run_c1_v2` (C1 benchmarks & baselines)
  - `python -m micro_trace.c2.run_c2_v2` (C2 LME, subsampling stability, `RQ2b`, `RQ2c`)
  - `python -m micro_trace.c3.run_c3_v2` (C3 uncertainty & abstention on the frozen final C1 model)
  - `python -m micro_trace.evaluation.run_locked_test --freeze-manifest micro_trace/reports/freeze_manifest.json` (single locked Phase 6 test-set evaluation)
  - `python -m micro_trace.reporting.build_manuscript_assets` (manuscript table/figure generation from JSON and CSV report outputs)
  - `python -m micro_trace.webapp.export` (web data & simulator bundle export)
- **Selection discipline:**
  - Primary `final_model.json` selection runs solely over `torch`-free baselines and the 4 primary tabular regression families (`B0`, `Persistence`, `LAD AR(1)`, `OLS AR(1)`, `LAD AR(1)+horizon`, `OLS AR(1)+horizon`, and arms `M1`, `M1+seq`, `M1_traj`, `M2`, `M3`, `M4`, `M5`), choosing lowest pooled OOF MAE under a rule frozen in Amendment 1. Each arm enters this selection as its nested-family procedure (`§5.3`), not as separate arm × family combinations. On the full-dev refit (Phase 6), the selected arm's family is chosen by the same procedure run on the full dev set (`GroupKFold(n_splits=3)` middle CV), and that family plus its hyperparameters are written to `final_model.json` and frozen.
  - Ties satisfying `oof_mae <= min_oof_mae + 0.002` go to the simpler model under the strict lexicographic `(arm_rank, family_rank)` complexity order (arm rank checked first, then family rank within arm):
    - **Arm order (simpler -> complex):** `B0 < Persistence < LAD AR(1) < OLS AR(1) < LAD AR(1)+horizon < OLS AR(1)+horizon < M1 < M1+seq < M1_traj < M2 ~= M3 < M4 < M5` (if `M2` and `M3` tie in the `<= min_oof_mae + 0.002` band, prefer the arm with fewer total features).
    - **Primary family order within arm (simpler -> complex), used only inside nested family selection:** `ElasticNet < QuantileRegressor(0.5) < HGB-L2 < HGB-L1`.
  - Secondary comparisons (`RandomForestRegressor` and `MicroTrace-Attn` on `M1_traj`/`M5` per `RD-2`) are reported alongside all candidates in `c1_benchmark_summary.json`, but are excluded from `final_model.json` winner selection so `C3` and `webapp/` remain `torch`-free.
- **Phase 6 test-scoring rule (locked):**
  - Refit the locked comparator suite (`Persistence`, `LAD AR(1)`, `LAD AR(1)+horizon`, clean `M1`, selected `final_model`, plus best microbiome arm if distinct from `final_model`) once on the full dev set (`N = 56` IBD primary; separate full refit on `N = 75` all-participant sensitivity) and score the untouched test partition (`N = 13` IBD primary; `N = 18` all-participant sensitivity).
  - Pair `final_model` with leak-free dev-OOF conformal quantiles (`q_u0`, `q_u2`), `sigma_floor`, dev-fitted `σ̂_dev`, `tau_grid`, and dev-OOF Platt calibrators defined in [§5.5](#55-c3-methods), stored under separate `primary_ibd` and `sensitivity_all` blocks in `micro_trace/reports/freeze_manifest.json`.

### 5.3 C1 methods

- **Baselines:**
  - `B0`: training-fold mean `y_next`.
  - `Persistence` (legacy alias `M0` retired from active arms): copies today's FC (`ŷ_next = y_index`; `Δ̂y = 0`).
  - `AR(1)`: `y_next = a + b·y_index`, fitted by `LAD` (`QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs")`, primary MAE comparator) and `OLS` (`LinearRegression()`) on training folds.
  - `AR(1) + horizon`: `y_next = a + b·y_index + c·log1p(elapsed_days) + d·(y_index · log1p(elapsed_days))`, fitted by `LAD` (`QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs")`, primary) and `OLS` (`LinearRegression()`) on training folds.
- **Arms:**
  - **`M1`, clinical only.** Index FC, horizon (`elapsed_days`), age (`consent_age`, `Age at diagnosis`), sex (`sex_male`, `sex_is_missing`), diagnosis (`CD`/`UC`), `HBI`/`SCCAI` (each included with an explicit `_is_missing` indicator and train-median imputation since HBI applies to CD and SCCAI to UC), parsed symptoms (`Bowel frequency`, `Abdominal pain`, `General wellbeing`), verified medications (confirmed in Phase 0 `§5.7` metadata audit), and train-fitted `site_name` one-hot dummies (`+ site_unknown_or_missing`). Zero sequencing-derived features.
  - **`M1+seq`.** `M1` plus the 4 sequencing QC columns (`reads_filtered_log10`, `reads_filtered_is_missing`, `reads_human_frac`, `reads_human_is_missing`).
  - **`M1_traj`.** `M1` plus causal trajectory features (`§5.6` item 8) for clinical variables and FC only (excluding microbiome deltas and `Bray-Curtis`).
  - **`M2 = M1 + taxonomy`.** Clean `M1` + CLR species, alpha diversity (`Shannon`, `Simpson`, species richness), and curated taxonomic guilds (cross-sectional at index visit).
  - **`M3 = M1 + function`.** Clean `M1` + CLR unstratified pathways and curated functional guilds (cross-sectional at index visit).
  - **`M4 = M1 + both`.** Clean `M1` + taxonomy + function (cross-sectional at index visit).
  - **`M5 = M4 + causal trajectory features`.** `M4` + `bray_curtis_from_prev_mgx` + `days_since_prev_mgx` + full causal trajectory features for FC, clinical scores, diversity, and curated guilds (`§5.6` item 8).
- **Model families:**
  - Target mode across all tabular and neural models is `Δy = y_next - y_index` (reconstructing `ŷ_next = y_index + Δ̂y`). `level`-mode `ElasticNet` re-runs and direct `M2`–`M5` logistic/multinomial classifiers are dropped.
  - Primary linear families (with `StandardScaler` inside every inner `GroupKFold(n_splits=3)` fold via `GridSearchCV(..., cv=splits)`, passing `groups=p_tr`):
    - `ElasticNet`: `GridSearchCV(Pipeline([("scaler", StandardScaler()), ("enet", ElasticNet(max_iter=5000))]), param_grid={"enet__l1_ratio": [0.1, 0.5, 0.7, 0.9, 0.95, 1.0], "enet__alpha": np.logspace(-4, 0, 13)}, scoring="neg_mean_squared_error")`.
    - `QuantileRegressor(0.5)`: `GridSearchCV(Pipeline([("scaler", StandardScaler()), ("qr", QuantileRegressor(quantile=0.5, solver="highs"))]), param_grid={"qr__alpha": np.logspace(-4, 0, 13)}, scoring="neg_mean_absolute_error")`.
  - Primary boosted-tree families: `HistGradientBoostingRegressor` (`loss="squared_error"` for `HGB-L2` and `loss="absolute_error"` for `HGB-L1`, `max_iter=120`, `max_depth=5`, `learning_rate=0.05`, `min_samples_leaf=20`, `l2_regularization=1.0`).
  - Secondary comparisons (excluded from primary `final_model.json` winner selection):
    - `RandomForestRegressor(n_estimators=150, max_depth=8, min_samples_leaf=3, random_state=42+fold)`.
    - **`MicroTrace-Attn`** (`Δy`, `RD-2`): evaluated strictly on the two longitudinal trajectory arms (`M1_traj` and `M5`, where `T = 1..t` cross-attention is non-degenerate), with `loss_type="l1"`, `embed_dim=48`, `num_heads=4`, `dropout=0.15`, `lr=1e-3`, `weight_decay=1e-3`, `epochs=35`, `batch_size=32`, 20% participant-grouped inner val split (`seed = 42 + fold`), fixed `CosineAnnealingLR(T_max=35)` stopped at unrounded `best_epoch_` on full-train refit, and deterministic CPU execution (`§5.6` items 5, 6, 12).
  - Rejected comparators: `TabPFN v2`, `mTAN`, and `STraTS` (rationale in [§5.8](#58-alternatives-considered)).
  - **Nested family selection (primary evaluation of every arm `M1`–`M5`, `M1+seq`, `M1_traj`):**
    - Outer: the frozen 5 participant-grouped dev folds.
    - Middle (family choice): inside each outer training fold, `GroupKFold(n_splits=3)` on `participant_id`. For each middle split and each of the 4 primary families, run that family's own hyperparameter search (the inner `GridSearchCV` above, grouped, fitted on the middle-training part only), predict the middle-validation part, and pool these predictions into a middle-OOF MAE per family.
    - Choose the family with the lowest middle-OOF MAE; ties within `+0.002` go to the simpler family (`ElasticNet < QuantileRegressor(0.5) < HGB-L2 < HGB-L1`).
    - Refit the chosen family (with its hyperparameter search) on the full outer training fold and predict the outer fold once. All preprocessing (`C1FeaturePipeline` prevalence, CLR, medians, scaling) is refitted inside every middle and inner training split.
    - Log the chosen family and hyperparameters per outer fold in `c1_benchmark_summary.json` (family stability across folds is reported).
    - Unit tests: no participant appears in both the training and validation parts of any outer, middle, or inner split; a synthetic dataset where one family is clearly best selects it in every fold.
- **Unified residual-to-probability pipeline (`RQ1b`, `RQ1d`, `RQ3b`):** Computed for the key comparator suite (`Persistence`, `LAD AR(1)`, `LAD AR(1)+horizon`, best `M1`, and `final_model`, sharing one inner-OOF residual utility with `C3`):
  - Inside each outer training fold, collect inner `GroupKFold(n_splits=3)` OOF residuals `e_j = y_j - ŷ_inner(X_j)` (for `Persistence`, training-fold `e_j = y_j - y_index,j`).
  - Compute raw `1/m_p`-weighted empirical residual CDF probabilities `p_raw(c | X) = Σ_j w_j · 1(ŷ(X) + e_j >= c)` (excluding inner fold `k`'s own residuals when scoring inner fold `k`).
  - Apply Platt scaling via `LogisticRegression(penalty=None, solver="lbfgs")` on `logit(clip(p_raw, 1e-6, 1 - 1e-6))`, fitted on pooled inner-OOF `(p_raw, y)` pairs and scoped strictly to binary `P(Y >= log10(251))` (fitted on all outer-train pairs; evaluated overall and on `index_fc < 250`) and binary `P(Rise) = P(Δy >= +0.30)`.
- **Direction (`RQ1d`):** 3-class change classes defined from `Δlog10` thresholds (`±0.30` primary; `±0.18` and `±0.48` sensitivity). Discrete `{Rise, Stable, Fall}` metrics (`balanced accuracy`, `macro-F1`, `rise sensitivity`, `rise PPV`) come from hard thresholding point predictions (`Δ̂y >= +0.30` Rise, `<= -0.30` Fall, else Stable), reported alongside `Brier` and `AUROC` on Platt-calibrated `P(Rise)` with bootstrapped CIs.
- **Clinical endpoints (`RQ1b`):** Calibrated probabilities for `FC >= 250` (`y_next >= log10(251)`) and new flares come from the unified Platt-calibrated residual CDF pipeline above (shared identically with `RQ3b`); decision curves are evaluated across threshold probabilities `0.10` to `0.50` in `0.01` steps (`0.20` pre-specified reference threshold).
- **Reporting:** Unweighted pooled OOF MAE (primary), `1/m_p` participant-weighted pooled OOF MAE (sensitivity addressing `A1-F13`), RMSE, and R² on the `log10(FC+1)` scale; median absolute error in µg/g; 3-class agreement at `{<50, 50 to <250, >=250}`; binary `FC >= 250` logistic calibration slope/intercept; and continuous OLS calibration `y_true ~ a + b * y_pred`.

### 5.4 C2 methods

- **Guilds:** Rebuilt as exact lists in shared `micro_trace/configs/guilds_v2.yaml` (`§5.6` item 3) before any re-analysis; the text-matching code path is deleted.
- **Primary LME (`RQ2a`):** Pure-Python exact 1D scalar profile-REML for participant random-intercept models extending `micro_trace/src/micro_trace/c2/lme_signatures.py:268-315` (`rss_weighted / (n_obs - p)` + `logdet(X^T V^{-1} X)`), cross-checked to `< 1e-6` against `statsmodels.MixedLM(reml=True)` on the primary ~490 IBD dev fits (eliminating slow Nelder-Mead stalls across ~80,000 LOO/half-sample fits), with Wald-`t` inference on the **`56` IBD dev participants**: `t = β̂_within / SE`, referred to a t-distribution with `df = G − p_between` (`G` = participants in the fit; `p_between` = intercept + time-invariant covariates and their dummies + all `_between` terms + `_is_missing` indicators). This conservative cluster-level df stays pure Python and replaces the asymptotic `z` reference.
  - Covariates are read directly from single-source cleaned `micro-trace-data/processed/c1/visit_trajectory_store.csv.gz` and cohort tables (`§5.6` item 2, zero raw-metadata re-parsing in `c2`): include full Mundlak `_within` and `_between` terms for microbiome feature `x` and all time-varying covariates (`log_read_depth = log10(reads_filtered + 1)`, `antibiotics`, `immunosuppressants`, verified meds), uncentered time-invariant covariates (`diagnosis`, `consent_age`, `sex`, `site_name`) and `_is_missing` indicators (never silent zeros), and dynamic `drop_first=True` reference coding for `diagnosis` and `site_name`.
  - Standardize `x_within` by its pooled within-participant SD, apply BH-FDR strictly to `p_within`, log boundary `cov_re == 0` fits, and retain any non-convergent features in the BH-FDR denominator (logged). The `G − p_between` t-reference is a conservative approximation, not Satterthwaite or Kenward-Roger; this is a stated limitation. The `statsmodels.MixedLM` parity check compares `β̂` and `SE` only (statsmodels reports `z`).
- **Robustness (all reported, pure Python):**
  1. Pseudocount & CLR sensitivity: half-minimum, `1e-5`, Martín-Fernández et al. (2003) simple multiplicative replacement (`δ = 0.65 * min_pos` using global `min_pos` across the retained training matrix), and non-CLR `log10(relab + 1e-6)`.
  2. Leave-one-participant-out (LOO, `joblib`-parallelized across `56` drops): report minimum total FDR-significant hits across LOO drops plus each primary hit's minimum `|β|` / maximum FDR.
  3. All-participant sensitivity (`75` dev participants, adding the `19` nonIBD participants).
  4. Subsampling stability selection on **`50` complementary participant-split pairs (`100` `CD`/`UC`-stratified half-samples**, `seed = 42`), refitting prevalence/CLR per half-sample, dropping zero-variance/collinear covariates per half-sample, and reporting selection frequency (`BH-FDR < 0.05` on `p_within`) over denominator `100` alongside `n_converged` (`joblib`-parallelized).
  5. Phase 6 one-shot directional replication check: evaluate `RQ2a` dev hits on the locked `13` IBD test participants reusing dev-fitted retained feature lists and CLR pseudocounts (zero test prevalence leakage), dynamically dropping zero-variance/collinear covariates on `N = 13`, and reporting sign concordance plus Pearson and Spearman `r` on `β_within` (using sign/correlation rather than standalone test-set FDR because `N = 13` is underpowered for test-set FDR).
- **`RQ2b`:** Stream-filter `products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz` resolved via `verify_raw_mgx_files(cfg)["mgx_pathways_v3"]` inside `c2` (`§5.6` item 13, excluding `UNMAPPED`/`UNINTEGRATED` rows, zero C1 dense cache) for `RQ2a` FDR-significant pathways only. Fit the **same `RQ2a` within/between REML model** on `target_fc_log10` for `pathway|species` rows (`|unclassified` kept separate); join HUMAnN3 `pathway|g__X.s__Y` to MetaPhlAn3 species via `.split("|")[-1].split("s__")[-1]`; adjust named species for person-mean-centered `log10(relab + 1e-6)` marginal species abundance (omitted and logged for `|unclassified` or unmatched taxa); require `>= 10%` prevalence (and `>= 10` non-zero participants for relative share conditioned on `unstratified_pathway > 0`); and apply separate BH-FDR families for `log10(CPM + 1e-3)` vs `relative_share`.
- **`RQ2c` (exploratory):**
  - Test overall IBD prospective association via a main-effects population-averaged `statsmodels.genmod.GEE` (`Δy ~ feature_t + y_index + log1p(elapsed_days) + diagnosis + covariates`, BH-FDR over `feature_t`) and test CD vs UC differences via the interaction GEE (`+ feature_t:diagnosis`, BH-FDR over `feature_t:diagnosis`), both eliminating lagged-outcome Nickell dynamic-panel bias.
  - Both GEE models use independence working correlation, mandatory `participant_id` sorting so clusters are contiguous, standardized uncentered `feature_t`, `>= 3` non-zero participants required for binary/`_is_missing` indicators, and `cov_type="bias_reduced"` with a logged `cov_type="robust"` fallback if `(I - H_i)` is singular.
  - Cross-subtype `β` correlation (Pearson `r` between `CD` and `UC` `RQ2c` slopes across all retained species, pathways, and guilds) tested by `B = 2,000` participant-label permutations (`seed = 42`) using vectorized closed-form OLS (matching independence-working-correlation GEE point estimates `β̂`), with two-sided `p_perm = (1 + sum(|r_perm| >= |r_obs|)) / (B + 1)`.
- **NonIBD & C2 subtype-stratified results:** Move to the supplement with their caveats (`nonIBD` current-FC LOO collapse from `103 -> 2` when `H4009` is dropped, exploratory status, and small subtype sample sizes).
- **Removed:** Cross-omic attention (replaced by `RQ2b`) and overlapping-fold `"stability"`.

### 5.5 C3 methods

- **Base model & adapter:** Wraps the single `torch`-free `final_model.json` winner (`§5.2`) via a raw-data C1->C3 adapter (`fit(train_df, visit_store_df, omics_dict, seed) -> predict_level(eval_df, visit_store_df, omics_dict)`) so `C1FeaturePipeline` fits inside every inner fold with zero outer-fold CLR leakage (replacing hardcoded `ElasticNetCV` in `micro_trace/src/micro_trace/c3/conformal.py`).
- **Conformal methods:**
  - **Procedure & naming:** Rename the existing procedure (`conformal.py`) and summary key (`"U2_locally_weighted_cv_plus"` -> `"U2_locally_weighted_oof_conformal"`) to **participant-grouped OOF cross-conformal** (Barber et al. 2021 `CV+` is not re-implemented).
  - **`U0`:** Homoscedastic `1/m_p`-weighted `participant_cluster_conformal_quantile(|y - ŷ|, p)`.
  - **`U2`:** Locally weighted conformal using `s_i = |y_i - ŷ_i| / σ̂(x_i)`:
    - Predict `σ̂(x) = max(expm1(clip(pred_log1p, 0.0, 10.0)), sigma_floor)` with `sigma_floor = max(0.05, percentile(σ̂_in, 5))` via deterministic `GridSearchCV(Pipeline([("scaler", StandardScaler()), ("ridge", Ridge())]), param_grid={"ridge__alpha": np.logspace(-2, 3, 12)}, cv=GroupKFold(n_splits=3), scoring="neg_mean_squared_error")` predicting `log1p(|e|)` on standardized `X_sigma` (`M1` clinical covariates if a baseline wins, or winner's tabular features; `RF` tree-spread dropped).
    - Obtain `σ̂` predictions for residual scaling using a second deterministically participant-shuffled 3-fold grouped partition (distinct from the C1 inner residual partition, noting finite-sample cross-fitted residual coupling as an approximation).
    - Evaluate pooled dev OOF `Spearman(σ̂, |e|) >= 0.2` at runner level (`run_c3_v2.py`); if `< 0.2`, drop `U2` (`§9`).
  - **Participant weighting:** Exact `1/m_p` weighting (`participant_cluster_conformal_quantile`, `conformal.py:38-64`) uniformly across `U0`, `U2`, `U3` `τ` thresholds, `risk_coverage_df`, and subgroup audits (`age`, `site`, `index_fc`, `diagnosis`, retrospective `future_fc`), preserving all `286` pairs deterministically.
  - **Phase 6 dev-to-test calibration (locked):**
    - Obtain leak-free `σ̂_oof` strictly from each outer fold's inner-trained `σ̂_{-k}` scored on outer fold `k` (zero fold-`k` target leakage).
    - Compute frozen global quantities from pooled outer-dev OOF residuals `e_dev = y_dev - ŷ_oof_dev`: `q_u0 = participant_cluster_conformal_quantile(|e_dev|, p_dev)`, `sigma_floor = max(0.05, percentile(σ̂_oof, 5))`, `q_u2 = participant_cluster_conformal_quantile(|e_dev| / max(σ̂_oof, sigma_floor), p_dev)`, and `tau_grid` from left-continuous `1/m_p`-weighted empirical quantiles of `2 · q_u2 · max(σ̂_oof, sigma_floor)` (no `+1` conformal bump).
    - Fit final test-scoring `σ̂_dev` on `(X_sigma_dev, log1p(|e_dev|))` and final test-scoring Platt calibrators on pooled outer-dev OOF `(p_raw_oof_dev, y_dev)`. Compute and store separate `primary_ibd` (`N = 56`) and `sensitivity_all` (`N = 75`) blocks in `freeze_manifest.json`.
  - **Diagnostics & exclusions:** Uncalibrated quantile regression (`U1`: HGB `0.05`/`0.50`/`0.95` on `X_sigma` targeting `y_next`) is a diagnostic reference only, never `"Standard AI"`. `CQR` and 3-class conformal sets (`{<50, 50 to <250, >=250}`) are dropped.
- **Probability output (`RQ3b`):** Unified `§5.3` Platt-calibrated inner-OOF empirical residual CDF pipeline (`RQ1b` and `RQ3b` share identical outputs).
- **Abstention (`RQ3c`):** `fold_taus` are computed from left-continuous `1/m_p`-weighted empirical quantiles of training-fold conformal width (`2 · q_u2 · σ̂_in`, no `+1` conformal bump) across `acceptance_grid = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5)`. Abstaining withholds the next-visit forecast (`width > τ`) and defers to today's measured FC and standard clinical monitoring. Report risk–coverage (`AURC` as trapezoidal area under pooled OOF `log10(FC+1)` `MAE` vs observed acceptance over `[0.5, 1.0]`) and abstention rates by `index-FC` stratum and subtype; see `§9` if `σ̂` fails `Spearman >= 0.2`.

### 5.6 Data-layer fixes required before any re-run

Each fix comes with a unit test. All paths below are repo-root relative (with `micro-trace-data/` denoting the workspace-mounted local data directory).

1. **Categorical parsing (`micro_trace/src/micro_trace/c1/cohort.py`, `micro_trace/src/micro_trace/c1/features.py`):**
   - Consolidate clinical categorical parsing into one shared `micro_trace/configs/schema_mapping.yaml`-driven helper in `cohort.py` reused across `c1` (removing duplicated parsers in `micro_trace/src/micro_trace/c1/features.py:772, 784-791, 947-988` for `Bowel frequency during the day`, `General wellbeing`, `Abdominal pain`, `sex` [`sex_male` + `sex_is_missing`], `Antibiotics`, and `Immunosuppressants`).
   - Normalize non-null strings with `NaN`-preserving lowercase trimming plus numeric passthrough for unit-test fixtures (`micro_trace/tests/test_c1_features.py`, `micro_trace/tests/test_c1_models.py`) *before* `pd.to_numeric`:
     - `Bowel frequency during the day`: `{"0 - 3": 0.0, "4 - 6": 1.0, "6-apr": 1.0, "7 - 9": 2.0, "9-jul": 2.0, ">9": 3.0}` (`6-Apr` and `9-Jul` are Excel-mangled date strings for `4–6` and `7–9`).
     - `General wellbeing`: `{"very well": 0.0, "generally well": 0.0, "slightly below par": 1.0, "poor": 2.0, "very poor": 3.0, "terrible": 4.0}`.
     - `Abdominal pain`: `{"none": 0.0, "mild": 1.0, "moderate": 2.0, "severe": 3.0}`.
     - `sex`: `{"male": 1.0, "female": 0.0}` (with `sex_is_missing` indicator).
   - Audit every categorical column the pipeline reads and write `micro_trace/reports/data_quality/categorical_parse_audit.csv` (`column, scope, n_total, n_non_null, n_parsed, n_nan, n_unmapped, unmapped_values`).
2. **Single-source covariates, shared path helper, `site_name`, & demographics JSON (`micro_trace/src/micro_trace/loading/__init__.py`, `micro_trace/src/micro_trace/c1/{cohort,features}.py`, `micro_trace/src/micro_trace/c2/lme_signatures.py`):**
   - Filter `_TR` technical replicates when extracting MGX read counts in `micro_trace/src/micro_trace/c1/cohort.py:extract_clinical_covariates_per_event` (`314-360`, matching `mgx_sid_map`, the visit-to-primary-MGX-sample map); persist cleaned covariates + `_is_missing` flags once in `micro_trace/reports/c1/c1_cohort_consecutive_0d.csv`, `micro_trace/reports/c1/c2_current_fc_cohort.csv`, and `micro-trace-data/processed/c1/visit_trajectory_store.csv.gz` for shared C1/C2 consumption.
   - Delete `_extract_metadata_covariates` and all raw-metadata reads from `micro_trace/src/micro_trace/c2/lme_signatures.py` (C2 consumes the cleaned Phase 2 tables only, eliminating silent `0.0` imputation and non-MGX medication drops).
   - Emit `micro_trace/reports/c1/cohort_demographics_and_flow.json` from `cohort.py` (subtype and `<18`/`>=18` demographics, IBD-only FC median/IQR, STROBE flow counts for Phase 7 `Table 1` and `Fig 1`).
   - Consolidate repo-root, raw-data, processed-data, and report-directory resolution into one shared helper in `micro_trace/src/micro_trace/loading/__init__.py` (reused across all Phase 3–8 entrypoints) with `strict=True` fail-fast `FileNotFoundError` validation.
   - In `micro_trace/src/micro_trace/c2/lme_signatures.py:fit_lme_single_feature` (`225-236`), dynamically dummy-encode observed `site_name` and `diagnosis` levels with `drop_first=True` (preventing exact `diag_CD + diag_UC == 1` multicollinearity on IBD-only under REML). In `micro_trace/src/micro_trace/c1/features.py:_extract_m1_features`, add train-fitted `site_name` one-hot encoding (`+ site_unknown_or_missing`) and an explicit `ibd_only: bool = True` constructor flag on `C1FeaturePipeline` (dropping zero-variance `diagnosis_nonIBD` when `ibd_only=True`).
3. **Guilds (`micro_trace/configs/guilds_v2.yaml`, frozen in Phase 1 Amendment 1):**
   - Freeze YAML schema (`guilds.<guild_id>: {type, name, aggregation: sum_then_log10, members: [{id, citation}]}` plus `derived_ratios: {guild_protective_vs_pathobiont_logratio: {numerator, denominator, pseudocount: 1e-5}}`), `sum_then_log10 = log10(sum_relab_0_to_1 + 1e-6)`, and exact token parsers (`col.split("|s__")[-1].strip()` for MetaPhlAn3 species; `col.split(":", 1)[0].strip()` for HUMAnN3 pathway IDs); delete substring matching (`micro_trace/src/micro_trace/c1/features.py:426-437`).
   - Deterministic curation rules (exact curated allowlist + per-member literature citations frozen verbatim in Phase 1 Amendment 1 so Phase 2 transcribes `guilds_v2.yaml` with zero ad-hoc choices): exclude uncharacterized `*_sp_*`/`*_CAG_*` species, non-human/animal-only taxa (`Enterococcus_asini`, `Veillonella_rodentium`, `Fusobacterium_equinum`), biosynthesis pathways in degradation guilds (`PWY-6145`), non-butanoate/propanoate/engineered/algal pathways in `fguild_scfa_butanoate`, peptidoglycan recycling (`PWY0-1261`), non-gut archaeal/yeast/amino-acid/chondroitin sulfur hits (`PWY-5304`, `PWY-821`, `PWY-5347`, `PWY-6572`), and broken `Subdoligranulum_`; test exact oxidative-stress MetaCyc IDs (`GLUTATHIONESYN-PWY`, `PWY-4081`, `DETOX1-PWY`, `DETOX1-PWY-1`) against HMP2 for the `>= 1` matched feature gate.
   - Derive all guild column lists dynamically from `guilds_v2.yaml` across `features.py` (including hardcoded v1 guild sites at `micro_trace/src/micro_trace/c1/features.py:586-588, 601-603, 1127-1133, 1209-1215`) and `c2`; update `micro_trace/reports/c1/c1_guild_definitions.csv`, `micro_trace/configs/c1_config.yaml` (`ibd_only_primary`, `guilds_v2_path`), and `micro_trace/tests/test_c1_features.py`.
4. **`M1`, `M1+seq`, `M1_traj`, & `M5` isolation (`micro_trace/src/micro_trace/c1/features.py:726, 991-1002, 1092-1105, 1350-1413`):**
   - Remove all 4 sequencing QC columns (`reads_filtered_log10`, `reads_filtered_is_missing`, `reads_human_frac`, `reads_human_is_missing`) from `_extract_m1_features` and expose them exclusively in `"M1+seq"` (`VALID_ARMS`).
   - Register `"M1_traj"` in `VALID_ARMS` combining clean `M1` with visit counters (`has_prior_visit`, `n_visits_up_to_index`, `days_since_first_visit`, `days_since_prev_visit`) and causal clinical/FC trajectories (`fc_log10`, `hbi`, `sccai`).
   - Move **both** `bray_curtis_from_prev_mgx` and `days_since_prev_mgx` (`features.py:1093`) out of `_extract_m2_taxonomic_block` (`M2`/`M4`) into `M5`.
   - Replace manual 8-attribute pipeline cloning for `arm == "M5"` (`features.py:1384-1398`) with a shared helper (or copy all fitted attributes including `site_name` categories, `ibd_only`, `seq_mean_`, and `seq_std_`).
5. **Arm gating for secondary `MicroTrace-Attn` (`micro_trace/src/micro_trace/c1/features.py:1460-1545`):**
   - Gate `build_causal_sequences` (`T = 1..t`) strictly to the two longitudinal trajectory arms (`M1_traj` and `M5`), raising `ValueError` for cross-sectional (`M1`, `M1+seq`, `M2`, `M3`, `M4`) and retired (`M0`, `B3`, `B4`, `M_guild`, `M_guild_delta`) arms.
   - Exact `seq_features` channels: `M1_traj` = `[fc_log10, hbi, sccai, fc_is_missing, hbi_is_missing, sccai_is_missing]` (6 clinical/FC channels); `M5` = all curated clinical + active `guilds_v2.yaml` + `shannon_species` channels. Exact `static_anchor` = `[fc_anchor, elapsed_days/100, age/50, is_cd, is_uc]` (5 dims when `ibd_only=True`; 6 dims with `+ is_nonibd` in all-participant sensitivity).
   - Define `current_omics` explicitly as the standardized arm-specific tabular vector returned by `self.transform(..., standardize=True)` at `features.py:1536`, fit and store train-only `seq_mean_`/`seq_std_` (floor `< 1e-12 -> 1.0`) in `C1FeaturePipeline.fit()` over `seq_mask == True` steps while keeping `_is_missing` flags and `seq_time_deltas` unscaled, and add unit tests asserting zero out-of-arm leakage across all 7 active arms.
6. **`MicroTrace-Attn` epoch refit & OOF pooling (`micro_trace/src/micro_trace/c1/{models,neural}.py`):**
   - Record unrounded `self.best_epoch_` in `MicroTraceAttnTrainer.fit`; select `best_epoch_` on `inner_pipe` (`seq_inner_train`/`seq_inner_val`), then refit a fresh `MicroTraceAttnTrainer` on 100% of the outer training fold (`fold_pipe` `seq_f_train`) using fixed `CosineAnnealingLR(T_max=35)` stopped at `best_epoch_` before scoring `fold_pipe` `seq_f_val` (preventing the `80% vs 100%` prevalence feature-dimension mismatch). Retain `use_inner_val: bool = True` raising `ValueError` if `False`.
   - Compute all primary metrics on pooled OOF predictions in `micro_trace/src/micro_trace/c1/run_c1_v2.py` (Phase 3); retire `run_c1_model_benchmark` from primary use.
7. **Grouped inner CV & leakage removal (`micro_trace/src/micro_trace/c1/models.py:254-272`, `micro_trace/src/micro_trace/c3/conformal.py:92-160`):**
   - Replace pre-CV scaling + `ElasticNetCV`/`RidgeCV` with `GridSearchCV(Pipeline([("scaler", StandardScaler()), ("model", ElasticNet/Ridge())]), ..., cv=GroupKFold(n_splits=min(3, n_unique_pids)))` passing `groups=p_tr` so `StandardScaler` fits inside every inner split (safe KFold fallback only when synthetic tests pass `< 2` unique participants).
   - Update `conformal.py` with inner-fold `StandardScaler`, deterministic shuffled 3-fold residual-scale cross-fitting, `expm1` + `sigma_floor`, renamed key `"U2_locally_weighted_oof_conformal"`, `consent_age`/`site_name` forwarding into `meta_va`, and a default tabular adapter so existing `test_c3_uncertainty.py` tests keep passing at Gate 2. (Phase 5 integrates the `§5.5` C1-v2 raw-data adapter in `run_c3_v2.py`; Phase 8 `webapp/export.py` reuses Phase 5's conformal adapter and retires `simulator.py`'s duplicate loop.)
8. **Trajectory variable transforms (`micro_trace/src/micro_trace/c1/features.py:131-144, 670-686, 1278, 1731-1743`):**
   - Compute causal velocity strictly from prior-visit intervals: `_velocity = _delta / dt_prev_var` where `dt_prev_var = max((curr_date - prev_date_var).days, 1.0)` (NEVER `elapsed_days`, which is the future forecast horizon).
   - Enumerate exact `M5` trajectory suffixes (`prev, delta, velocity, roll_mean, roll_std, roll_min, roll_max, roll_slope` + `top_species_for_delta_`/`top_pathways_for_delta_`), restricting `_logratio = log10((curr + 1.0) / (prev + 1.0))` **strictly** to `{"hbi", "sccai", "shannon_species"}` and omitting `_logratio` for `fc_log10` plus all dynamically active `guilds_v2.yaml` log/ratio variables; split `state_features_per_variable` by scale in `micro_trace/reports/c1/c1_feature_audit.json`.
9. **Persistence directional accuracy & `B0` (`micro_trace/src/micro_trace/c1/models.py:136-140, 794-834, 1075, 1242, 1249, 1277`):**
   - Return `None` (`null` in JSON, `""`/`"N/A"` in CSV) from `compute_directional_accuracy` when `len == 0`, `not np.any(nonzero_mask)` (`models.py:136-137`), `np.all(np.abs(delta_pred) <= tol)`, or for `Persistence`; guard `None` in `models.py:1242, 1249`; evaluate `B0` strictly out-of-fold; compute persistence MAE dynamically (removing hardcoded `0.2687`); and update `micro_trace/tests/test_c1_models.py:52-64` (`is None`).
10. **JSON serialization (`micro_trace/src/micro_trace/loading/__init__.py`, `micro_trace/src/micro_trace/c3/conformal.py`, all active JSON writers):**
    - Add a shared `safe_json_dump` helper inside `micro_trace/src/micro_trace/loading/__init__.py` (`bool`/`np.bool_` before `int`, non-finite floats -> `None`, `allow_nan=False`), apply across all C1/C2/C3/evaluation/reporting/webapp JSON writers, and keep `float("inf")` internally at `conformal.py:229` so `<= tau` comparisons stay safe (`mean_train_tau` converted to `None` strictly at `conformal.py:292`).
11. **Tests (`micro_trace/pyproject.toml`, `micro_trace/tests/`):**
    - Add optional `reports_dir: Path | None = None` to `micro_trace/src/micro_trace/c1/cohort.py:build_c1_cohorts`; register `requires_raw_data` under `[tool.pytest.ini_options]` markers in `micro_trace/pyproject.toml`.
    - Refactor `test_c1_cohort.py` (`tmp_path` + `@pytest.mark.requires_raw_data`); update `test_c1_features.py` (7 active arms, dynamic `guilds_v2.yaml`, `@pytest.mark.requires_raw_data` on disk test, update `run_c1_feature_audit` to the 7 active arms); update `test_c1_models.py` (drop archived `trials_combinations`/`subtype_models` tests, remove top-level `import torch`, guard neural tests with `pytest.importorskip("torch")`); update `test_c2_signatures.py` (drop archived `cross_omic_attention` and `run_5fold_stability_selection` tests); update `test_c3_uncertainty.py:101, 104, 146` (`U2_locally_weighted_oof_conformal`); and add `pytest.importorskip("fastapi")` + `@pytest.mark.requires_raw_data` in `test_webapp.py`.
12. **Environment, `c1/neural.py` extraction, & archived v1 modules (`micro_trace/pyproject.toml`, `micro_trace/uv.lock`, `micro_trace/src/micro_trace/{archive,c1,c2,c3}/`):**
    - Lock dependencies via **`micro_trace/uv.lock`** (`uv`); declare core runtime dependencies (`statsmodels`, `joblib`) and optional extras (`[dev]` for `pytest`, `[neural]` for `torch`, `[webapp]` for `fastapi`/`uvicorn`/`httpx`).
    - Extract `ContinuousTimeEmbedding`, `MicroTraceAttn`, and `MicroTraceAttnTrainer` into `micro_trace/src/micro_trace/c1/neural.py` (lazy-imported only when running `MicroTrace-Attn`) so `c1/models.py`, `c2`, `c3`, and `webapp` import with zero `torch` dependency.
    - Archive all retired v1 scripts (`micro_trace/src/micro_trace/c1/{benchmark_delta,trials_combinations,subtype_models}.py`, `micro_trace/src/micro_trace/c2/{cross_omic_attention,run_c2,subtype_stratified}.py`, `micro_trace/src/micro_trace/c3/run_c3.py`) under `micro_trace/src/micro_trace/archive/` (creating `archive/__init__.py`), delete `run_5fold_stability_selection` (`micro_trace/src/micro_trace/c2/lme_signatures.py:400-562` and `_pairwise_jaccard` `:386-397`), and remove their exports/imports from `micro_trace/src/micro_trace/c2/__init__.py`.
    - Lock deterministic CPU execution for `MicroTrace-Attn` (`device = torch.device("cpu")`, `random.seed`, `np.random.seed`, `torch.manual_seed`, `torch.use_deterministic_algorithms(True)`, seeded `DataLoader` `Generator`).
13. **C2 stratified streaming & 1D REML (`micro_trace/src/micro_trace/c2/lme_signatures.py`, Phase 4 `micro_trace/src/micro_trace/c2/run_c2_v2.py`):**
    - Stream-filter `products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz` resolved via `verify_raw_mgx_files(cfg)["mgx_pathways_v3"]` inside Phase 4 `RQ2b` for `RQ2a` hits only (`pathway|species`, raw `CPM`, zero C1 dense cache).
    - Upgrade `fit_lme_single_feature` (`micro_trace/src/micro_trace/c2/lme_signatures.py:204-342`, preserving `beta`/`p_value`/`fdr_bh` schema) to exact 1D scalar profile-REML cross-checked to `< 1e-6` against `statsmodels.MixedLM(reml=True)`.

### 5.7 Clinical facts and Phase 0 audits

- **Phase 0 open audits (before Amendment 1 & re-runs):**
  - **FC assay:** establish kit, units (`fecalcal` vs `fecalcal_ng_ml`), and limits of quantification from [ibdmdb-protocols](https://github.com/ibdmdc/ibdmdb-protocols). The maximum observed value is `493.7 µg/g`; if an upper limit near `500` exists, pre-specify censored sensitivity analyses in Amendment 1 (`§9`).
    - **Result (2026-11-22):** kit documented (Lloyd-Price 2019 Methods: "QUANTA Lite Calprotectin ELISA (Inova Diagnostics 704770)"); units for `fecalcal` vs `fecalcal_ng_ml` and any quantification limit are **not documented** in the reachable sources (the `ibdmdb-protocols` GitHub URLs return 404; `ibdmdb.org/protocols` has no calprotectin protocol), so an upper limit near `500` is **unverified**. Observed on non-test participants: `529` events, min `3.45`, max `493.7`, `1` event `>= 490`, `3` `>= 450`, no pile-up at the maximum; `fecalcal_ng_ml` has `100` rows, max `446.5`. Details: `docs/project_notes/key_facts.md` section 9.
  - **Medication availability & transition audit (`P1-09`):** inspect which non-MGX `data_type` rows in HMP2's long-format metadata hold `Prednisone`, `Remicade (Infliximab)`, and `Humira (Adalimumab)` (`micro_trace/reports/feasibility/feature_availability.csv:51-53` shows `0` non-null `metagenomics` rows / `505` non-MGX clinical/biopsy/serology rows), search the 490 metadata columns for `5-ASA`/mesalamine fields, remove absent keys (`Cimzia`, `Azathioprine`, `Mercaptopurine`, `micro_trace/reports/feasibility/data_quality_issues.csv:2-4`) for removal from `micro_trace/configs/schema_mapping.yaml` in Phase 2 (Phase 0 stays read-only for pipeline configs), and check whether documented medication start/stop transitions occur between consecutive pairs to trigger conditional `P1-09` (sensitivity excluding or stratifying inter-visit medication-change pairs) in Phase 3 or formally close `P1-09` in Phase 1 Amendment 1.
    - **Result (2026-11-22):** the metadata has `490` columns (not `713`). `Prednisone`, `Remicade (Infliximab)`, `Humira (Adalimumab)` and all `5-ASA`/mesalamine fields are non-null only on `505` undated rows (`serology` `210`, `methylome` `209`, `host_genome` `86`; `0` on `metagenomics`, `0` with `date_of_receipt`), so they cannot show transitions. Dated `Antibiotics`/`Immunosuppressants` show `26`/`33` transitions (`57` pairs combined, matching the cohort column) across the `286` IBD dev pairs: **trigger conditional `P1-09` sensitivity in Phase 3** (do not close). `Cimzia`, `Azathioprine`, `Mercaptopurine` are name mismatches (`Cimzia (Certlizumab)`, `Azathioprine (Imuran, Azasan)`, `Mercaptopurine (Purinethol, 6MP)`, each `505` non-null): rename the keys in Phase 2 rather than remove them. Details: `docs/project_notes/key_facts.md` section 9.
- **Established cohort facts (to disclose in Amendment 1 & Phase 7):**
  - **Event date:** `date_of_receipt` (lab receipt), not collection date; shipping/intake lag jitter affects `elapsed_days` and causal `_delta / dt_prev_var` velocities.
  - **Control group:** HMP2 `nonIBD` participants are symptomatic referrals in whom IBD was ruled out, not healthy controls.

### 5.8 Alternatives considered

- **Shared evaluation & design (`§5.2`):**
  - *Nested CV across all `69` IBD participants without a locked test partition:* Rejected to preserve one untouched held-out test confirmation (`§6`).
- **C1 forecasting (`§5.3`):**
  - `TabPFN v2` (Hollmann et al., *Nature* 2025): Rejected (`RD-2`) due to its 500-feature cap (violated by `M4`/`M5`), i.i.d. in-context assumption across clustered visits, and extra dependency/license overhead on `N = 56` IBD where clean `MicroTrace-Attn` provides the temporal-attention comparison.
  - *`level`-mode `ElasticNet` re-runs and direct `M2–M5` classifiers:* Rejected because `level`-mode `ElasticNet` already lost to persistence by `+0.04` MAE (`0.3093` vs `0.2687`) and only `23` new flares / `32` rises exist in IBD dev (`<0.2` events per feature in `M2`–`M5`).
  - *Mixed-effects `AR(1)` baseline:* Excluded to avoid Nickell dynamic-panel bias when conditioning on lagged `y_index`.
  - *Retaining `M_guild`/`M_guild_delta` & `B3`/`B4` as primary headline arms:* Rejected because `M_guild`/`M_guild_delta` were post-hoc `Trial 2` constructs on corrupted v1 guilds (`ADR-011`) and `B3`/`B4` omit clinical anchor FC (`MAE 0.467–0.492`).
- **C2 signatures (`§5.4`):**
  - *External R/`Bioconductor` `MaAsLin2` & R `lmerTest`/`CR2` bridge:* Rejected to preserve a single pure-Python lock file; non-CLR `log10(relab + 1e-6)` tests normalization sensitivity, while LOO and `100` half-samples screen out single-participant leverage and unstable hits.
  - *Mundlak / random-intercept dynamic panel for `RQ2c`:* Rejected due to short-`T` (`~5.1` pairs/participant) Nickell bias when conditioning on `y_index`.
  - *Compositional tools (`ANCOM-BC2`, `LinDA`, `ALDEx2`):* Not chosen as primary because within/between random-intercept REML accommodates unbalanced repeated measures directly alongside `non-CLR` and pseudocount sweeps.
- **C3 uncertainty (`§5.5`):**
  - *Barber et al. (2021) `CV+` re-implementation:* Rejected in favor of accurately naming the existing participant-grouped OOF cross-conformal method and avoiding multi-model test-set refit ambiguity.
  - *`CQR` and 3-class conformal prediction sets:* Rejected because 5th/95th quantile estimation on `~228` training pairs per fold yields `~11` tail samples, and 3-class sets overlap with `RQ3a` cutoff-spanning share and `RQ3b` probabilities.
  - *`RF` tree-spread inside `σ̂(x)`:* Rejected because `docs/project_notes/key_facts.md:234` verified `0.078` cross-platform/sklearn-version drift in `U2` bounds (`A1-F10` Spearman `0.06–0.13`).
  - *Single random draw / Dunn, Wasserman & Ramdas (2022) 100-resample pooling:* Rejected in favor of deterministic `1/m_p` weighted CDF (`conformal.py:38-64`) using all `286` pairs without single-draw variance or 100x runtime overhead.

## 6. Governance

- **Scope of the freeze.** Amendment 1 freezes the *science*: research questions and tiers, estimands, populations, comparators, model families, the confirmatory family and multiplicity rule, the selection and conclusion rules, the guild member allowlist, and the test-set rule. It does not freeze implementation details (function names, file paths, code line references), which stay in this plan and will shift during Phase 2. Changing how frozen content is implemented needs no amendment; changing the frozen content does, and is logged as a dated deviation.
- **Protocol Amendment 1** (dated, before any analysis code changes or re-runs, aligned with Gate 1) records:
  - the new research questions and tiers (`§4`)
  - IBD-only primary population
  - the `LAD AR(1)` and `LAD AR(1)+horizon` comparators
  - the secondary clinical endpoints (`RQ1b`, `RQ1d`)
  - the final-model selection rule (`§5.2`)
  - the removal of `C4` and cross-omic attention
  - every deviation from v1.1 ([Appendix B](#appendix-b-deviations-from-protocol-v11-to-disclose-in-amendment-1))
- **Test-set rule:**
  - The test set is opened once for primary evaluation, after Phase 6 freeze.
  - Every model, threshold and calibration is fixed before opening.
  - Results are reported whatever they show.
  - Any re-run after opening (e.g., if a bug is uncovered post-freeze per `§9.1`) is labeled `post hoc`.
- **Project memory** (per `CLAUDE.md` and `AGENTS.md`):
  - `ADR-016` (reframe + locked `RD-1`–`RD-5`), `ADR-017` (guild v2), and `ADR-018` (`C3` redesign) in `docs/project_notes/decisions.md`.
  - Bugs in `docs/project_notes/bugs.md`.
  - Progress in `docs/project_notes/issues.md`.
  - Status and Decision Log (`D-016+`) in `MICRO_TRACE_Project_Tracker.md` / `.xlsx`.
- **Corrections:** previously reported numbers that turn out wrong are corrected in the report and in `docs/project_notes/key_facts.md`, with a dated note; never silently overwritten.

## 7. Decisions

Reframe decisions are prefixed `RD-1`–`RD-5` to avoid colliding with `D-001`–`D-015` in `MICRO_TRACE_Project_Tracker.md` (they map to `ADR-016` in `docs/project_notes/decisions.md` and tracker rows `D-016+` in `MICRO_TRACE_Project_Tracker.{md,xlsx}`, entered in **Phase 0**).

**Owner-Agreed Decisions (2026-11-22; formally entered into project memory at Phase 0):**

- **`RD-1` (One paper: C1 + C2 + C3):** Combine forecasting (`C1`), within-participant discovery (`C2`), and conformal uncertainty (`C3`) into a single manuscript.
  - *Alternative rejected:* Two separate papers (`C2` biology vs `C1+C3` methods) -> rejected because `C1` forecasting, `C2` concurrent coupling, and `C3` cutoff-spanning uncertainty form one coherent scientific argument on the same HMP2 visits (`N = 56` IBD).
- **`RD-2` (Secondary neural model - locked):** Retain `MicroTrace-Attn` strictly as a secondary temporal-attention neural comparison on longitudinal trajectory arms (`M1_traj`, `M5`; `§5.3`, `Δy`) with mandatory Phase 2 arm-gating (`§5.6` item 5), inner-epoch refit (`§5.6` item 6), and deterministic CPU PyTorch settings (`§5.6` item 12), excluded from primary `final_model.json` winner selection; drop `TabPFN v2` (rationale in `§5.8`).
  - *Alternatives rejected:* (a) Headline status or primary winner eligibility for `MicroTrace-Attn` -> rejected because `56` IBD dev participants cannot support deep temporal attention without overfitting, `C3` and `webapp/` remain `torch`-free (`§5.2`), and prior leak-free inner-split `MicroTrace-Attn` MAE (`0.2643`) was worse than `LAD AR(1)` (`0.2622`); (b) keeping `TabPFN v2` -> rejected per `§5.8`; (c) dropping both models -> rejected so the manuscript includes a leak-free temporal-attention comparison.
- **`RD-3` (Venue route - *Provisional; pending mentor confirmation*):** No fixed target journal prior to results; pursue a staged route: (1) preprint (`medRxiv`, `bioRxiv`, or `arXiv q-bio/cs.LG`), then (2) a peer-reviewed venue (`ML4H` Findings, `CHIL`, `IEEE BIBM`, `ACM BCB`; sound-science journals `PLOS ONE`, `Scientific Reports`, `BMC Bioinformatics`, `Frontiers in Microbiology`; or higher-tier clinical journals `npj Digital Medicine`, `Gut Microbes` contingent on clinical co-authorship). Seek a clinical co-author and statistical review of `C1`/`C3` inference.
  - *Alternative rejected:* Fixed journal target (`Microbiome`, `npj Digital Medicine`, or `Gut Microbes`) prior to Phase 6 test results -> rejected because locking a venue before locked evaluation risks desk-rejection mismatch or framing bias.
- **`RD-4` (Pediatric and adult reporting):** Report children (`<18` at consent, `26` IBD dev participants / `123` pairs) and adults (`>=18`, `30` IBD dev participants / `163` pairs) separately as subgroup metrics within the same primary models.
  - *Alternative rejected:* Adult-only primary cohort or separate pediatric/adult models -> rejected because excluding `46%` of participants leaves only `30` adult IBD dev participants, halving statistical power while losing pediatric generalizability.
- **`RD-5` (Web app - locked):** Keep `web/` as a research demonstration with rewritten copy matching manuscript evidence, a visible `research-use-only, not for clinical decisions` banner, removal of the `"attention"` 3D chapter and all `C4` placeholder copy, live `/api/simulate` binding to the frozen final `C1` model (`final_model.json`, selected in Phase 3) with sliders adapted to that winner's active low-dimensional inputs (zero dead sliders), and `web/public/data/site_data.json` restricted to anonymized/relative-day `56` IBD dev records plus `13` count-only IBD test stubs (full Phase 8 contract in `§8.2`).
  - *Alternative rejected:* Taking the web app offline indefinitely, retaining disconnected microbiome sliders if a clinical/`AR(1)` model wins, or exposing raw HMP2 study IDs -> rejected to communicate cohort/conformal findings accurately while avoiding model-UI mismatch and reducing direct-identifier exposure (stripping HMP2 participant IDs and exact calendar dates while acknowledging derived trajectories remain linkable to open-access HMP2 metadata).

## 8. Plan with checklist

### 8.1 Target scope and file boundary (repo-root relative)

| Phase | Create | Modify | Delete / Retire |
| --- | --- | --- | --- |
| **Phase 0** | `docs/audits/{MICRO_TRACE_PreSubmission_Audit,MICRO_TRACE_Second_Audit}_2026-11-21.md` | `docs/project_notes/{bugs,decisions,key_facts,issues}.md`, `docs/MICRO_TRACE_Reframe_Plan.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | — |
| **Phase 1** | `docs/MICRO_TRACE_Protocol_Amendment_1.md` | `docs/project_notes/issues.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}`, `CLAUDE.md`, `AGENTS.md` | — |
| **Phase 2** | `micro_trace/configs/guilds_v2.yaml`, `micro_trace/uv.lock`, `micro_trace/reports/data_quality/categorical_parse_audit.csv`, `micro_trace/reports/c1/cohort_demographics_and_flow.json`, `micro_trace/src/micro_trace/c1/neural.py`, `micro_trace/src/micro_trace/archive/{__init__,benchmark_delta,trials_combinations,subtype_models,cross_omic_attention,run_c2,subtype_stratified,run_c3}.py` | `micro_trace/pyproject.toml`, `micro_trace/configs/{c1_config,schema_mapping}.yaml`, `micro_trace/src/micro_trace/loading/__init__.py`, `micro_trace/src/micro_trace/c1/{cohort,features,models}.py`, `micro_trace/src/micro_trace/c2/{__init__,lme_signatures}.py`, `micro_trace/src/micro_trace/c3/conformal.py`, `micro_trace/tests/{test_c1_cohort,test_c1_features,test_c1_models,test_c2_signatures,test_c3_uncertainty,test_webapp}.py`, `micro_trace/reports/c1/*`, `micro-trace-data/processed/c1/*`, `docs/project_notes/{key_facts,decisions,issues}.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | Delete `micro_trace/src/micro_trace/c1/features.py:426-437` substring matcher; delete `micro_trace/src/micro_trace/c2/lme_signatures.py:386-562` (`_pairwise_jaccard`, `run_5fold_stability_selection`) & `:44-85, 101-107, 138-143` (`_extract_metadata_covariates` & silent zero-fills); remove `run_5fold_stability_selection` & `cross_omic_attention` exports in `micro_trace/src/micro_trace/c2/__init__.py`; archive legacy C1/C2/C3 runners into `micro_trace/src/micro_trace/archive/` |
| **Phase 3** | `micro_trace/src/micro_trace/c1/run_c1_v2.py`, `micro_trace/tests/test_c1_v2.py`, `micro_trace/reports/c1_v2/{final_model.json,c1_oof_predictions.csv.gz,c1_benchmark_summary.json}` | `micro_trace/src/micro_trace/c1/models.py`, `docs/project_notes/issues.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | Retire `micro_trace/src/micro_trace/c1/models.py:run_c1_model_benchmark` from primary execution |
| **Phase 4** | `micro_trace/src/micro_trace/c2/run_c2_v2.py`, `micro_trace/tests/test_c2_v2.py`, `micro_trace/reports/c2_v2/*` | `micro_trace/src/micro_trace/c2/lme_signatures.py`, `docs/project_notes/issues.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | — |
| **Phase 5** | `micro_trace/src/micro_trace/c3/run_c3_v2.py`, `micro_trace/tests/test_c3_v2.py`, `micro_trace/reports/c3_v2/*` | `micro_trace/src/micro_trace/c3/conformal.py`, `docs/project_notes/{decisions,issues}.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | — |
| **Phase 6** | `micro_trace/src/micro_trace/evaluation/{__init__,run_locked_test}.py`, `micro_trace/tests/test_locked_test.py`, `micro_trace/reports/freeze_manifest.json`, `micro_trace/reports/test_v2/*` | `docs/project_notes/issues.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | — |
| **Phase 7** | `micro_trace/src/micro_trace/reporting/build_manuscript_assets.py`, `micro_trace/tests/test_reporting_v2.py`, `docs/manuscript/manuscript.md`, `docs/manuscript/checklists/{TRIPOD_AI,STORMS,STROBE}.md`, `docs/manuscript/{tables,figures}/*` | `docs/project_notes/{key_facts,issues}.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}`, `micro_trace/reports/MICRO_TRACE_C1_C2_C3_{Research,Simple_English}_Report.md` (superseded banner) | — |
| **Phase 8** | — | `web/src/content/story.js`, `web/src/dom/Simulator.jsx`, `web/src/App.jsx`, `web/src/world/{chapters,store,data}.js`, `web/src/world/sets/{MicrobeSet,ArenaSet,GISet,MucosaSet}.jsx`, `micro_trace/src/micro_trace/webapp/{export,simulator,api}.py`, `micro_trace/tests/test_webapp.py`, `micro_trace/reports/webapp/{simulator_bundle.joblib,export_audit.json}`, `web/public/data/site_data.json`, `docs/project_notes/issues.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | Remove C4 placeholder, `"attention"` chapter, unused microbiome sliders when clinical/`AR(1)` wins, duplicate conformal code in `micro_trace/src/micro_trace/webapp/simulator.py`, and raw participant IDs/exact calendar dates in `web/public/data/site_data.json` |
| **Phase 9** | `README.md` (repo root), `micro_trace/reports/reproducibility_manifest.json`, `SHA256SUMS.txt` (repo root), `docs/manuscript/cover_letter.md` | `micro_trace/README.md`, `docs/project_notes/issues.md`, `MICRO_TRACE_Project_Tracker.{md,xlsx}` | — |

### 8.2 Phases

Effort is in working days for one researcher, with the existing code base. Dependent phases cannot start before their prerequisite gate passes. Every gate includes updating `docs/project_notes/issues.md` and `MICRO_TRACE_Project_Tracker.{md,xlsx}`.

#### Phase 0 — Decisions, metadata audit, and housekeeping (1 day)

- [ ] Confirm owner-agreed decisions `RD-1` to `RD-5` (`RD-3` provisional pending mentor review); log `ADR-016` in `docs/project_notes/decisions.md` and `D-016+` rows in `MICRO_TRACE_Project_Tracker.{md,xlsx}`.
- [x] Run the read-only `§5.7` metadata audit: establish FC assay units/LOQ, inspect which non-MGX `data_type` rows hold `Prednisone`, `Remicade (Infliximab)`, and `Humira (Adalimumab)` plus any `5-ASA`/mesalamine fields, search for documented longitudinal medication start/stop transitions between consecutive pairs (determining conditional `P1-09` execution vs closure), list absent keys (`Cimzia`, `Azathioprine`, `Mercaptopurine`) for removal from `micro_trace/configs/schema_mapping.yaml` in Phase 2 (no pipeline-config edits before Gate 1), record verified disposition in `docs/project_notes/key_facts.md`, and update `docs/MICRO_TRACE_Reframe_Plan.md` with those verified facts. (done 2026-11-22: kit documented, units/LOQ not documented, max `493.7`; medication history fields undated; `P1-09` triggered for Antibiotics/Immunosuppressants; schema keys are renames; see `key_facts.md` section 9.)
- [ ] Verify the saved audits at `docs/audits/MICRO_TRACE_PreSubmission_Audit_2026-11-21.md` and `docs/audits/MICRO_TRACE_Second_Audit_2026-11-21.md` against `Appendix A` (both files saved 2026-11-22; not yet committed).
- [x] Reconcile `docs/project_notes/bugs.md` against `Appendix A` (done 2026-11-22, uncommitted): `10` second-audit entries at lines `181–239`; `4` further entries at lines `241–264` (C2 covariate zero-fill/median-imputation, currently low-impact on MGX rows; C2 future-FC dynamic-panel bias; outcome-conditioned `future_fc` audit in `conformal.py:316-320`; `le14d` index-FC zero-fill on `166` of `611` pairs at `features.py:915`, audit entry only because `<=14d` is dropped per `Appendix B`); `bugs.md:224` corrected to Current-FC.
- [ ] Create git branch `reframe-v2` (created 2026-11-22) and commit the baseline state (plan, `docs/audits/`, `bugs.md`; commit pending).

**Gate 0:** `ADR-016` (`RD-1`, `RD-2`, `RD-4`, `RD-5`) and `D-016+` recorded; `§5.7` metadata/LOQ/medication-transition disposition verified in `key_facts.md`; `docs/audits/` verified; `bugs.md` reconciled; issues/tracker updated.

#### Phase 1 — Protocol Amendment 1 (1 day)

- [x] (done 2026-11-23: v1.0 frozen, owner-approved Gate 1, commit 74877d6; 48-member cited guild allowlist) Write `docs/MICRO_TRACE_Protocol_Amendment_1.md`: research questions/tiers (`§4`), IBD-only primary population, verified covariates, LOQ sensitivity rule, & conditional `P1-09` disposition from Phase 0, verbatim frozen `guilds_v2.yaml` species/pathway member allowlist with per-member citations, locked `§5.3`–`§5.5` comparators/estimators, `§4.2` confirmatory family + Holm rule, `§5.4` Wald-`t` df rule, `§5.2` selection & test-scoring rules, and all `Appendix B` exclusions/additions. Per `§6` scope of the freeze, write the science only: no code line references or function names in the Amendment.
- [x] (done 2026-11-23, commit 32e6c8a) Update `CLAUDE.md` and `AGENTS.md` project overviews to the `C1–C3` scope (`C4` deferred).

**Gate 1:** Amendment 1 dated and committed *before* any analysis code changes, with frozen `guilds_v2` member allowlist and `P1-09` disposition; zero open `A or B` forks remain in `§5`; issues/tracker updated.

#### Phase 2 — Data-layer fixes and guild curation (3.5 days)

- [x] (done 2026-11-23, Gate 2) Run the categorical parse audit across all metadata columns read by the shared `schema_mapping.yaml` helper and fix every non-null unmapped value (`§5.6` item 1).
- [x] (done 2026-11-23, Gate 2) Implement Phase 2 fixes (`§5.6` items 2–12 plus `lme_signatures.py` 1D REML core upgrade in `§5.6` item 13: single-source cleaned cohort/visit tables omitting `_extract_metadata_covariates` from `c2`, `cohort_demographics_and_flow.json`, shared path helper & `safe_json_dump` in `loading/__init__.py`, `site_name` + `ibd_only`, `M1`/`M1+seq`/`M1_traj`/`M5` isolation moving both `bray_curtis_from_prev_mgx` and `days_since_prev_mgx` to `M5`, causal `_delta / dt_prev_var` velocity, `c1/neural.py` extraction + arm gating + `best_epoch_` refit + deterministic CPU, `GridSearchCV(Pipeline(...))` inner CV, `conformal.py` inner-fold scaling & renamed `U2`, `compute_directional_accuracy` returning `None`, and archiving retired v1 C1/C2/C3 scripts into `archive/`), updating `micro_trace/tests/{test_c1_cohort,test_c1_features,test_c1_models,test_c2_signatures,test_c3_uncertainty,test_webapp}.py`.
- [x] (done 2026-11-23, Gate 2) Transcribe Amendment 1's frozen member allowlist into `micro_trace/configs/guilds_v2.yaml` (`>= 1` HMP2 feature gate), update `micro_trace/configs/c1_config.yaml`, and record `ADR-017` in `docs/project_notes/decisions.md`.
- [x] (done 2026-11-23, Gate 2) Rebuild cohorts, visit store, demographics JSON, and feature/omics caches via `uv run python -m micro_trace.c1.cohort` and `uv run python -m micro_trace.c1.features --force-recompute` (executed inside `micro_trace/`).
- [x] (done 2026-11-23, Gate 2) Generate `micro_trace/uv.lock` and run clean-environment test suites for both `uv sync --extra dev` (`torch`-free verification) and `uv sync --extra dev --extra neural` (`uv run pytest -m "not requires_raw_data"`). Record test counts and outputs.

**Gate 2:** Clean `uv.lock` environment passes all core (`torch`-free) and `[neural]` tests (`exit 0`); arm-gating test verifies zero out-of-arm features across all 7 active arms (`M1`, `M1+seq`, `M1_traj`, `M2`–`M5`); `micro_trace/reports/data_quality/categorical_parse_audit.csv` shows `n_unmapped == 0` for non-null values; issues/tracker updated.

#### Phase 3 — C1 re-run on dev CV (4 days)

- [x] Implement `§5.3` nested family selection (outer 5 folds → middle `GroupKFold(3)` family choice → inner grouped `GridSearchCV` hyperparameters) with its split-isolation and synthetic-selection unit tests in `micro_trace/tests/test_c1_v2.py`.
- [x] Implement baselines (`B0`, `Persistence`, `LAD/OLS AR(1)`, `LAD/OLS AR(1)+horizon`), primary tabular families (`ElasticNet`, `QuantileRegressor(0.5)`, `HGB` L2 & L1 via `GridSearchCV` inner CV), secondary comparisons (`RandomForest`, `MicroTrace-Attn` on `M1_traj` and `M5`), and key-comparator `§5.3` Platt residual probabilities in `micro_trace/src/micro_trace/c1/run_c1_v2.py` (with unit tests in `micro_trace/tests/test_c1_v2.py` covering `QuantileRegressor`, `LAD AR(1)`, cluster bootstrap, `1/m_p` OOF MAE sensitivity, and `<= min_oof_mae + 0.002` selection).
- [x] Run all 7 arms (`M1`, `M1+seq`, `M1_traj`, `M2`–`M5`) across `56` IBD-only primary and `75` all-participant sensitivity cohorts (plus conditional `P1-09` medication-transition sensitivity if triggered by Phase 0); save `micro_trace/reports/c1_v2/c1_oof_predictions.csv.gz`.
- [x] Run participant-bootstrap paired `ΔMAE`, `1/m_p` OOF MAE sensitivity (`A1-F13`), `RQ1b`, `RQ1c`, and `RQ1d` analyses per `§5.3` (applying the `§5.2` `<10` stratum rule).
- [x] Apply the `§5.2` `torch`-free primary selection rule and commit `micro_trace/reports/c1_v2/final_model.json` (`model_id`, `arm`, `family`, `target_mode`, `oof_mae`, `bootstrap_ci_95`, `selected_by_tiebreak`, `hyperparameters`).

**Gate 3:** All primary and secondary candidate models and `§5.3` metrics are reported; every C1 number traces to an OOF file and cluster-bootstrap CI (subject to the `§5.2` `<10` stratum rule); `torch`-free `final_model.json` committed; `test_c1_v2.py` passes; issues/tracker updated.

#### Phase 4 — C2 re-analysis (4 days)

- [x] `RQ2a`: primary pure-Python 1D scalar profile-REML (`cross-checked to < 1e-6` against `statsmodels.MixedLM(reml=True)`) on `56` IBD dev participants per `§5.4`, with Wald-`t` (`df = G − p_between`) `p_within` and BH-FDR on `p_within`.
- [x] Robustness (`§5.4`): pseudocount + global-`min_pos` Martín-Fernández multiplicative + non-CLR `log10(relab + 1e-6)` sweeps, LOO (`56` drops), `75` all-participant sensitivity, and `50` complementary participant-split pairs (`100` stratified half-samples).
- [x] `RQ2b`: stream-filtered `products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz` (`verify_raw_mgx_files(cfg)["mgx_pathways_v3"]`) `pathway|species` contributions for each `RQ2a` pathway hit per `§5.4`. — not run: 0 RQ2a pathway hits (scope record `reports/c2_v2/rq2b/`).
- [x] `RQ2c` exploratory: population-averaged main-effects and `feature_t:diagnosis` interaction `GEE` models (`§5.4`, `>= 3` non-zero cluster floor, logged `cov_type="robust"` fallback), plus `B = 2,000` vectorized OLS participant-label permutation test; add `micro_trace/tests/test_c2_v2.py` (single-visit `x_within=0`, 1D REML vs `MixedLM` parity, `|unclassified` handling, GEE cluster sorting & fallback).
- [x] Move C2 `nonIBD` and C2 subtype-stratified results to the supplement with explicit caveats (`nonIBD` current-FC LOO `H4009` collapse `103 -> 2`, exploratory status, small subtype sample sizes).
- [x] Literature check of every reported primary hit: supporting or contradicting references (e.g., *Dialister invisus* vs Joossens et al., 2011).

**Gate 4:** Each primary hit has an effect size, CI, FDR, non-CLR/pseudocount robustness status, LOO minimum, and literature note; `RQ2b`, `RQ2c`, and subsampling outputs saved; `test_c2_v2.py` passes; issues/tracker updated.

#### Phase 5 — C3 rebuild (2.5–3 days)

- [x] Wrap the **frozen final C1 model only** via the `§5.5` raw-data C1->C3 adapter (`U0`, deterministic `GridSearchCV(Pipeline([("scaler", StandardScaler()), ("ridge", Ridge())]))` `U2` with runner-level `Spearman(σ̂, |e|) >= 0.2` drop gate, `U1` diagnostic, `1/m_p` weighting uniformly primary) plus persistence reference on accepted subsets in `micro_trace/src/micro_trace/c3/run_c3_v2.py`.
- [x] Extend `conformal.py:compute_subgroup_calibration_audit` for `age`, `site`, `index_fc`, `diagnosis`, and retrospective `future_fc`; add `micro_trace/tests/test_c3_v2.py` verifying adapter inner-fold isolation and `Spearman >= 0.2` `U2` drop behavior.
- [x] Compute `RQ3a` coverage/widths/cutoff-spanning shares, `RQ3b` Platt-calibrated `P(FC >= 250)` (unified with `§5.3`), and `RQ3c` risk–coverage (`AURC` MAE vs acceptance on `[0.5, 1.0]`).
- [x] Record C3 redesign as `ADR-019 (ADR-018 is the C2 failed-profile rule)` in `docs/project_notes/decisions.md`.

**Gate 5:** C3 outputs exist for the frozen final C1 model only (plus persistence reference), with every metric bootstrapped (subject to the `§5.2` `<10` stratum rule); `test_c3_v2.py` passes; `ADR-018` and issues/tracker updated.

#### Phase 6 — Freeze and single test-set evaluation (1 day)

- [ ] Implement and pass synthetic `micro_trace/tests/test_locked_test.py` (manifest SHA-256 verification, zero dev/test leakage, `primary_ibd` vs `sensitivity_all` dispatch, `U0`-only fallback) *before* touching test data.
- [ ] Freeze in `micro_trace/reports/freeze_manifest.json`: `git_commit`, `lock_sha256`, `created_at_utc`, locked `test_scoring_rule = "full_dev_refit_with_dev_oof_conformal"`, separate `primary_ibd` (`N = 56 -> 13`) and `sensitivity_all` (`N = 75 -> 18`) calibration blocks containing the locked comparator suite (`Persistence`, `LAD AR(1)`, `LAD AR(1)+horizon`, clean `M1`, `final_model`, best microbiome arm if distinct), serialized `model`/`pipeline`/`σ̂_dev`/Platt artifact paths & SHA-256 hashes, `conformal_method`, `q_u0`, `sigma_floor`, `q_u2`, `tau_grid`, and `c2_replication_hits`.
- [ ] Execute `uv run python -m micro_trace.evaluation.run_locked_test --freeze-manifest micro_trace/reports/freeze_manifest.json` once on the locked test partition: evaluate primary IBD-only models on the `13` IBD test participants (`55` pairs) first (including one-shot `C2` sign concordance and effect-size correlation per `§5.4`), then all-participant sensitivity models on all `18` test participants (`74` pairs).
- [ ] Report every pre-specified metric under the `§5.2` `<10` stratum rule; log commit hash and date in `docs/project_notes/issues.md`.

**Gate 6:** `test_locked_test.py` passed pre-unblinding; test results exist under `micro_trace/reports/test_v2/`, reference `freeze_manifest.json`, and no analysis code, config, `uv.lock`, or freeze manifest changed after the freeze; issues/tracker updated.

#### Phase 7 — Reporting and compliance (6–7 days)

- [ ] Implement `micro_trace/src/micro_trace/reporting/build_manuscript_assets.py` + `micro_trace/tests/test_reporting_v2.py` reading JSON and CSV report outputs (`micro_trace/reports/c1/cohort_demographics_and_flow.json` and `micro_trace/reports/{c1_v2,c2_v2,c3_v2,test_v2}/*`) to generate `.csv`/`.md` tables (`Table 1` demographics by subtype & `<18`/`>=18`, `Table 2` `C1` dev + test benchmarks & `RQ1b`/`RQ1d`, `Table 3` `C2` within-participant hits, sensitivity & `RQ2b` species share, `Table 4` `C3` coverage, widths & abstention) and `300 DPI` `.png`/`.pdf` figures (`Fig 1` STROBE participant flow, `Fig 2` `C1` paired `ΔMAE`, `Fig 3` `C2` forest & LOO stability, `Fig 4` `C3` risk–coverage & calibration).
- [ ] Write `docs/manuscript/manuscript.md`: title, abstract, introduction (related work: Lloyd-Price 2019, Braun 2019, IBSEN III), methods (`date_of_receipt` lag & `nonIBD` symptomatic-referral disclosures from `§5.7`), results, discussion, limitations (incorporating `docs/audits/MICRO_TRACE_PreSubmission_Audit_2026-11-21.md` `§6`).
- [ ] Discussion: address cost-benefit of shotgun metagenomics versus cheaper repeat stool ELISA FC (second audit: `56d` median horizon, `-0.0015 log10` MAE over `M1`).
- [ ] Run and document a systematic related-work search for prior IBDMDB FC forecasting papers (`A1-F32`; first audit F32: "Run a systematic search") and use it to position the introduction.
- [ ] Complete `docs/manuscript/checklists/{TRIPOD_AI,STORMS,STROBE}.md` with page references and add ethics/IRB, IBDMDB/dbGaP data-use & derived-trajectory redistribution verification (`§9.2`), availability, AI-disclosure, funding, and COI statements.
- [ ] Reconcile memory/tracker docs against regenerated Phase 2 JSONs: fix `docs/project_notes/key_facts.md:58` & `MICRO_TRACE_Project_Tracker.md:65` wrong FC IQR (`19.39–192.63` -> verified `17.00–218.20 µg/g`), reconcile horizon IQR (`22.0–70.0d` 445-pair vs `28–70d` 408-gap subsets), fix `MICRO_TRACE_Project_Tracker.md:17` (`355` -> `341` IBD pairs) and `MICRO_TRACE_Project_Tracker.md:85, 101` (`46 CD, 23 UC` -> `42 CD, 27 UC`), and mark `micro_trace/reports/MICRO_TRACE_C1_C2_C3_{Research,Simple_English}_Report.md` as superseded.
- [ ] Mandatory internal audit: line-by-line verification of every statistical claim, table/figure asset, and checklist page reference *(optional external statistician and clinician review runs in parallel outside the working-day budget)*.

**Gate 7:** All three checklists complete; `test_reporting_v2.py` verifies every manuscript table number matches JSON/CSV outputs; internal audit signed off; memory/tracker corrections applied; issues/tracker updated.

#### Phase 8 — Web app alignment (1.5–2 days, per RD-5)

- [ ] Update `web/src/content/story.js` and `micro_trace/src/micro_trace/webapp/api.py:27-38` to match reframed claims:
  - Remove `"weeks before a flare strikes"`, `"Inflammation is found too late"`, merged-model claims, `"Standard AI"`, `"Top drivers"` (`story.js:187`), `C4` copy (`c4Planned`/`c4Placeholder`), Cross-Omic Attention copy, v1 guild feature counts in `api.py:FEATURE_LABELS`, stale `"66 of 66"` test count, old guild counts, and audit comments `[C-1]`–`[C-5]` (reviewing `[C-6]` 3D anatomy comment separately for accuracy).
  - Remove the `"attention"` 3D chapter and `MicrobeSet` links across `web/src/world/{chapters,store,data}.js` and `web/src/world/sets/{MicrobeSet,ArenaSet,GISet,MucosaSet}.jsx`; compute 3D C1 scoreboard pillar spacing dynamically from `story.js:board.models` in `MucosaSet.jsx`; and re-index `NAV_RANGES` (`chapters.js:72`) so `sections.length === chapters.length` (`App.jsx:99`).
- [ ] Harden and rebind `micro_trace/src/micro_trace/webapp/{export,simulator,api}.py`, `web/src/dom/Simulator.jsx`, `web/src/App.jsx` (`line 344` `M_guild_delta`), and `micro_trace/tests/test_webapp.py`:
  - Reuse Phase 5's conformal fold-fitting adapter in `export.py` (retiring `simulator.py`'s duplicate loop), store per-fold `feature_names` and fold-scoped `X_va` inside each `FoldBundle`, and export `micro_trace/reports/webapp/simulator_bundle.joblib` from `final_model.json` with a model-agnostic `slider_schema` and optional drivers panel (disabled when winner lacks `.coef_` or uses 1D `AR(1)`).
  - Adapt live sliders to low-dimensional active inputs (`0` dead sliders; if `M2`–`M5` wins, hold high-dimensional CLR and trajectory features fixed at each visit's pre-computed OOF vector so CLR closure and causal rolling stats remain valid).
  - Refactor `api.py` `SimulateRequest` to `overrides: dict[str, float]` validated against `slider_schema` finite bounds (e.g., `current_fc: [0.0, 4.0]`, `elapsed_days: [1, 365]`, rejecting unknown keys and non-finite floats) and enforce `MICRO_TRACE_CORS_ORIGINS` allowlist (`http://localhost:5173,http://127.0.0.1:5173,http://localhost:4173,http://127.0.0.1:4173` when unset).
  - Define the updated `site_data.json` `c3` schema (`conformalMode: "U0"|"U2"`, `u0Lo`/`u0Hi` always present, `u2Lo`/`u2Hi`/`rej` nullable), switch `export.py:186`/`data.js:31` flare stratification from retrospective `future_fc` to `index_fc_same_day`, and hide `U2` width controls and abstention curves without runtime errors across `ArenaSet.jsx`, `data.js`, and `App.jsx` under `U0`-only fallback (`§9.1`).
- [ ] Restrict `web/public/data/site_data.json` and `/api/*` responses to the `56` IBD dev cohort (`286` pairs, zero `nonIBD` threads), keep `13` anonymous count-only IBD test stubs (`{dx, partition: "test"}`, zero IDs or values: `8 CD, 5 UC`) in `cohort_threads` (the 3D strand dataset rendered by `GISet.jsx`) for the `"locked"` chapter (updating `test_webapp.py:41-42` from `18`/`75` to `13`/`56`), deterministically pseudonymize raw HMP2 IDs (`P01`–`P56` by sorted original `participant_id`), and store integer `index_day`/`future_day` for chronological sorting (`"Day 0"`, `"Day +56"` rendered in UI display only).

**Gate 8:** Zero web copy claims exceed manuscript evidence; live simulator binds to frozen `final_model.json` with zero dead sliders; zero raw participant IDs or calendar dates in `site_data.json`; `test_webapp.py` passes (`exit 0`); issues/tracker updated.

#### Phase 9 — Submission package (1.5–2 days)

- [ ] Create repo-root `README.md` and update `micro_trace/README.md` with reframed project overview, `uv` reproduction CLI commands (`§5.2`), and IBDMDB download instructions.
- [ ] Archive reproducibility package via `micro_trace/reports/reproducibility_manifest.json` and repo-root `SHA256SUMS.txt` (hashing `micro_trace/uv.lock`, `micro_trace/configs/*.yaml`, `micro_trace/reports/freeze_manifest.json`, `micro_trace/reports/{c1_v2,c2_v2,c3_v2,test_v2}/*.json`, and `docs/manuscript/{tables,figures}/*`).
- [ ] Final check: run clean-clone unit/schema tests (`uv run pytest -m "not requires_raw_data"`), verify `SHA256SUMS.txt` checksums (`0` mismatches), and verify raw-data regeneration matches manuscript tables where HMP2 data is mounted.
- [ ] Draft `docs/manuscript/cover_letter.md` positioning the paper accurately around the locked Phase 6 results under the `§4` conclusion rule.

**Gate 9:** Clean environment passes `uv run pytest -m "not requires_raw_data"` (`exit 0`), `SHA256SUMS.txt` verifies with `0` mismatches, and raw-data regeneration reproduces manuscript tables; issues/tracker updated.

### 8.3 Timeline

Phases 0–9 sum sequentially to **`26–28.5` working days** (**`~5–6` working weeks** at 5 days/week for one researcher; Phase 0: `1`, Phase 1: `1`, Phase 2: `3.5`, Phase 3: `4`, Phase 4: `4`, Phase 5: `2.5–3`, Phase 6: `1`, Phase 7: `6–7`, Phase 8: `1.5–2`, Phase 9: `1.5–2`), excluding external clinician/statistician review turnaround.

**Execution order:** `Phase 0 -> Phase 1 -> Phase 2 -> (Phase 3 & Phase 4 independent after Gate 2) -> Phase 5 (after Phase 3) -> Phase 6 -> Phase 7 -> Phase 8 / Phase 9`. Single-person total effort remains `26–28.5` working days regardless of Phase 3/4 ordering.

## 9. Risks and decision rules

### 9.1 Decision rules and contingencies

- **Test results disagree with dev CV.** Report both. The test result is primary for generalization; with `13–18` participants, state that its CIs are wide.
- **New-flare events too few for stable AUROC.** Report counts, sensitivity/specificity at the pre-set `20%` risk threshold, and CIs subject to the `§5.2` `<10` stratum rule. Make no model-comparison claim.
- **Primary CLR LME and robustness checks (`non-CLR`, `pseudocount`, or `LOO`) disagree on a hit.** Report the hit as method-sensitive. Only hits supported across the primary CLR LME and sensitivity checks are called robust.
- **`σ̂` does not rank error (`Spearman < 0.2` on dev).** Drop `U2` as a contribution and report `U0` (`participant-grouped OOF cross-conformal`) as the method. Drop width-based `U3` abstention (constant `U0` interval width across visits) as non-informative and enable the `U0`-only UI fallback in Phase 8 (`§8.2`).
- **FC assay has an upper quantification limit near 500.** Run a censored-outcome sensitivity analysis (such as Tobit regression for `C1`, contingent on Phase 0 `§5.7` LOQ verification) and note upper-censoring impacts on `C2` attenuated high-FC slopes, `C3` interval truncation, and `RQ1d` where `index FC ~ 500`. State the limit in methods.
- **A new bug is found after the freeze.** Fix it, re-run, and report both the frozen and corrected test results, labeled `post hoc` per `§6`.
- **Microbiome shows value for new flares.** Report it as a secondary finding that needs external replication. Do not promote it to a primary claim.

### 9.2 Security, privacy, and regulatory risks

- **API exposure & numeric DoS (`webapp/`):** Enforce the `MICRO_TRACE_CORS_ORIGINS` allowlist and strict Pydantic `slider_schema` finite bounds on `/api/simulate` (Phase 8 `§8.2`) to block arbitrary cross-origin calls and `10 ** v` `OverflowError`.
- **Public trajectory linkage (`web/`):** Removing direct HMP2 participant IDs (`P01`–`P56`) and calendar dates prevents unnecessary direct-identifier exposure, while derived longitudinal FC trajectories and visit counts remain linkable to open-access HMP2 metadata (`hmp2_metadata_2018-08-20.csv`). Restrict `site_data.json` to anonymized IBD dev records (plus `13` count-only test stubs) and confirm IBDMDB/dbGaP derived-trajectory redistribution terms in Phase 7 before public release.
- **Regulatory scope (`FDA CDS` / `EU MDR`):** Keep persistent `research-use-only, not for clinical decisions` banners across all UI and API responses and avoid clinical diagnostic claims (`§3`).

### 9.3 Scalability and statistical-power limits

- **Low statistical power (`N = 56` dev / `N = 13` test IBD):** Report the minimum detectable effect (`MDE`) for `N = 13` test comparisons (`§4.2`) and rely on directional concordance + effect-size correlation rather than standalone test-set FDR for `C2` replication (`§5.4`).
- **Compute bottlenecks (`C2` REML & `C1` neural baseline):** Avoid slow Nelder-Mead stalls across ~80,000 `C2` LOO/half-sample fits via exact `§5.4` 1D scalar profile-REML + `joblib` parallelization, vectorize `RQ2c` OLS permutations, and pin secondary `MicroTrace-Attn` to deterministic CPU execution (`§5.6` item 12).

## 10. Definition of done

- Every box in `§8` is checked, and every gate has recorded evidence.
- Every manuscript number traces to an output file produced by a committed command.
- The test set has been opened once for primary evaluation after a recorded freeze (any post-freeze bug-fix re-run is labeled `post hoc` per `§6` and `§9.1`).
- No manuscript, report or web claim exceeds what the dev-CV and test results support.

---

## Appendix A. Findings register from both audits

Verified against code or data unless marked *assumed*. Grouped by component: `A1-F*` denotes the first audit (`docs/audits/MICRO_TRACE_PreSubmission_Audit_2026-11-21.md`, 2026-11-21); `A2-F*` denotes the second independent audit (`docs/audits/MICRO_TRACE_Second_Audit_2026-11-21.md`, 2026-11-21, plus 2026-11-22 follow-up checks).

### Data

- **A1-F13:** FC testing frequency correlates with participant-level severity (`participant mean log10(FC+1)` vs `participant share of MGX visits with FC`: Spearman `ρ = 0.31`, `p = 0.002`); the FC testing rate falls from `48%` at weeks 0–3 to `14–29%` later, while visit-level `HBI`/`SCCAI` do not differ between tested and untested visits (`p≈0.84/0.79`); audit recommends reporting the missingness analysis and inverse-probability-of-testing weights as a sensitivity analysis. Disposition: → Protocol Amendment 1 (Phase 1).
- **A1-F14:** FC distributions differ across the five study sites (site medians `22.9–181.4 µg/g`, Kruskal-Wallis `p = 1.8e-10`); site is not in the `C1` or `C2` models; re-running `C2` with site + log read depth cut current-FC species from `4` to `2` and pathways from `20` to `16` at `FDR < 0.05`, with the top hits unchanged; audit also recommends a leave-one-site-out sensitivity analysis for `C1`. Disposition for leave-one-site-out: → Protocol Amendment 1 (Phase 1).
- **A1-F21:** `46%` of participants with known age were under 18 at consent (`58` of `125`; `6` missing).
- **A1-F22:** Undisclosed deviations from Protocol v1.1 (`nonIBD` inclusion, unmodeled windows/le14d/`P1-09`/`SHAP`/`P2-05`); see [Appendix B](#appendix-b-deviations-from-protocol-v11-to-disclose-in-amendment-1).
- **A1-F29/F30:** Only `v3` profiles (`MetaPhlAn3`/`HUMAnN3`) are used (`v2` check `P2-05` dropped in Amendment 1). `docs/project_notes/key_facts.md:58` and `MICRO_TRACE_Project_Tracker.md:65` list FC IQR as `19.39–192.63 µg/g` vs verified `17.00–218.20 µg/g` (`micro_trace/reports/feasibility/fc_summary.csv:3`, `n=636`), while `22.0–70.0d` (`c1_cohort_summary.json`, 445 consecutive pairs) vs `28–70d` (`visit_gap_summary.csv`, 408 `mgx_with_same_day_fc` gaps) reflect distinct subsets; the event date is `date_of_receipt` (lab receipt date).
- **A2-F1:** `Bowel frequency during the day` is 100% unparsed (`pd.to_numeric` drops text bins); `General wellbeing` misses capitalized `Very Well` and `Very Poor`.
- **A1-F20:** No `µg/g` errors, cutoff classification, or decision-curve analysis anywhere (median absolute error: model `44.6` vs persistence `27.5 µg/g`; 3-class agreement at `50/250`: `63%` vs `69%`); `schema_mapping.yaml` flags a "unit discrepancy" (`fecalcal_ng_ml`); the assay is not stated in metadata; maximum FC is `493.7 µg/g` with no values above `500` across `636` measurements (possible upper truncation *assumed*). Planned: `µg/g` errors, a confusion matrix at `50/250`, and `DCA` for `FC >= 250` (`§5.5`).
- **A2-F2:** ELISA censoring ignored: HMP2 FC spans `3.45–493.7 µg/g` with heavy floor clustering (`116/636` = `18.2%` `<= 15 µg/g`; `37.2%` in `nonIBD`) and a ceiling near `500 µg/g`; unmodeled censoring distorts Gaussian residuals and flare errors. Phase 0 result: kit is QUANTA Lite Calprotectin ELISA (Inova `704770`); nominal range `15.6–1000 µg/g` per a secondary source (`docs/project_notes/key_facts.md` §9); maximum `493.7` with no pile-up near it. Disposition: → Protocol Amendment 1 (Phase 1).
- **A2-F8:** Cross-column `fecalcal` vs `fecalcal_ng_ml` `<1e-4` agreement is claimed in a comment without a runtime check (`clinical/__init__.py#L45`). Orchestrator check 2026-11-22: on non-test participants, events with both copies differ by at most `9.7e-05` (rounding), so values agree; the missing piece is a runtime assertion in code (Phase 2).
- **A2-F9:** `M1` also omits `BMI`, NSAIDs, GI infections, and Montreal anatomic location (ileal CD sheds lower FC than colonic CD/UC per AGA 2023); the first audit adds disease extent and `BMI` (A1-F18). Disposition: availability check in the `§5.7` Phase 0 metadata audit; adding covariates → Protocol Amendment 1 (Phase 1).
- **A2-F10:** `nonIBD` counts differ across the audits: second audit `24` participants / `104` pairs; first audit `85` of `371` dev pairs (F22a); second audit LME hits `N=19` (A2-F5). Reconciled by orchestrator 2026-11-23: the counts are consistent — `24` nonIBD participants / `104` consecutive pairs in the full cohort (`key_facts.md` §2), of whom `19` participants / `85` pairs are in the dev partition (`key_facts.md` §5; `5` nonIBD are in test).

### C1

- **A1-F1:** Held-out 18-participant test set never evaluated.
- **A1-F2:** 2-parameter `LAD AR(1)` matches the best stacked models (`MAE 0.2622` vs `0.2604`).
- **A1-F5:** About 180 model/arm configurations (first audit F5: `36 + 30 + 84 = 150` configurations plus the level table; its checklist row states `~180`) scored on the same 5 dev folds without post-selection adjustment.
- **A1-F6:** No participant-cluster bootstrap CIs.
- **A1-F7:** Persistence directional accuracy hard-coded to `0.0` (`models.py:1075`, `trials_combinations.py:397`, `subtype_models.py:803`).
- **A1-F8:** Reported `R²` is a fold mean (rather than pooled OOF) and reflects mean shrinkage.
- **A2-F3:** Arm-blind sequences (`features.py:1460-1545`); `M1` contains 4 sequencing QC features (`features.py:991-1002`); outer-fold epoch snooping in level benchmark (`models.py:878`); ungrouped inner CV (`models.py:262-270`); `abs()` in trajectory log-ratio (`features.py:679`); selective UC reporting (omitted `Global_Pooled M1 ElasticNetCV UC R² = 0.2947` [`c1_subtype_summary.json:129`] when reporting `Method4 M_guild_delta UC R² = 0.1990`); `seq_features` and `current_omics` passed unstandardized (`standardize=False`) to `MicroTrace-Attn` (retired with the `C1` arms in Phase 2); `y_idx_val` added in delta reconstruction on no-FC arms `B3`/`B4` (`models.py:1224`; moot: code retired/deleted in Phase 2 (`§5.6` item 12)); `le14d` cohort `index_log10_fc` zero-filled on all `166` lagged rows (`features.py:910`; audit entry only; cohort dropped per Appendix B item 3; `bugs.md` 2026-11-22 entry exists).
- **A2-F4:** Persistence `0.2669` vs `0.2687` discrepancy explained: `0.2687` is the pooled 371-pair persistence MAE (`models.py:1277` hardcoded), whereas `0.2669` (`trials`/`subtype_models`) is the 5-fold unweighted average.

### C2

- **A1-F15:** Overlapping-fold `"stability"` selection.
- **A1-F16:** Post hoc subtype analyses; cross-subtype correlation p-value treats ~500 correlated features as independent; `BH` is applied within each subtype × family × target (about `18` families; second audit: `24` slices) with no overall control, and the audit asks for hierarchical or global `FDR` and a participant-shuffling permutation test for the CD/UC correlation. Disposition: → Protocol Amendment 1 (Phase 1).
- **A1-F17:** Pseudocount / zero-handling sensitivity missing.
- **A1-F18:** `site_name`, read depth, biologics, steroids, and `5-ASA` missing from LME covariates; the first audit also lists disease extent and `BMI` (see A2-F9).
- **A1-F19:** Cross-omic attention's `R²` comes from its today's-FC linear skip term (`0` pairs stable across `>=4/5` folds); the second audit adds that inner-validation targets leak into `CLR`, supervised top-K Pearson screening, and scaling before the early-stop split (`cross_omic_attention.py#L185-L218`) and that pair weights sit at uniform noise (`~1/1750 = 0.00057`). Moot: removed from scope (Appendix B item 8).
- **A1-F31:** Literature concordance needed on top C2 hits (e.g., *Dialister invisus* depletion in Joossens et al., 2011 vs positive CD `Future FC` coefficient here; expanded systematic literature pass runs in Phase 4).
- **A2-F5:** Loose guild text matching (`features.py:426-437`) including algal, engineered, yeast, and archaeal pathways; `nonIBD` current-FC hits collapse from `103` to `2` when one participant (`H4009`) is dropped; lagged-outcome dynamic-panel bias in future-FC LME; missing covariates silently set to `0.0` (`lme_signatures.py:44-85, 101-107`); engineered pathways among reported hits (e.g., `PWY-7392`). Second-audit detail: eukaryotic/plant/engineered pathways `PWY-7392` (engineered taxadiene), `CALVIN-PWY`, `PWY-5723` (Rubisco), `PWY-1042` (plant cytosol), `PWY4FS-7` (plastidic), and `COA-PWY-1` (mammalian) are HUMAnN3/MetaCyc annotation artifacts (disposition: → Protocol Amendment 1 (Phase 1)); the `nonIBD` mechanism is a `CLR` geometric-mean shift (`log_geomean` `r = +0.393` with FC, `p = 6.3e-5`; `lambda_GC = 4.924`; non-CLR `log(x+pseudo)` drops `103` hits to `22`); small-`N` LME inference uses profile ML without a REML `N-p` df term and an asymptotic Wald z-test (`df = infinity`) instead of Satterthwaite/Kenward-Roger or `CR2` (`lme_signatures.py#L291-L321`; planned fix `§5.4`); stability selection fits `ENet`/`RF` on raw FC without diagnosis, medication, or index-FC adjustment (`lme_signatures.py#L467-L503`; moot: code deleted in Phase 2 (`§5.6` item 12)).
- **A2-F11:** `guild_pathobiont` lumps `14` *Enterococcus* and `10` *Veillonella* species while missing *Enterobacter*, *Citrobacter*, *C. difficile*, *Bilophila*, *Desulfovibrio*; `Subdoligranulum_` matches `0` species in `guild_scfa_butyrate`. Disposition: → guild allowlist curation (Phase 1 T-1.1).

### C3

- **A1-F3:** C3 wraps a level-mode `ElasticNetCV` worse than persistence (`MAE 0.3093` vs `0.2687` on `M_guild_delta`) that never predicts flares (`0/61`).
- **A1-F9:** Labeled `"CV+"` in `conformal.py` is inner-OOF split-style calibration per fold rather than Barber et al. (2021) `CV+`; coverage measured per-visit rather than participant-weighted; the second audit adds that `conformal_quantile` uses the pair count `n` rather than the independent participant count `G`, and that inner folds leak via pre-CV scaling, ungrouped `ElasticNetCV`, and reused `gkf` splits (`conformal.py#L34-L157`); planned fix `§5.5`.
- **A1-F10:** `σ̂` weakly ranks error (`Spearman ρ = 0.06–0.13`); `U3` abstention is not monotonic on `M_guild_delta`; audit recommends reporting all arms and an `AURC` with CI.
- **A1-F11:** Uncalibrated quantile regression (`U1`) labeled `"Standard AI"` in `web/src/content/story.js` as a straw-man comparator; audit recommends conformalized quantile regression (`CQR`) as the comparator. Disposition for all-arm `C3` reporting and `CQR`: → Protocol Amendment 1 (Phase 1).
- **A1-F12:** Under-coverage by subgroup (`UC 86.1%`, `Emory 73.9%`, `MGH Pediatrics 82.8%`; first audit also lists pediatric `89.0%`; site and age are not in the subgroup audit; fix: add site and age strata with participant-bootstrap CIs).
- **A2-F12:** Clinical cutoffs: the second audit cites STRIDE-II (`100–250 µg/g` target) and AGA 2023 (`<150 µg/g` rule-out), whereas the plan reports `50` and `250` only; `90%` `U2` intervals span a median `20.8x` multiplicative range and `52.3%–52.8%` cross both `<50` and `>250 µg/g`. Disposition: → Protocol Amendment 1 (Phase 1) (decide whether `150 µg/g` is a reported cutoff).
- **A2-F13:** Cost-benefit: shotgun metagenomics (`56d` median horizon, high cost/turnaround) delivers `-0.0015 log10` MAE over clinical `M1`, offering no clinical value over cheaper repeat stool ELISA FC; addressed by a Phase 7 Discussion task.
- **A2-F6:** `U2` intervals are wider than homoscedastic `U0` on all 3 arms (`M1` Spearman `0.128`); on `M_guild_delta` with only `1` extra flare covered (`54` vs `53` of `61`); subgroup audit stratified by future outcome `future_fc` (`conformal.py:316`).

### C4

- **A1-F4:** `C4` does not exist in code (only a placeholder in `web/` and `webapp/api.py`).

### Reporting and reproducibility

- **A1-F23:** Report §4.1 tables differ from `c3_summary.json`; source CSV/JSON files for report §2.2 are missing from the repository.
- **A1-F24:** Undeclared dependencies in `micro_trace/pyproject.toml`; no lock file; `test_c1_cohort.py` overwrites `reports/c1/`; `U2` bounds shift by up to `0.078` with the scikit-learn version (`export_audit.json`; coverage `90.84%` vs `90.57%`).
- **A1-F28:** No ethics, data-use, or AI-assistance statements in the report.
- **A1-F32:** Brief related-work search found no prior IBDMDB FC continuous-forecasting ML paper (`Braun 2019`, `IBSEN III 2025` cited; systematic positioning search to be completed in Phase 7) (*assumed*).
- **A2-F7:** `Infinity` literals in `c3_summary.json`; `micro_trace/reports/MICRO_TRACE_C1_C2_C3_Research_Report.md` abstract (`L15`) cites stale v1 counts (`502` visits / `444` pairs, with dev LME subset `415` / `370`) whereas the current cohort rebuild (2026-11-21 audit) verifies `503` full visits / `445` full pairs (`415` dev visits / `371` dev pairs).

### Web app

- **A1-F25/F26/F27:** Overclaiming copy (`web/src/content/story.js`); level-mode ElasticNet mislabeled `"Combo A"` (`webapp/simulator.py:8`); `api.py:41` CORS `*` (fix: restrict CORS if the app is hosted); regulatory exposure if used clinically (*assumed*).

### What held

- Participant split (`75` dev / `18` test, seed `42`) with zero overlap.
- `site_sub_coll` joins and `_TR`/`_P` technical/pilot replicate deduplication.
- Causal timestamp filtering (`t_feature <= t_index < t_future`), excluding the `_logratio` `abs()` bug and arm-blind sequence inputs resolved in `§5.6`.
- Outer-fold `C1FeaturePipeline` prevalence/median/CLR fitting, excluding inner-CV `StandardScaler` leakage resolved in `§5.6` item 7.
- Current-FC associations (`micro_trace/reports/c2/c2_summary.json` reports `4` species and `20` pathways via profile ML on `75` dev; two separate `2026-11-21` pre-submission audit checks on all `75` dev confirmed site + read-depth adjustment retains `2` species and `16` pathways at `FDR < 0.05` [`A1-F14`] and top current-FC hits hold in a separate within/between check).

## Appendix B. Deviations from protocol v1.1 (to disclose in Amendment 1)

1. NonIBD participants were included in `C1–C3`, but Protocol v1.1 `§4.2` eligibility is confirmed `CD/UC`. **Correction:** IBD-only primary (`56` dev / `13` test).
2. The co-primary horizon windows (`30–90 d`, `14–56 d`) were never modeled. **Formally dropped in Amendment 1:** `RQ1c` already stratifies error by horizon (`<=35 d`, `36–70 d`, `>70 d`) alongside `LAD AR(1)+horizon`.
3. The `<=14 d` matching sensitivity (`611` pairs) was never modeled. **Formally dropped in Amendment 1:** `0 d` same-collection matching preserves concurrent biological coupling between stool metagenomics and fecal calprotectin.
4. The medication-change sensitivity analysis was not run, although tracker `P1-09` is marked `"Done"`. **Correction:** re-open `P1-09` conditionally on Phase 0's `§5.7` longitudinal medication-transition audit: execute sensitivity excluding or stratifying pairs with documented medication starts/stops in Phase 3 if transitions exist, otherwise formally close as unavailable in HMP2 metadata in Amendment 1.
5. `C2`'s 100-resample cluster bootstrap and `SHAP` analysis were not done. **Correction:** replace cluster bootstrap with `50` complementary participant-split pairs (`100` half-samples) in Phase 4 (`§5.4`), and **formally drop `SHAP`** in Amendment 1.
6. The `C1` `Δy` reformulation (`ADR-011`) and subtype analyses (`ADR-014`) were adopted after results were seen; disclose both as post-hoc to v1.1.
7. The `MetaPhlAn2`/`HUMAnN2` (`v2`) sensitivity check (`P2-05`) is **formally dropped in Amendment 1** (`v3` profiles supersede `v2` across `C1`–`C3`).
8. Cross-omic attention, `C4`, and `level`-mode `ElasticNet` re-runs are removed from scope, while `IBSEN III` external validation (`PRD §9.2`) and `MTX` metatranscriptomics sensitivity (`PRD §6.2`) are deferred to future work; `conformal.py` is accurately renamed `participant-grouped OOF cross-conformal` with `1/m_p` weighting.
9. `LAD AR(1)`, `LAD AR(1)+horizon`, clinical endpoints (`RQ1b`, `RQ1d`), `statsmodels.genmod.GEE` for `RQ2c`, and a pre-registered one-shot `C2` directional replication check on the `13` IBD test participants are added before Amendment 1 freeze and test-set use.

## Appendix C. Glossary, acronyms, and references

- **Project, cohort, & data identifiers:**
  - `MICRO-TRACE`: *Microbiome-Informed Temporal and Reliable Analysis for Calprotectin Estimation*.
  - `IBDMDB` / `HMP2`: Inflammatory Bowel Disease Multi'omics Database (Integrative Human Microbiome Project).
  - `IBD` / `CD` / `UC` / `nonIBD`: Inflammatory Bowel Disease / Crohn's disease / ulcerative colitis / symptomatic non-IBD referrals in whom IBD was ruled out.
  - `FC` & strata: Fecal calprotectin (`µg/g` stool), harmonized as `fecalcal.combine_first(fecalcal_ng_ml)`; strata `{<50, 50 to <250, >=250} µg/g`.
  - `MGX` / `non-MGX data_type`: Shotgun stool metagenomics (`v3` = `MetaPhlAn3` + `HUMAnN3`; `v2` = legacy `MetaPhlAn2`/`HUMAnN2`) vs clinical/biopsy/serology rows in long-format HMP2 metadata.
  - `_TR` / `_P` & `mgx_sid_map`: `_TR` marks technical replicate runs and `_P` marks pilot/re-queued sequencing runs excluded prior to primary sample selection; `mgx_sid_map` is `cohort.py`'s mapping from visit event ID to selected primary MGX sample ID.
  - `0d` matching & `date_of_receipt`: Same-collection-event (`site_sub_coll`) MGX-FC pairing; event timestamp is lab `date_of_receipt`.
  - `HBI` / `SCCAI` / `5-ASA`: Harvey-Bradshaw Index (CD) / Simple Clinical Colitis Activity Index (UC) / 5-aminosalicylic acid medications.
  - `ADR` / `RD` / `cohort_threads`: Architectural Decision Record (`docs/project_notes/decisions.md`) / Reframe Decision (`§7`) / per-participant longitudinal trajectory array rendered by `GISet.jsx` in `web/public/data/site_data.json`.
- **C1 arms & legacy labels:**
  - `M1`–`M5`, `M1+seq`, `M1_traj`: Progressive active `C1` arms defined in `§5.3`.
  - `M0` / `B3` / `B4`: Retired legacy aliases for Persistence (`M0`) and microbiome-only no-FC arms (`B3`/`B4`).
  - `M_guild` / `M_guild_delta`, `Trial 2` / `Trial 3`, `Global_Pooled` / `Method4`, `"Combo A"`: Retired v1 labels (`Trial 2` = biological guild bottleneck run on v1 guilds, `ADR-011`; `Trial 3` = legacy OOF stacked-model run; `"Combo A"` = legacy UI mislabeling of level-mode ElasticNet).
- **Regression, neural, & statistical terms:**
  - `Persistence` & `Δy` vs `level`: `Persistence` copies today's log-FC (`ŷ_next = y_index`, `Δ̂y = 0`); `Δy = log10(FC_next + 1) - log10(FC_index + 1)` vs direct `level` prediction.
  - `Guilds` / `CLR` / `CPM` / `Diversity`: Curated taxonomic/pathway sums (`micro_trace/configs/guilds_v2.yaml`, `log10(sum_relab + 1e-6)`) / centered log-ratio (`>= 10%` train prevalence) / copies per million / `Shannon`, `Simpson`, `species_richness`, `Bray-Curtis`.
  - `LAD` / `OLS` / `RF` / `HGB`: Least Absolute Deviations (`L1`) / Ordinary Least Squares (`L2`) / Random Forest / HistGradientBoosting.
  - `MicroTrace-Attn` / `mTAN` / `STraTS` / `TabPFN v2`: Continuous-time residual cross-attention over visit history / Multi-Time Attention Networks / Self-Supervised Transformer for Irregular Time Series / Prior-Data Fitted Networks v2.
  - `LME` / `REML` / `GEE` / `CR2` / `BH-FDR` / `MaAsLin2`: Linear Mixed-Effects / Restricted Maximum Likelihood / Generalized Estimating Equations / bias-reduced cluster-robust sandwich SE (`CR2`) / Benjamini-Hochberg FDR / Microbiome Multivariable Associations with Linear Models.
- **Uncertainty, conformal, & evaluation terms:**
  - `U0` / `U1` / `U2`: Homoscedastic conformal (`U0`) / uncalibrated HGB quantile baseline (`U1`, mislabeled `"Standard AI"` in `story.js`) / locally weighted conformal scaling residuals by `σ̂(x_i)` (`U2`).
  - `U3`, `τ`, & `m_p`: Width-based selective abstention withholding forecasts where interval width `> τ` (`U3`; `τ` = training-fold width quantile); `m_p` = participant pair count (`1/m_p` cluster weight).
  - `CQR` vs `CV+` vs `OOF cross-conformal`: Conformalized Quantile Regression (`CQR`) / Barber et al. fold-paired endpoint `CV+` / `conformal.py`'s participant-grouped inner-OOF cross-conformal.
  - `MAE` / `RMSE` / `AUROC` / `AUPRC` / `AURC` / `PPV` / `OOF`: Mean Absolute Error / Root Mean Squared Error / Area Under ROC / Precision-Recall / Risk–Coverage curve / Positive Predictive Value / Out-Of-Fold.
  - `TRIPOD+AI` / `STORMS` / `STROBE` / `dbGaP` / `IBSEN III`: Reporting checklists / NCBI database / independent Norwegian 16S IBD cohort (`2025`).
- **Key references & repository files:**
  - Protocol & tracker: [`MICRO_TRACE_Research_PRD_and_Protocol.md`](../MICRO_TRACE_Research_PRD_and_Protocol.md), [`MICRO_TRACE_Project_Tracker.md`](../MICRO_TRACE_Project_Tracker.md), [`docs/project_notes/decisions.md`](project_notes/decisions.md).
  - IBDMDB cohort & protocols: Lloyd-Price et al., *Nature* 2019 (`HMP2/IBDMDB`); [ibdmdb-protocols](https://github.com/ibdmdc/ibdmdb-protocols).
  - Literature & statistical references: Joossens et al., *Gut* 2011; Braun et al., *Am J Gastroenterol* 2019; IBSEN III independent 16S IBD cohort (`IBSEN III`, 2025); Martín-Fernández et al., *Math Geol* 2003; MaAsLin2 (Mallick et al., *PLOS Comput Biol* 2021); Barber et al., *Annals of Statistics* 2021 (`CV+`); Dunn, Wasserman & Ramdas, *JASA* 2022; Hollmann et al., *Nature* 2025 (`TabPFN v2`).
