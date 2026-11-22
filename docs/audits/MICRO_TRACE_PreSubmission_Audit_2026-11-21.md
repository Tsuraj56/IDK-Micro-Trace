# MICRO-TRACE Pre-Submission Audit (Simulated Peer-Review Panel)

Date: 2026-11-21. Scope: C1–C4, data, web app. Target journals: Gut, Microbiome, npj Digital Medicine.
Tags: **VERIFIED** means I checked it in code or data, or recomputed it. **ASSUMED** means it comes from documents or reviewer knowledge only.
Audit scripts: `scratchpad/audit/{recount,missing,c3eval,ar1,lme_check,wb}.py`. Pipeline code and results were not modified. Six new bugs were appended to `docs/project_notes/bugs.md`.

## 1. Verdict: Not publishable as-is

The manuscript as framed claims four things. The data do not support three of them.

1. Its C1 claim is that the microbiome improves future-FC forecasting.
2. Its C3 claim is calibrated, patient-specific uncertainty with useful abstention.
3. Its C4 claim is evidence-constrained dietary decision support.

The problems are these:

- None of the results has been tested on the locked 18-participant test set.
- In the project's own ablations, adding microbiome features to the clinical arm does not improve forecasting.
- A two-parameter autoregressive model on index FC alone matches the headline C1 numbers almost exactly.
- The C3 intervals are built around a point model that is significantly worse than copying today's FC, and that model never predicts a flare.
- C4 does not exist.

One part is strong and would survive review. The concurrent (current-FC) C2 microbial and pathway associations are robust: they replicate with a standard REML mixed model, survive site and read-depth adjustment, and hold within participants.

A reframed paper is realistic for Microbiome or npj Digital Medicine. It would combine three things: robust current-FC signatures, an honest finding that the microbiome adds no value beyond FC history for next-visit forecasting, and corrected uncertainty quantification. Most fixes take days. Building C4 takes weeks. External validation cannot be done before submission and must be stated as a limitation.

## 2. What the tests and reproducibility checks actually returned

- **Full test suite: fails at collection.** `tests/test_c1_models.py` and `tests/test_c2_signatures.py` stop with `ModuleNotFoundError: No module named 'torch'`. With those two files ignored, the result is `47 passed, 1 warning in 43.48s`. The suite defines 71 tests, but the report claims "66/66". The 24 tests that need torch were not run here. (VERIFIED)
- **Running the tests rewrote committed results.** `test_c1_cohort.py` regenerates `reports/c1/*` in place. The CSV contents matched `HEAD`, which shows the cohort and split reproduce deterministically from raw metadata. Only the `c1_cohort_summary.json` timestamp changed. (VERIFIED; logged in bugs.md)
- **Cohort counts reproduce independently** from `hmp2_metadata_2018-08-20.csv`:
  - 131 participants (66 CD, 38 UC, 27 nonIBD)
  - 1,638 MGX runs, which collapse to 1,595 `site_sub_coll` visits
  - 636 FC events across 98 participants
  - 503 same-day MGX+FC visits across 95 participants
  - 445 consecutive pairs across 93 participants, and the 75/18 split

  `fecalcal` and `fecalcal_ng_ml` agree to within 1e-4 on all 97 shared events. (VERIFIED)
- **The custom LME matches statsmodels REML.** For example, guild_pathobiont gives β 0.0840 vs 0.0837, and PWY-5675 gives 0.0976 vs 0.0970, with the same significance. (VERIFIED)

## 3. Findings table

Severity uses three levels. A Blocker means a reviewer would reject. Major means revisions are required. Minor means it should be fixed.

| ID | Sec | Comp | Sev | Evidence | Reviewer objection | Fix | Effort | Status |
|---|---|---|---|---|---|---|---|---|
| F1 | B6 | C1–C3 | Blocker | `c1/models.py:914`, `c1/trials_combinations.py:302-303`, `c1/subtype_models.py:716-717` (`evaluate_test` forced False); report §5.1 | Every result is 5-fold dev CV on 75 participants. Nothing is held-out. | Before unblinding, write a dated protocol amendment naming one model per component. Then run it once on 18 participants / 74 pairs and report participant-bootstrap CIs. Expect CIs to be wide. | 1–2 days | VERIFIED |
| F2 | C9 | C1 | Blocker | `c1_trial1_delta_benchmark_results.csv`: Attn M1 0.2611 vs M2 0.2643, M3 0.2638, M4 0.2637, M5 0.2635. Stack M1+M1 0.2623 vs Combo C 0.2604 (Δ0.0019). My LAD AR(1) on index FC alone: MAE 0.2622, R² 0.415, DirAcc 60.4%. OLS AR(1): R² 0.473. | Hypotheses H2/H3 (microbiome adds value) are answered *no* by the project's own data. The abstract presents guilds and stacking as gains, but a 2-parameter mean-reversion model reproduces them. | Reframe as a negative result. Add AR(1) and mixed-effects AR baselines. Report paired participant-bootstrap ΔMAE of M2–M5 vs M1 and vs AR(1). | 2–3 days | VERIFIED |
| F3 | C10 | C3 | Blocker | `c3/run_c3.py` target = level. OOF MAE 0.3093 (M_guild_delta) vs persistence 0.2687. ΔMAE CI [+0.015, +0.064]. FC≥250 sensitivity 0/61 (persistence 35/61). 52.6% of 90% intervals span both 50 and 250 µg/g. Median interval 12–332 µg/g. | The uncertainty layer wraps a predictor that is significantly worse than "copy today" and cannot detect flares. The intervals are too wide to be clinically informative. | Rebuild C3 on the selected Δy C1 model. Report interval widths in µg/g and classification at the cutoffs. | 3–5 days | VERIFIED |
| F4 | D14 | C4 | Blocker | No recommendation, evidence-record, or rating code in `src/` (only feasibility text). ADR-015 shows a placeholder. | A four-component paper with no C4 cannot be submitted as framed. | Remove C4 from this paper (submit C1–C3), or build it per protocol §8 (evidence DB, R1–R3, blinded expert rating; likely needs ethics for the rater study). | Remove: hours. Build: 4–8 weeks | VERIFIED |
| F5 | B7 | C1 | Major | 36 (trial 1) + 30 (combos) + 84 (subtype) configurations, plus the level table, all scored on the same 5 folds. The winner's margin over persistence (0.0065) is well below the fold SD (~0.03). | Winner's-curse selection. No nested selection. | Pre-specify, and report all configurations. Use the test set (F1) as the only arbiter. | 1 day | VERIFIED |
| F6 | C9 | C1–C3 | Major | `grep bootstrap` in c1/c2/c3 returns nothing. Protocol §4.7, §5.6, §9.1 require participant-level bootstrap CIs. | No uncertainty on any performance difference and no paired tests. | Cluster bootstrap over participants, applied to paired OOF predictions. Save OOF predictions for every C1 model (only C3 saves them now). | 1–2 days | VERIFIED |
| F7 | C9 | C1 | Major | `models.py:1075`, `trials_combinations.py:397`, `subtype_models.py:803` set persistence DirAcc to 0.0. | "62–64% vs 0%" compares against a metric that is undefined for persistence by construction. AR(1) reaches 60.4%. | Report persistence DirAcc as N/A. Compare against AR(1). | Hours | VERIFIED |
| F8 | C9 | C1 | Major | R² is averaged over folds (`_aggregate_fold_metrics`). The level ENet has pooled R² 0.47 above persistence 0.38 while its MAE is worse. | R² gains reflect shrinkage toward the mean, not better forecasts. The abstract leads with R². | Use pooled OOF R² alongside MAE, report calibration slope and intercept, and keep MAE as the primary metric (as pre-specified). | Hours | VERIFIED |
| F9 | C10 | C3 | Major | `conformal.py:110-224` fits the full-train model on each outer fold and calibrates it with inner-GroupKFold residuals from different models. This is not Barber et al. CV+. Per-participant coverage: 8 of 75 participants below 75% (M_guild_delta). | "CV+" is mislabelled, and exchangeability fails under repeated measures. The marginal guarantee is over visits, not patients. | Rename the method, or implement real CV+ / jackknife+ with participant groups. Report participant-level coverage and the cluster-weighted variant as primary. Discuss exchangeability. | 2–3 days | VERIFIED |
| F10 | C10 | C3 | Major | Spearman(σ̂, abs error): 0.07 (M_guild_delta), 0.06 (M5), 0.13 (M1). Abstention is not monotonic for M_guild_delta (0.3093, then 0.3114 at 77% kept) or M5 (coverage falls to 87%). Persistence beats the model on every accepted subset. | Local weighting barely ranks risk. The report shows only the one arm (M1) where abstention looks monotonic. | Report all arms, an AURC with CI, and persistence on the accepted subset. | 1 day | VERIFIED |
| F11 | C10 | C3 | Major | U1 = uncalibrated HGB quantile regression (`conformal.py:202-216`). The web app calls it "Standard AI". | Straw-man comparator. | Add conformalized quantile regression (CQR) as the comparator. | 1 day | VERIFIED |
| F12 | C10 | C3 | Major | U2 coverage for M_guild_delta: UC 86.1%, Emory 73.9% (n=23), MGH Pediatrics 82.8% (n=29), pediatric 89.0%. Site and age are not in the subgroup audit. | Subgroup calibration is required (protocol §7.5). | Add site and age strata with participant-bootstrap CIs. | Hours | VERIFIED |
| F13 | A4 | data | Major | Participant share of MGX visits with FC vs mean FC: ρ=0.31, p=0.002. Visit-level HBI/SCCAI do not differ between tested and untested visits (p≈0.84/0.79). The FC testing rate falls from 48% at weeks 0–3 to 14–29% later. Pair gaps IQR 22–70 d. | Informative selection into the 445 pairs is not acknowledged. Sicker participants contribute more pairs. | Report the missingness analysis. Weight by participant (or use inverse-probability-of-testing weights) as a sensitivity analysis. Report error by horizon. | 1–2 days | VERIFIED |
| F14 | A/C8 | data/C2 | Major | Median FC by site: Cedars 22.9, MGH 79.4, Cincinnati 181.4 µg/g (Kruskal p=1.8e-10). Diagnosis mix is imbalanced across sites. Site is not in the C1 or C2 models. When I re-ran with site + log read depth, current-FC species fell from 4 to 2 and pathways from 20 to 16 at FDR<0.05, with the top hits unchanged. | Site and batch confounding. | Add site and read depth to the LME. Add a leave-one-site-out sensitivity analysis to C1. | 1 day | VERIFIED |
| F15 | C8 | C2 | Major | `lme_signatures.py:461,541`: "LME-stable" means unadjusted p<0.05 in at least 4 of 5 training folds. Any two training folds share about 75% of their participants. The protocol's 100 participant-cluster bootstraps were not done. | This is not replication. The stability is inflated by data overlap. | Use complementary-pair subsampling (half samples) or cluster bootstrap with selection probabilities, as the protocol specifies. | 1–2 days | VERIFIED |
| F16 | C8 | C2 | Major | ADR-014 (2026-11-16) was written after the pooled future-FC null result (2026-11-13). BH is applied within each subtype × family × target (about 18 families) with no overall control. `subtype_stratified.py:194` runs `pearsonr` over about 500 correlated features (CD/UC r=-0.117, p=0.011). nonIBD has 106 hits from 19 people. | Post hoc forking paths. The p-value assumes independent features. | Label the analysis exploratory. Apply hierarchical or global FDR. Use a permutation test (shuffling participants) for the CD/UC correlation. Leave-one-participant-out for nonIBD. | 1–2 days | VERIFIED |
| F17 | C8 | C2 | Major | Among retained species, 65% of values are zero. The pseudocount is half the minimum positive value (~7.5e-7), so a zero becomes log ≈ −14. No zero-handling sensitivity analysis (protocol §6.3). | CLR features largely encode presence/absence. Results may depend on the pseudocount. | Repeat the top analyses with a 1e-5 pseudocount, multiplicative replacement, and a presence/absence + abundance model. | 1 day | VERIFIED data; impact ASSUMED |
| F18 | C8 | C2 | Minor | Covariates: diagnosis, antibiotics, immunosuppressants, age, sex (`run_c2.py:50-51`). No biologics, 5-ASA, steroids separately, disease extent, or BMI. My within/between decomposition shows the top current-FC hits hold within participants (e.g., KETOGLUCONMET within-participant β 0.092, p=8e-5). | Residual confounding. | Add these covariates. Report the within-participant effects; they are a strength. | 1 day | VERIFIED |
| F19 | C11 | C2 | Major | `cross_omic_attention.py:104-105`: the clinical skip for future FC includes index FC. Future OOF R² is 0.466; OLS AR(1) alone gives 0.473. Current-FC R² is 0.04. Zero stable attention pairs. | Attention contributes nothing measurable. Web copy says "links 120 species and 361 pathways" (it screens 35 × 50). | Report a skip-only ablation. Move the attention model to the supplement, or drop it. No mechanistic language. | Hours | VERIFIED |
| F20 | D12 | C1/C3 | Major | No µg/g errors, cutoff classification, or decision-curve analysis anywhere. Median absolute error: model 44.6 vs persistence 27.5 µg/g. 3-class agreement at 50/250: 63% vs 69%. `schema_mapping.yaml` flags a "unit discrepancy" (`fecalcal_ng_ml`). The assay is not stated. Maximum FC is 493.7 µg/g with no values above 500 across 636 measurements. | Not clinically interpretable. Possible upper truncation of the assay range. | Add µg/g errors, a confusion matrix at 50/250, and DCA for FC≥250. Document assay and range from HMP2 protocols; treat as censored if a ULOQ exists. | 1–2 days | VERIFIED; truncation ASSUMED |
| F21 | D13 | data | Major | Of 125 participants with known age, 58 (46%) were under 18 at consent. Minimum age 6, 6 missing. 16 participants from MGH Pediatrics. All five sites are US, and the cohort is 2013–2016. | Pediatric and adult data are mixed with no stratified reporting. Diet advice for children needs pediatric input. Generalizability is limited. | Add an age-stratified Table 1 and results. Exclude children from any C4 scope or handle them separately. | Hours | VERIFIED |
| F22 | B7 | all | Major | Deviations from the frozen protocol: (a) protocol §4.2 eligibility is "confirmed CD or UC", but nonIBD (85 of 371 dev pairs) is in C1 training and evaluation; (b) the co-primary 30–90 d and 14–56 d windows were never modeled; (c) the ≤14 d matching sensitivity was never modeled; (d) the medication-change sensitivity was never run, yet tracker P1-09 is marked "Done"; (e) the C2 100-bootstrap and SHAP were not done; (f) the Δy reformulation and subtype analyses were added after results were seen; (g) the MetaPhlAn2/HUMAnN2 sensitivity check (P2-05) is still pending. | Undisclosed deviations. | List every deviation with its date in the Methods. Run (b)–(d) or declare them dropped. | 2–3 days | VERIFIED (`grep` shows `consecutive_le14d`, `in_30_90d`, `medication_changed` used only in `cohort.py`) |
| F23 | F19 | report | Major | Report Table 4.1 differs from `c3_summary.json` (M5 widths 1.287/0.931/1.320 vs 1.253/0.975/1.260; M_guild_delta cluster coverage 91.64% vs 93.26%). The §2.2 sources `c1_model_benchmark_results.csv` and `c1_model_summary.json` are missing. Persistence MAE is unexplained: 0.2669 vs 0.2687 in different tables. "66/66 tests" is stale. | Numbers cannot be traced to artifacts. | Generate every table from the JSON outputs. Restore or remove §2.2. | 1 day | VERIFIED |
| F24 | F19 | repro | Major | `pyproject.toml` omits torch, statsmodels, fastapi, and joblib and uses `>=` pins. No lock file. The U2 bounds shift by up to 0.078 with the scikit-learn version (`export_audit.json`; coverage 90.84% vs 90.57%). Headline numbers come from Colab-only runs. Tests write into `reports/`. | Not reproducible from the repository. | Pin exact versions (lock file or container). Rerun everything from one command. Set deterministic torch flags. | 1–2 days | VERIFIED |
| F25 | D15 | webapp | Major | Hero: "Forecasting gut inflammation weeks before a flare strikes, from the stool microbiome" (`story.js:24`), which F2 and F3 contradict. The "Forecast" step merges three different models' best metrics (`story.js:78`). Claims known to be wrong (C-1 to C-4, `story.js:4-11`) are still published. "Standard AI" for U1. Disclaimer exists ("Research demo, not medical advice", `story.js:190,199`). | Overclaiming in public-facing material. | Rewrite the copy to match the reframed paper. Add a "For research use only; not for clinical decision-making" banner on the simulator. | Hours | VERIFIED |
| F26 | D15 | webapp | Minor | `webapp/simulator.py:8` and ADR-015 call the level ENet "C1 Combo A" (Combo A is Δy, MAE 0.2769). `api.py:41` CORS `*`. | Mislabelled model. | Relabel the model. Restrict CORS if the app is hosted. | Hours | VERIFIED |
| F27 | D15 | webapp | Minor | A per-patient future-FC forecaster with intervals, built on processed sequencing data, would likely fail FDA non-device CDS criteria 1 and 3 (2022 guidance) and fall under EU MDR Rule 11 (class IIa or higher) if offered for clinical use. | Software-as-a-medical-device exposure if framed as a clinical tool. | Keep it as an explicitly non-clinical research demo with no patient-facing input path. | Hours | ASSUMED (regulatory reading) |
| F28 | F20 | report | Major | The report has no ethics/IRB statement, HMP2 data-use statement, data/code availability, AI-assistance disclosure, or funding/COI. Limitations are 3 bullets (`report:171-175`). The web app republishes per-participant HMP2 values (`site_data.json`). | Required by all three journals. | Add these statements. Confirm IBDMDB/dbGaP terms allow redistributing participant-level derived values. | Hours | VERIFIED absent; terms ASSUMED |
| F29 | A3 | data | Minor | All models use MetaPhlAn3/HUMAnN3 only (`features.py:247-248`). No mixing, so version is not a confounder. The v2 sensitivity check is pending. | — | Run P2-05 or drop the claim. | 1 day | VERIFIED |
| F30 | A1 | data | Minor | FC IQR in key_facts is 19.39–192.63; I get 17.0–218.2 (636 events). Event date = `date_of_receipt` (lab receipt), not collection date. | Small inconsistencies. | Correct the IQR. State the date proxy. | Hours | VERIFIED |
| F31 | E16 | C2 | Minor | Consistent with literature: Fusicatenibacter saccharivorans lower in active UC (Takeshita 2016); nitrate-reduction pathway rises with inflammation (Winter 2013); pathobiont/facultative-anaerobe expansion (Lloyd-Price 2019). In tension: Dialister invisus is depleted in CD (Joossens 2011), but here it has a positive future-FC β in CD. Not web-checked: Barnesiella, Alistipes indistinctus, B. fragilis. | Needs discussion. | Discuss the Dialister contradiction. Cite supporting work. | Hours | Partly VERIFIED (web) |
| F32 | E17 | framing | Major | A brief search found no prior paper forecasting FC with ML on IBDMDB. Not exhaustive. Related work: Braun 2019 (microbial instability precedes CD flares), IBSEN 2025 (microbiome and disease course). | Given F2, the novelty is not "microbiome improves forecasting". | Position the paper as a rigorous, leakage-free negative result plus within-person concurrent signatures. Run a systematic search. | 1 day | ASSUMED (search not exhaustive) |

What passed (VERIFIED), for balance:

- Participant split: zero overlap, and it reproduces.
- Joins use `site_sub_coll` and are filtered to `data_type`. Replicates are deduplicated.
- The trajectory store is causal: visits j ≤ k (`features.py:659-670`), history filtered to ≤ index date (`:1314`, `:1493`).
- Prevalence filter, pseudocount, CLR, and scaling are fit on training folds only.
- Pre-training is restricted to fit-fold participants (`trials_combinations.py:170-172`).
- The checkpoint-snooping bug was already fixed.
- I found no leakage.

## 4. Checklist compliance

### TRIPOD+AI (prediction model, C1/C3)

| Topic | Status | Note |
|---|---|---|
| Title identifies a prediction model study, target population, outcome | Partial | Population (pediatric + adult, nonIBD included) is not clear |
| Structured abstract | Missing | The abstract mixes components and headline metrics across models |
| Background / rationale, objectives | Met | |
| Data source, study dates, setting | Partial | Dates and sites not reported |
| Eligibility criteria | Partial | Deviates from the protocol (nonIBD included) |
| Outcome definition, timing, assay, blinding | Partial | Assay, units, and possible ceiling not stated |
| Predictors: definition and timing | Met | Causal timing documented |
| Sample size justification | Missing | |
| Missing data handling | Partial | Covariate imputation is described; informative FC testing is not |
| Analytical methods: model type, tuning, internal validation | Partial | Selection across ~180 configurations not disclosed as such |
| Performance measures incl. calibration | Missing | No calibration slope/intercept, no DCA |
| Class imbalance / fairness / subgroup | Partial | Diagnosis only. No site, age, or sex |
| Model output, intended use, users | Partial | Web app implies clinical use |
| Development vs evaluation data differences | Missing | No test or external evaluation |
| Ethics approval | Missing | |
| Funding, conflicts | Missing | |
| Protocol / registration | Partial | An internal protocol exists. Not registered. Deviations undisclosed |
| Data and code availability | Missing | |
| Patient and public involvement | Missing | |
| Participant flow, numbers per partition | Met | Counts verified |
| Model specification / full presentation | Partial | Combo C stack is not fully specified for reuse |
| Performance with CIs | Missing | |
| Interpretation and limitations | Partial | Limitations incomplete |
| Usability / implementation | Missing | |

### STORMS (microbiome, C2)

| Topic | Status | Note |
|---|---|---|
| Abstract: design, population, sequencing method | Partial | |
| Study design, setting, dates | Partial | |
| Participants: eligibility, antibiotics/medication exclusions | Partial | Antibiotics are a covariate, not an exclusion; not stated |
| Ethics / consent | Missing | |
| Sample collection, storage, transport | Missing | Rely on HMP2 citation; must be stated |
| DNA extraction, library prep, sequencing platform, depth | Missing | Read depth not reported or adjusted |
| Bioinformatics: tools, versions, databases | Partial | MetaPhlAn3/HUMAnN3 named; DB versions missing |
| Contamination / negative controls | Missing | |
| Data transformation (normalization, zeros, CLR) | Partial | No pseudocount sensitivity |
| Statistical models, confounders, repeated measures | Partial | Random intercept yes. Site and read depth not adjusted |
| Multiple testing correction | Partial | Per family. Subtype families not controlled |
| Differential abundance results with effect sizes and CIs | Met | β, CI, FDR reported |
| Reproducibility: code, data, environment | Partial | Not pinned; Colab-only runs |
| Data availability statement | Missing | |
| Discussion of causality / functional potential | Met | Report §5 caveat |

### STROBE (observational elements)

Not yet met:

- Study design in the title
- Bias discussion (informative sampling, site)
- Participant flow figure in the report (one exists in feasibility figures)
- Descriptive Table 1
- Funding

## 5. Prioritized pre-submission fix list

1. **Decide the paper.** Drop C4 (F4). Reframe C1 as a negative or neutral result (F2, F32). Remove the "before a flare strikes" claims from the report and the web app (F25). *Hours.*
2. **Write a dated protocol amendment.** Name the final C1 model, the C3 system, and the metrics. List every deviation (F22, F5). *1 day.*
3. **Add the missing baselines and statistics.** AR(1) and mixed-effects AR baselines. Save OOF predictions for all models. Participant-bootstrap paired ΔMAE (M1 vs M2–M5, vs AR(1)). Pooled R², calibration slope. Persistence DirAcc as N/A (F2, F6, F7, F8). *2–3 days.*
4. **Rebuild C3 around the chosen model.** Correct the CV+ naming or implementation. Add CQR. Report participant-level coverage, site/age subgroups, all-arm risk–coverage with persistence on accepted subsets, widths in µg/g (F3, F9–F12). *3–5 days.*
5. **Unblind the test set once** and report it with CIs (F1). *1 day.*
6. **C2 robustness.** Site + read-depth adjustment, within/between decomposition, pseudocount sensitivity, bootstrap stability per protocol, a global or hierarchical FDR, a permutation test for CD/UC, and an explicit exploratory label on subtype results (F14–F18). *3–4 days.*
7. **Run the never-run sensitivity analyses** (30–90 d, 14–56 d, ≤14 d matching, medication change, v2) or declare them dropped (F22, F29). *2–3 days.*
8. **Clinical translation.** µg/g errors, cutoff confusion matrices, DCA, FC assay/units/ceiling, missingness analysis, age-stratified Table 1 (F13, F20, F21). *2 days.*
9. **Reproducibility and report hygiene.** Pin the environment, declare torch, stop tests writing into `reports/`, regenerate all tables from JSON, restore the §2.2 artifacts (F23, F24). *1–2 days.*
10. **Compliance text.** Ethics, data use, availability, AI disclosure, funding/COI, full limitations. Complete the TRIPOD+AI and STORMS checklists (F28). *1 day.*

Not fixable before submission: external validation (IBSEN III is 16S-only and needs an access request). State it as a limitation.

## 6. Draft Limitations paragraph

This study has important limitations.

- **One cohort, no external validation.** All analyses use a single cohort (IBDMDB/HMP2: five US centres, 2013–2016) with 93 participants contributing forecast pairs. Results were not validated externally, and the locked internal test set contains only 18 participants, so performance estimates are imprecise.
- **Mixed population.** About 46% of participants were under 18 at enrolment, and non-IBD controls were included. Results may not transfer to adult-only or IBD-only populations.
- **Informative measurement.** Fecal calprotectin was measured at roughly one-third of stool collections, more often early in follow-up, and more often in participants with higher average calprotectin. Forecast pairs may therefore over-represent more active disease. Intervals between measurements were irregular (median 56 days).
- **Site differences.** Calprotectin levels differed markedly between sites. The assay range was not independently verified, and values above about 500 µg/g were not observed.
- **No added value from microbiome features.** For next-visit forecasting, microbiome features did not improve accuracy beyond index calprotectin and clinical history. A simple autoregressive model performed comparably to the best machine-learning models.
- **Uncertainty is not per-patient.** Conformal coverage holds on average across visits and is not guaranteed for individual patients under repeated measurement. Coverage was lower in ulcerative colitis and at some sites.
- **Associations, not causes.** Microbial associations are observational and compositional. They may depend on zero handling and residual confounding by medication, and metagenomic pathways reflect functional potential rather than expression. Subtype-specific findings were exploratory and added after the pooled analysis.
- **Not for clinical use.** No component has been evaluated for clinical utility, and none should be used for clinical decision-making.

## 7. Sources (literature checks)

- Joossens et al., Gut 2011 — https://pubmed.ncbi.nlm.nih.gov/21209126/
- Takeshita et al., Inflamm Bowel Dis 2016 — https://pubmed.ncbi.nlm.nih.gov/27824645
- Lloyd-Price et al., Nature 2019 — https://pmc.ncbi.nlm.nih.gov/articles/PMC6650278
- Winter et al., Science 2013 — https://pubmed.ncbi.nlm.nih.gov/23393266/
- Braun et al., Am J Gastroenterol 2019 (PMID 30741738) — https://pubmed.ncbi.nlm.nih.gov/30741738/
- IBSEN fecal microbiome inception cohort, 2025 — https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12491950/
