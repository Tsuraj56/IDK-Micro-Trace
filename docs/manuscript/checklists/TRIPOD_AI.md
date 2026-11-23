# TRIPOD+AI checklist for MICRO-TRACE (C1 forecasting and C3 conformal intervals)

- Guideline: TRIPOD+AI statement, Collins GS, Moons KGM, Dhiman P, et al. BMJ 2024;385:e078378 (27 items, 52 sub-items). D = development, E = evaluation.
- Sources: https://www.tripod-statement.org/ and https://www.bmj.com/content/385/bmj-2023-078378 (BMJ page returned HTTP 403). Item list read from the open-access full text at https://pmc.ncbi.nlm.nih.gov/articles/PMC11019967/. Access date: 2026-11-23. The text was read through a summarising fetch tool and re-paraphrased here, so verify numbering against the official checklist PDF before submission.
- Manuscript checked: `docs/manuscript/manuscript.md` (draft v0.1, 2026-11-23). The study both develops (nested family selection on 56 development participants) and evaluates (13-participant test set), so D and E items both apply.
- Status key: ADDRESSED = manuscript text covers it; PARTIAL = covered in part (gap stated); NOT ADDRESSED = absent or only a TODO placeholder; N/A = not applicable (reason given). Sections are manuscript headings (Abstract, 1 Introduction, 2.x Methods, 3.x Results, 4.x Discussion, 5 Limitations, 6 Conclusions, 7 Declarations).
- The TRIPOD+AI for Abstracts checklist is a separate document; item 2 is assessed only superficially.

| Item | Short text | Status | Where in manuscript / reason |
|---|---|---|---|
| 1 | Title states model development/evaluation, population, outcome | ADDRESSED | Title (forecast, calprotectin, longitudinal evaluation, IBDMDB/HMP2) |
| 2 | Abstract follows TRIPOD+AI for Abstracts | PARTIAL | Abstract is structured but has not been checked against the abstract checklist |
| 3a | Healthcare context, diagnostic vs prognostic, rationale, existing models | ADDRESSED | 1 Introduction |
| 3b | Target population, role in care pathway, intended users | PARTIAL | 1 Introduction gives population and an early-flare-signal purpose; intended users and pathway position not stated |
| 3c | Known health inequalities between sociodemographic groups | NOT ADDRESSED | No discussion of inequalities |
| 4 | Objectives, development vs evaluation | ADDRESSED | 1 Introduction (C1, C3) |
| 5a | Data sources, why chosen, representativeness | ADDRESSED | 2.1; representativeness in 5 Limitations |
| 5b | Dates of data collection, accrual, follow-up | PARTIAL | One-year follow-up in 1; "2013-2016" only in 5 Limitations; not in Methods |
| 6a | Setting, number and location of centres | PARTIAL | "Five US centres" only in 5 Limitations |
| 6b | Eligibility criteria | PARTIAL | 2.1/2.2 define index visits and the IBD-only population; HMP2 recruitment criteria not described |
| 6c | Treatments received and how handled | PARTIAL | 2.3 (dated antibiotic and immunosuppressant status as predictors), 5 Limitations; no summary of treatments by partition |
| 7 | Pre-processing and quality checks, consistency across groups | PARTIAL | 2.1, 2.2 (replicate removal, all-zero failed profiles), 2.3 (train-only preprocessing); consistency across sociodemographic groups not discussed |
| 8a | Outcome definition, horizon, assessment, choice, consistency across groups | ADDRESSED | 2.1 (next-visit log10(FC+1), assay), 2.3 |
| 8b | Assessor qualifications if outcome subjective | N/A | FC is a laboratory ELISA value, not a subjective assessment |
| 8c | Blinding of outcome assessment | NOT ADDRESSED | No statement |
| 9a | How initial predictors were chosen, pre-selection | ADDRESSED | 2.3 (arms M1-M5, curated guild allowlist, prevalence filter) |
| 9b | Predictor definitions, timing, blinding | ADDRESSED | 2.1 (only information on or before index visit), 2.3 |
| 9c | Assessor qualifications if predictor subjective | N/A | Predictors are record fields and sequencing outputs (HBI/SCCAI are clinical scores; not discussed) |
| 10 | Sample size justification per dataset | PARTIAL | Cohort size fixed by data; MDE for test set in 2.6 and 3.2 Power; no development-set precision argument |
| 11 | Missing data handling and omissions | ADDRESSED | 2.3 (missingness indicators), 2.2, 3.1 (informative testing) |
| 12a | How data were partitioned | ADDRESSED | 2.2 (seed 42, stratified by diagnosis, five grouped folds) |
| 12b | Predictor handling (transform, scaling) | ADDRESSED | 2.3 (CLR, prevalence filter, imputation, scaling, one-hot) |
| 12c | Model type, rationale, building steps, tuning, internal validation | PARTIAL | 2.3 (four families, nested selection, grouped CV); hyperparameter grids and inner-fold count not given |
| 12d | Heterogeneity across clusters (centres) | PARTIAL | Participant clustering handled in bootstrap and folds; site is a covariate (2.3); no per-site performance in manuscript |
| 12e | Performance measures, plots, model comparisons | ADDRESSED | 2.3, 2.5, 3.2 secondary endpoints |
| 12f | Model updating (recalibration) | N/A | No updating of the final model for evaluation; Platt calibration of the secondary probability is frozen before test (2.3, 2.6) |
| 12g | How predictions were generated for evaluation | ADDRESSED | 2.6 (frozen models applied to test set) |
| 13 | Class imbalance methods | NOT ADDRESSED | No statement that none was used; 58 events in 286 pairs for the 250 ug/g endpoint (3.2) |
| 14 | Fairness approaches | PARTIAL | 3.4 reports subgroup coverage by diagnosis and index FC; no analysis by age group or sex and no rationale |
| 15 | Model output; thresholds and how set | ADDRESSED | 2.1, 2.3 (250 ug/g, +0.30 rise, 2-fold direction), Platt calibration |
| 16 | Differences between development and evaluation data | PARTIAL | 3.2 notes different participants and horizons; Table 1 covers both partitions; test outcomes not described |
| 17 | Ethics committee and consent or waiver | NOT ADDRESSED | 7 Declarations holds only a TODO; see `declarations_draft.md` |
| 18a | Funding and funder role | NOT ADDRESSED | TODO in 7 Declarations |
| 18b | Conflicts of interest | NOT ADDRESSED | TODO in 7 Declarations |
| 18c | Where protocol is accessible | PARTIAL | Protocol Amendment 1 (frozen 2026-11-23) cited in 1 and 2; location for readers not stated |
| 18d | Registration | NOT ADDRESSED | No statement that the study was not registered |
| 18e | Data availability | NOT ADDRESSED | TODO in 7 Declarations |
| 18f | Code availability | NOT ADDRESSED | TODO in 2.7 and 7 Declarations |
| 19 | Patient and public involvement | NOT ADDRESSED | No statement |
| 20a | Participant flow, numbers with/without outcome | ADDRESSED | 2.1-2.2, 3.1, Figure 1 |
| 20b | Participant characteristics overall and by source | ADDRESSED | 3.1, Table 1 |
| 20c | Evaluation vs development distributions of predictors and outcome | PARTIAL | Table 1 compares characteristics; "Test outcomes are not described" (3.1) |
| 21 | Participants and events per analysis | ADDRESSED | 3.2 (pairs, 58 events, 225 non-flare pairs, 23 new flares), 3.4 |
| 22 | Full model details for predictions | NOT ADDRESSED | Final model (LAD AR(1)+horizon) coefficients not reported in text or Tables 1-4 |
| 23a | Performance with confidence intervals, key subgroups | ADDRESSED | 3.2, 3.4, Tables 2 and 4 |
| 23b | Heterogeneity of performance across clusters | PARTIAL | Subgroup coverage in 3.4; no per-site or per-participant spread |
| 24 | Results of model updating | N/A | No updating performed (see 12f) |
| 25 | Interpretation vs objectives and prior studies, incl. fairness | ADDRESSED | 4.1, 4.2 (fairness not discussed; see item 14) |
| 26 | Limitations: bias, uncertainty, generalisability | ADDRESSED | 5 Limitations |
| 27a | Handling of poor-quality or unavailable inputs | NOT ADDRESSED | Not discussed |
| 27b | Who handles inputs / expertise required | PARTIAL | 5 "Not for clinical use"; no description of intended operation or user expertise |
| 27c | Next steps for applicability and generalisability | ADDRESSED | 5 (IBSEN III external validation deferred), 6 |

## Counts

See the final report for the computed counts (status tokens in the table above are the source).

## Actionable list: items the manuscript should add

1. Item 3c: add two sentences on inequalities (about 46% of participants minors; testing access; ancestry data) or state none are documented in the source.
2. Items 3b and 27b: state the intended use (research evaluation only), users, and position in monitoring.
3. Items 5b, 6a, 6b: add recruitment period, five US centres, and HMP2 eligibility to 2.1 [[OWNER: confirm from the HMP2 primary publication]].
4. Items 8c and 13: one sentence each (no outcome blinding relevant for an assay; no class-imbalance method used).
5. Item 10: add a development-set precision argument or say sample size was fixed by the cohort.
6. Item 12c: report hyperparameter grids and inner-fold count (supplement is acceptable).
7. Items 12d and 23b: report performance by study site (or a leave-one-site-out result) and state heterogeneity.
8. Items 14 and 25: add a short fairness statement including age group and sex.
9. Items 17, 18a, 18b, 18e, 18f: replace TODOs with text from `declarations_draft.md` after owner review.
10. Items 18c and 18d: state where Protocol Amendment 1 is archived and that the study was not formally registered [[OWNER: confirm and give time-stamp location]].
11. Item 19: state "no patient or public involvement".
12. Item 20c: add development vs test outcome distribution only if the sealed-test rule allows; otherwise state why it is withheld.
13. Item 22: report the final model equation (intercept, index FC and horizon coefficients).
14. Item 27a: one sentence on handling missing or failed inputs (the final model needs only index FC and horizon).
15. Item 2: check the abstract against TRIPOD+AI for Abstracts.
