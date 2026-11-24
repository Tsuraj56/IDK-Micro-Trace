# TRIPOD+AI checklist for MICRO-TRACE (C1 forecasting and C3 conformal intervals)

> Scored on manuscript draft v0.3 and not re-scored on v0.4. In v0.4, old Section 2.7 is 2.8, 4.3 is 4.4 and 4.4 is 4.5; the full test-stage record of 2.6 moved to Supplementary Note 1; 2.7 and 3.5 (post hoc models per group) and 4.3 are new.

- Guideline: TRIPOD+AI statement, Collins GS, Moons KGM, Dhiman P, et al. BMJ 2024;385:e078378 (27 items, 52 sub-items). D = development, E = evaluation.
- Sources: https://www.tripod-statement.org/ and https://www.bmj.com/content/385/bmj-2023-078378 (BMJ page returned HTTP 403). Item list read from the open-access full text at https://pmc.ncbi.nlm.nih.gov/articles/PMC11019967/. Access date: 2026-11-23. The text was read through a summarising fetch tool and re-paraphrased here, so verify numbering against the official checklist PDF before submission.
- Manuscript checked: `docs/manuscript/manuscript.md` (draft v0.1) and `docs/manuscript/tables/tableS1.md`, re-scored 2026-11-24 after the manuscript revision. The study both develops (nested family selection on 56 development participants) and evaluates (13-participant test set), so D and E items both apply.
- Status key: ADDRESSED = manuscript text covers it; PARTIAL = covered in part (gap stated); NOT ADDRESSED = absent or only a TODO placeholder; N/A = not applicable (reason given). Sections are manuscript headings (Abstract, 1 Introduction, 2.x Methods, 3.x Results, 4.x Discussion, 5 Limitations, 6 Conclusions, 7 Declarations).
- The TRIPOD+AI for Abstracts checklist is a separate document; item 2 is assessed only superficially.

| Item | Short text | Status | Where in manuscript / reason |
|---|---|---|---|
| 1 | Title states model development/evaluation, population, outcome | ADDRESSED | Title (forecast, calprotectin, longitudinal evaluation, IBDMDB/HMP2) |
| 2 | Abstract follows TRIPOD+AI for Abstracts | PARTIAL | Abstract is structured but has not been checked against the TRIPOD+AI for Abstracts list. Gap (author can add) |
| 3a | Healthcare context, diagnostic vs prognostic, rationale, existing models | ADDRESSED | 1 Introduction |
| 3b | Target population, role in care pathway, intended users | ADDRESSED | 1 Introduction (population, early-flare-signal purpose); 5 Intended use (research only, not for clinical users or a place in monitoring) |
| 3c | Known health inequalities between sociodemographic groups | NOT ADDRESSED | No discussion of known inequalities; 5 Subgroups says only that no inequality-related claim is made. Gap (author can add) |
| 4 | Objectives, development vs evaluation | ADDRESSED | 1 Introduction (C1, C3) |
| 5a | Data sources, why chosen, representativeness | ADDRESSED | 2.1; representativeness in 5 Limitations |
| 5b | Dates of data collection, accrual, follow-up | ADDRESSED | 2.1 (laboratory receipt dates 2013-12-11 to 2016-08-22; one-year follow-up; source study paragraph) |
| 6a | Setting, number and location of centres | ADDRESSED | 2.1 (five US centres named: Cincinnati, MGH Pediatrics, Emory, MGH, Cedars-Sinai) |
| 6b | Eligibility criteria | ADDRESSED | 2.1 (HMP2 approach criteria and exclusions listed) and 2.1-2.2 (index-visit and IBD-only rules) |
| 6c | Treatments received and how handled | PARTIAL | 2.3 (dated antibiotic and immunosuppressant status as predictors), 5 Covariates; no summary of treatments by partition. Gap (author can add) |
| 7 | Pre-processing and quality checks, consistency across groups | PARTIAL | 2.1, 2.2 (replicate removal, all-zero failed profiles), 2.3 (train-only preprocessing); consistency across sociodemographic groups not discussed. Gap (author can add) |
| 8a | Outcome definition, horizon, assessment, choice, consistency across groups | ADDRESSED | 2.1 (next-visit log10(FC+1), assay), 2.3 |
| 8b | Assessor qualifications if outcome subjective | N/A | FC is a laboratory ELISA value, not a subjective assessment |
| 8c | Blinding of outcome assessment | ADDRESSED | 5 Subgroups and fairness (outcome assessment not blinded in any formal sense; FC is an assay result) |
| 9a | How initial predictors were chosen, pre-selection | ADDRESSED | 2.3 (arms M1-M5, curated guild allowlist, prevalence filter) |
| 9b | Predictor definitions, timing, blinding | ADDRESSED | 2.1 (only information on or before index visit), 2.3 |
| 9c | Assessor qualifications if predictor subjective | N/A | Predictors are record fields and sequencing outputs (HBI/SCCAI are clinical scores; not discussed) |
| 10 | Sample size justification per dataset | ADDRESSED | 5 Subgroups and fairness (sample size fixed by the cohort); MDE for test set in 2.6 and 3.2 Power |
| 11 | Missing data handling and omissions | ADDRESSED | 2.3 (missingness indicators), 2.2, 3.1 (informative testing) |
| 12a | How data were partitioned | ADDRESSED | 2.2 (seed 42, stratified by diagnosis, five grouped folds) |
| 12b | Predictor handling (transform, scaling) | ADDRESSED | 2.3 (CLR, prevalence filter, imputation, scaling, one-hot) |
| 12c | Model type, rationale, building steps, tuning, internal validation | PARTIAL | 2.3 (four families, nested selection with inner participant-grouped CV); hyperparameter grids and inner-fold count not given. Gap (author can add) |
| 12d | Heterogeneity across clusters (centres) | ADDRESSED | 2.2-2.3 (participant clustering in folds and bootstrap; site covariate); 3.2 and Table S1 (development error by site with intervals, small sites withheld) |
| 12e | Performance measures, plots, model comparisons | ADDRESSED | 2.3, 2.5, 3.2 secondary endpoints |
| 12f | Model updating (recalibration) | N/A | No updating of the final model for evaluation; Platt calibration of the secondary probability is frozen before test (2.3, 2.6) |
| 12g | How predictions were generated for evaluation | ADDRESSED | 2.6 (frozen models applied to test set) |
| 13 | Class imbalance methods | ADDRESSED | 5 Subgroups and fairness (no class-imbalance method used); 58 events in 286 pairs (3.2) |
| 14 | Fairness approaches | PARTIAL | Table S1 and 3.4 report error and coverage by age group, diagnosis, site; 5 states sex, race or ancestry were not analysed and no rationale is given. Gap (author can add) |
| 15 | Model output; thresholds and how set | ADDRESSED | 2.1, 2.3 (250 ug/g, +0.30 rise, 2-fold direction), Platt calibration |
| 16 | Differences between development and evaluation data | PARTIAL | 3.2 notes different participants and horizons; Table 1 covers both partitions; 3.1 'Test outcomes are not described'. Gap (author can add) |
| 17 | Ethics committee and consent or waiver | PARTIAL | 7 Ethics gives the source-study IRBs and written consent; secondary-analysis ethics position is an [[OWNER]] placeholder. Gap (owner) |
| 18a | Funding and funder role | NOT ADDRESSED | 7 Declarations: [[OWNER: funding and competing interests]] placeholder. Gap (owner) |
| 18b | Conflicts of interest | NOT ADDRESSED | 7 Declarations: [[OWNER]] placeholder. Gap (owner) |
| 18c | Where protocol is accessible | PARTIAL | Protocol Amendment 1 (frozen 2026-11-23) cited in 1 and 2; the location where readers can access it is not stated. Gap (owner) |
| 18d | Registration | NOT ADDRESSED | No statement about registration. Gap (owner) |
| 18e | Data availability | PARTIAL | 7 Data and code availability: source data at ibdmdb.org and SRA PRJNA398089; per-feature C2 results in a repository path; archive and redistribution terms are an [[OWNER]] placeholder. Gap (owner) |
| 18f | Code availability | NOT ADDRESSED | 2.7 and 7: [[OWNER: repository URL or archive DOI]] placeholder. Gap (owner) |
| 19 | Patient and public involvement | NOT ADDRESSED | No statement. Gap (owner) |
| 20a | Participant flow, numbers with/without outcome | ADDRESSED | 2.1-2.2, 3.1, Figure 1 |
| 20b | Participant characteristics overall and by source | ADDRESSED | 3.1, Table 1 |
| 20c | Evaluation vs development distributions of predictors and outcome | PARTIAL | Table 1 compares characteristics; 3.1 'Test outcomes are not described'. Gap (author can add) |
| 21 | Participants and events per analysis | ADDRESSED | 3.2 (pairs, 58 events, 225 non-flare pairs, 23 new flares), 3.4 |
| 22 | Full model details for predictions | ADDRESSED | 3.2 Final model (equation) and Table S1 (coefficients for primary and all-participant fits, intercept, terms) |
| 23a | Performance with confidence intervals, key subgroups | ADDRESSED | 3.2, 3.4, Tables 2 and 4 |
| 23b | Heterogeneity of performance across clusters | ADDRESSED | Table S1 (error by site, with intervals where 10 or more participants), 3.4 subgroup coverage |
| 24 | Results of model updating | N/A | No updating performed (see 12f) |
| 25 | Interpretation vs objectives and prior studies, incl. fairness | PARTIAL | 4.1, 4.2 interpret against objectives and prior studies; fairness appears only as a 5 limitation. Gap (author can add) |
| 26 | Limitations: bias, uncertainty, generalisability | ADDRESSED | 5 Limitations |
| 27a | Handling of poor-quality or unavailable inputs | ADDRESSED | 3.2 Final model (needs only index FC and elapsed days; a missing or failed microbiome profile does not affect it; no index FC gives no forecast) |
| 27b | Who handles inputs / expertise required | PARTIAL | 5 Intended use and Not for clinical use; who handles inputs and expertise required not described. Gap (author can add) |
| 27c | Next steps for applicability and generalisability | ADDRESSED | 5 (IBSEN III external validation deferred), 6 |

## Counts (re-scored 2026-11-24)

- ADDRESSED: 30
- PARTIAL: 12
- NOT ADDRESSED: 6
- N/A: 4
- Total: 52

## Remaining gaps (items not ADDRESSED, by who can close them)

Owner (needs facts only the author has)
- Items 17, 18a, 18b: ethics position for this secondary analysis, funding and competing interests.
- Items 18c, 18d: where Protocol Amendment 1 is archived for readers and whether the study was registered.
- Items 18e, 18f: code repository or archive DOI, licence, redistribution of derived participant-level values.
- Item 19: statement on patient and public involvement.

Source study (not reported by the source paper)
- None identified for this checklist.

Author can add
- Item 2: check the abstract against TRIPOD+AI for Abstracts.
- Item 3c: discuss known inequalities (for example age mix, testing access) or state none are documented.
- Item 6c: summarise antibiotic and immunosuppressant use by partition.
- Item 7: say whether preprocessing consistency across sociodemographic groups was checked.
- Item 12c: hyperparameter grids and inner-fold count (supplement is acceptable).
- Items 14 and 25: rationale for not analysing sex, race or ancestry, and a fairness sentence in the Discussion; sex strata could be added to Table S1.
- Items 16 and 20c: development versus test outcome distribution, or a reason it is withheld.
- Item 27b: who supplies the inputs and what expertise is needed (research use only).
