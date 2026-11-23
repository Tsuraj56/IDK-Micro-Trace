# STROBE checklist (cohort studies) for MICRO-TRACE

- Guideline: STROBE Statement, checklist of items for reports of cohort studies (22 items, with sub-items; von Elm et al. 2007).
- Sources: https://www.strobe-statement.org/checklists/ and the cohort checklist PDF https://www.strobe-statement.org/download/strobe-checklist-cohort-studies-pdf (items read from the PDF text). Access date: 2026-11-23.
- Manuscript checked: `docs/manuscript/manuscript.md` (draft v0.1, 2026-11-23). The study is a retrospective analysis of a prospective cohort; the exposure is the microbiome profile and the outcome is next-visit FC. STROBE items marked * (separate information for exposed and unexposed) do not apply because exposures are continuous.
- Status key: ADDRESSED, PARTIAL, NOT ADDRESSED, N/A.

| Item | Short text | Status | Where in manuscript / reason |
|---|---|---|---|
| 1a | Study design in title or abstract with common term | ADDRESSED | Title ("longitudinal evaluation ... cohort"), Abstract |
| 1b | Informative balanced abstract | ADDRESSED | Abstract (structured) |
| 2 | Background and rationale | ADDRESSED | 1 Introduction |
| 3 | Objectives, pre-specified hypotheses | ADDRESSED | 1 Introduction (C1-C3; conclusion rule) |
| 4 | Key design elements early | ADDRESSED | Abstract, 2.1 |
| 5 | Setting, locations, dates (recruitment, exposure, follow-up, data collection) | PARTIAL | "Five US centres, 2013-2016" only in 5 Limitations; no Methods statement |
| 6a | Eligibility, selection sources and methods, follow-up methods | PARTIAL | 2.1-2.2 (index-visit rules, IBD-only); HMP2 recruitment and follow-up schedule not described |
| 6b | Matching criteria | N/A | Not a matched study |
| 7 | Define outcomes, exposures, predictors, confounders, effect modifiers | ADDRESSED | 2.1, 2.3, 2.4 (covariates, CD/UC interaction) |
| 8 | Data sources and measurement details per variable | PARTIAL | FC assay (2.1) and covariate fields (2.3); sequencing and metadata generation not described beyond product names and dates |
| 9 | Efforts to address bias | ADDRESSED | 2.2-2.3 (participant-grouped, leak-free), 2.6 (sealed test), 3.1, 5 |
| 10 | How study size was arrived at | PARTIAL | Fixed by cohort; MDE for test set (2.6, 3.2); no explicit statement |
| 11 | Handling of quantitative variables, groupings | ADDRESSED | 2.3-2.4, 3.2 (CLR, log10 FC, floor, cutoffs) |
| 12a | Statistical methods incl. confounding control | ADDRESSED | 2.3-2.5 |
| 12b | Subgroups and interactions | ADDRESSED | 2.4 (CD/UC interaction), 3.4 |
| 12c | Missing data | ADDRESSED | 2.2, 2.3, 3.1 |
| 12d | Loss to follow-up | PARTIAL | Informative FC testing over follow-up (3.1, 5); no account of participants lost from HMP2 follow-up |
| 12e | Sensitivity analyses | ADDRESSED | 2.3 (P-1, P-4, all-participant), 2.4 |
| 13a | Numbers at each stage | ADDRESSED | 2.1-2.2, 3.1, Figure 1 |
| 13b | Reasons for non-participation at each stage | PARTIAL | Visit exclusion reasons (replicates, failed profiles) in 2.1-2.2; reasons participants lack FC pairs not tabulated |
| 13c | Flow diagram | ADDRESSED | Figure 1 |
| 14a | Participant characteristics, exposures, confounders | ADDRESSED | 3.1, Table 1 |
| 14b | Missing data per variable of interest | PARTIAL | Age missing in test partition (Table 1); no per-covariate missingness table |
| 14c | Follow-up time summary | PARTIAL | Median pair horizon 54 days (3.1); total follow-up per participant not summarised |
| 15 | Outcome events or summary measures over time | ADDRESSED | 3.1, 3.2 (58 events, 23 new flares) |
| 16a | Unadjusted and adjusted estimates with precision | ADDRESSED | 3.2, 3.3 (beta with 95% CI, FDR) |
| 16b | Category boundaries for categorised continuous variables | ADDRESSED | 2.3, 3.2 (250 ug/g, +0.30 rise, 2-fold), 3.1 (age 18) |
| 16c | Translate relative to absolute risk | N/A | No relative risk estimates reported |
| 17 | Other analyses (subgroups, sensitivity) | ADDRESSED | 3.2, 3.3, 3.4 |
| 18 | Key results vs objectives | ADDRESSED | 4.1, 6 |
| 19 | Limitations; direction and magnitude of bias | PARTIAL | 5 Limitations lists sources; direction and magnitude of bias seldom stated |
| 20 | Cautious overall interpretation | ADDRESSED | 4.1-4.4 |
| 21 | Generalisability | ADDRESSED | 5 (one cohort, age, no external validation), 6 |
| 22 | Funding and role of funders (incl. original study) | NOT ADDRESSED | TODO in 7 Declarations; source-study funding not mentioned |

## Counts

See the final report for the computed counts (status tokens in the table above are the source).

## Actionable list: items the manuscript should add

1. Items 5 and 6a: a Methods paragraph with recruitment period, follow-up schedule, centres and HMP2 eligibility [[OWNER: confirm from the HMP2 primary publication]].
2. Item 8: brief description of how HMP2 generated sequencing, metadata and FC data (cite Lloyd-Price 2019); see STORMS 4.x.
3. Item 10: one sentence that study size was fixed by the cohort.
4. Items 12d and 14c: report HMP2 follow-up completeness and participant-level follow-up time.
5. Item 13b: tabulate why participants or visits lack a usable FC pair.
6. Item 14b: add missingness per covariate (supplement).
7. Item 19: state direction and expected magnitude of the main biases (informative testing, receipt-date jitter, assay floor).
8. Item 22: funding statement for this analysis and acknowledgement of source-study funding [[OWNER: ...]].
