# STROBE checklist (cohort studies) for MICRO-TRACE

> Scored on manuscript draft v0.3 and not re-scored on v0.4. In v0.4, old Section 2.7 is 2.8, 4.3 is 4.4 and 4.4 is 4.5; the full test-stage record of 2.6 moved to Supplementary Note 1; 2.7 and 3.5 (post hoc models per group) and 4.3 are new.

- Guideline: STROBE Statement, checklist of items for reports of cohort studies (22 items, with sub-items; von Elm et al. 2007).
- Sources: https://www.strobe-statement.org/checklists/ and the cohort checklist PDF https://www.strobe-statement.org/download/strobe-checklist-cohort-studies-pdf (items read from the PDF text). Access date: 2026-11-23.
- Manuscript checked: `docs/manuscript/manuscript.md` (draft v0.1) and `docs/manuscript/tables/tableS1.md`, re-scored 2026-11-24 after the manuscript revision. The study is a retrospective analysis of a prospective cohort; the exposure is the microbiome profile and the outcome is next-visit FC. STROBE items marked * (separate information for exposed and unexposed) do not apply because exposures are continuous.
- Status key: ADDRESSED, PARTIAL, NOT ADDRESSED, N/A.

| Item | Short text | Status | Where in manuscript / reason |
|---|---|---|---|
| 1a | Study design in title or abstract with common term | ADDRESSED | Title ("longitudinal evaluation ... cohort"), Abstract |
| 1b | Informative balanced abstract | ADDRESSED | Abstract (structured) |
| 2 | Background and rationale | ADDRESSED | 1 Introduction |
| 3 | Objectives, pre-specified hypotheses | ADDRESSED | 1 Introduction (C1-C3; conclusion rule) |
| 4 | Key design elements early | ADDRESSED | Abstract, 2.1 |
| 5 | Setting, locations, dates (recruitment, exposure, follow-up, data collection) | ADDRESSED | 2.1 Source study (five US centres, receipt dates 2013-12-11 to 2016-08-22, one-year follow-up, collection schedule) |
| 6a | Eligibility, selection sources and methods, follow-up methods | ADDRESSED | 2.1 Source study (approach and exclusion criteria, collection schedule) and 2.1-2.2 (index-visit rules, IBD-only) |
| 6b | Matching criteria | N/A | Not a matched study |
| 7 | Define outcomes, exposures, predictors, confounders, effect modifiers | ADDRESSED | 2.1, 2.3, 2.4 (covariates, CD/UC interaction) |
| 8 | Data sources and measurement details per variable | ADDRESSED | 2.1 (FC assay, metadata release, sequencing and profiling described with source citation) and 2.3-2.4 (covariates) |
| 9 | Efforts to address bias | ADDRESSED | 2.2-2.3 (participant-grouped, leak-free), 2.6 (sealed test), 3.1, 5 |
| 10 | How study size was arrived at | ADDRESSED | 5 Subgroups and fairness (sample size fixed by the cohort); MDE for test set (2.6, 3.2) |
| 11 | Handling of quantitative variables, groupings | ADDRESSED | 2.3-2.4, 3.2 (CLR, log10 FC, floor, cutoffs) |
| 12a | Statistical methods incl. confounding control | ADDRESSED | 2.3-2.5 |
| 12b | Subgroups and interactions | ADDRESSED | 2.4 (CD/UC interaction), 3.4 |
| 12c | Missing data | ADDRESSED | 2.2, 2.3, 3.1 |
| 12d | Loss to follow-up | PARTIAL | 3.1 and 5 (informative FC testing over follow-up); no account of participants lost from HMP2 follow-up, and the source paper text does not report it. Gap (source study) |
| 12e | Sensitivity analyses | ADDRESSED | 2.3 (P-1, P-4, all-participant), 2.4 |
| 13a | Numbers at each stage | ADDRESSED | 2.1-2.2, 3.1, Figure 1 |
| 13b | Reasons for non-participation at each stage | PARTIAL | 2.1-2.2 (visit exclusion reasons); reasons participants lack FC pairs not tabulated. Gap (author can add) |
| 13c | Flow diagram | ADDRESSED | Figure 1 |
| 14a | Participant characteristics, exposures, confounders | ADDRESSED | 3.1, Table 1 |
| 14b | Missing data per variable of interest | PARTIAL | Table 1 (age missing in test partition); no per-covariate missingness table. Gap (author can add) |
| 14c | Follow-up time summary | PARTIAL | 3.1 (median pair horizon 54 days); total follow-up per participant not summarised. Gap (author can add) |
| 15 | Outcome events or summary measures over time | ADDRESSED | 3.1, 3.2 (58 events, 23 new flares) |
| 16a | Unadjusted and adjusted estimates with precision | ADDRESSED | 3.2, 3.3 (beta with 95% CI, FDR) |
| 16b | Category boundaries for categorised continuous variables | ADDRESSED | 2.3, 3.2 (250 ug/g, +0.30 rise, 2-fold), 3.1 (age 18) |
| 16c | Translate relative to absolute risk | N/A | No relative risk estimates reported |
| 17 | Other analyses (subgroups, sensitivity) | ADDRESSED | 3.2, 3.3, 3.4 |
| 18 | Key results vs objectives | ADDRESSED | 4.1, 6 |
| 19 | Limitations; direction and magnitude of bias | PARTIAL | 5 Limitations lists sources and mentions receipt-date jitter and floor clustering; direction and magnitude of bias seldom stated. Gap (author can add) |
| 20 | Cautious overall interpretation | ADDRESSED | 4.1-4.4 |
| 21 | Generalisability | ADDRESSED | 5 (one cohort, age, no external validation), 6 |
| 22 | Funding and role of funders (incl. original study) | NOT ADDRESSED | 7 Declarations: [[OWNER]] placeholder; source-study funding is in the source paper but not cited. Gap (owner for this analysis; author can add for source study) |

## Counts (re-scored 2026-11-24)

- ADDRESSED: 26
- PARTIAL: 5
- NOT ADDRESSED: 1
- N/A: 2
- Total: 34

## Remaining gaps (items not ADDRESSED, by who can close them)

Owner (needs facts only the author has)
- Item 22: funding for this analysis.

Source study (not reported by the source paper)
- Item 12d: participants lost from HMP2 follow-up.

Author can add
- Item 13b: tabulate why participants or visits lack a usable FC pair.
- Item 14b: missingness per covariate (supplement).
- Item 14c: participant-level follow-up time.
- Item 19: direction and expected magnitude of the main biases.
- Item 22 (source-study part): cite the source-study funding statement from reference 1.
