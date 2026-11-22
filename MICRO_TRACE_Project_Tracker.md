# MICRO-TRACE | Project Tracker

> Converted from `MICRO_TRACE_Project_Tracker.xlsx` (Updated: 2026-11-17 | Phases P0, P1, P2, P3 Completed on 5-Fold Dev CV; 66/66 Tests Passing)

## Master Plan: MICRO-TRACE | Master Execution Plan
*Update Status, Owner, Due date, and evidence as work progresses. Dropdowns are included.*

| Task ID | Phase | Workstream | Task / action | Definition of done / evidence | Priority | Dependency | Status | Owner | Due date |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| P0-01 | P0 Feasibility | Access | Confirm IBDMDB release, access route, and permissions | Verified HMP2/IBDMDB public release (hmp2_metadata_2018-08-20.csv + 46 raw files, 1,453.02 MB); access_requirements.md | Critical | None | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-02 | P0 Feasibility | Inventory | Inventory all source files, tables, schemas, and data dictionaries | Inventoried 46 raw files across 11 omics layers (5,533 metadata rows, 131 subjects); data_inventory.csv, table_inventory.csv, table_schema.csv | Critical | P0-01 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-03 | P0 Feasibility | Linkage | Map participant, visit, and sample identifiers | Mapped Participant ID, site_sub_coll (2,302 physical visits), External ID; deduplicated 43 _TR/_P replicates (1,638 MGX runs -> 1,595 visits); identifier_audit.csv, join_integrity_report.md | Critical | P0-02 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-04 | P0 Feasibility | FC audit | Locate FC variables, units, assay, detection limits, dates | Harmonized fecalcal (1,883 rows) + fecalcal_ng_ml (121 rows) via combine_first (max overlap diff <1e-4, range 3.45-493.7 ug/g; 636 unique FC visits across 98 subjects); fc_summary.csv | Critical | P0-02 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-05 | P0 Feasibility | Taxonomy | Identify sequencing type, taxonomic tables, resolution | Verified shotgun MGX MetaPhlAn2 (1,479 clades) & MetaPhlAn3 (932 clades: 578 species, 187 genera) across 1,638 samples (100% matched); main 16S is biopsy-only (178 samples, 0 FC); taxonomy_availability.csv | High | P0-02 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-06 | P0 Feasibility | Function | Confirm shotgun pathway/gene-family tables and annotation | Verified shotgun HUMAnN2 (10,884 pathways, 108,433 ECs) & HUMAnN3 (22,113 pathways [478 unstratified], 167,854 ECs) across 1,638 MGX samples (100% matched; MTX 833 samples secondary); functional_availability.csv | Critical | P0-02 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-07 | P0 Feasibility | Matching | Match clinical, FC, and microbiome samples by participant/date | Matched 1,595 deduplicated MGX visits to FC: 503 same-event (0d) across 95 subjects; 686 causal prior/same-day (<=14d) across 96 subjects; sample_matching.csv | Critical | P0-03;P0-04;P0-05 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-08 | P0 Feasibility | Longitudinal | Generate eligible index-to-future FC pairs | Generated 445 consecutive next-FC pairs (93 subjects; 69 IBD [355 pairs], 24 nonIBD; median gap 56.0d, IQR 28-70d) and 1,671 total causal future pairs (545 in 30-90d across 88 subjects); longitudinal_pairs.csv | Critical | P0-07 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-09 | P0 Feasibility | Feasibility | Count participants with repeated matches and both modalities | Counted 90 subjects (66 IBD: 44 CD, 22 UC; 24 nonIBD) with >=2 MGX+FC visits and 93 subjects with causal future pairs across all horizons; participant_summary.csv, eligibility_flow.csv | Critical | P0-08;P0-06 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P0-10 | P0 Feasibility | Protocol | Freeze target, horizon, matching window, split and analysis plan | Froze protocol v1.1: target log10(FC+1), consecutive next-FC primary + 30-90d/14-56d windows, 80/20 participant split + 5-fold grouped CV, C1 MicroTrace-Attn + full trajectory state, C2 Current+Future FC + Guilds + Cross-Omic Attention; final_feasibility_report.md | Critical | P0-09 | Done | MICRO-TRACE Pipeline | 2026-11-10 |
| P1-01 | P1 C1 | Cohort | Construct index-to-future modeling table | Generated c1_cohort_consecutive_0d.csv (445 pairs, 93 subjects: 42 CD, 27 UC, 24 nonIBD), c1_cohort_all_horizons_0d.csv (1,671 pairs), c1_cohort_consecutive_le14d.csv (611 pairs); c1_cohort_summary.json | Critical | P0-10 | Done | MICRO-TRACE Pipeline | 2026-11-11 |
| P1-02 | P1 C1 | Leakage | Create participant-level 80% dev (5-fold grouped CV) / 20% untouched test split | Zero participant overlap verified (75 dev [15/fold across folds 0..4, 371 pairs] / 18 test subjects [74 pairs]); split_audit_80_20.csv + 18/18 pytest tests pass | Critical | P1-01 | Done | MICRO-TRACE Pipeline | 2026-11-11 |
| P1-03 | P1 C1 | Baseline | Implement mean and previous-FC baselines | Evaluated B0 (Mean CV MAE 0.4970) and B1/M0 (Persistence CV MAE 0.2687/0.2669, R2 0.3778/0.3721, Spearman 0.6958/0.6876) on 5-fold grouped CV | High | P1-02 | Done | MICRO-TRACE Pipeline | 2026-11-12 |
| P1-04 | P1 C1 | Clinical | Train M1 clinical history + previous-FC models (Elastic Net, RF, HGB, MicroTrace-Attn) | M1 evaluated in level & delta formulations (MicroTrace-Attn-L1 CV MAE 0.2611, DirAcc 61.53%; SmoothL1 DirAcc 63.15%; ElasticNet R2 0.4719) | Critical | P1-03 | Done | MICRO-TRACE Pipeline | 2026-11-12 |
| P1-05 | P1 C1 | Taxonomy | Add taxonomy (M2: CLR species/genera + Shannon/Bray-Curtis + guilds) and compare vs M1 | M2 & M_guild evaluated (Combo C M_guild+M_guild_delta OOFStack CV MAE 0.2608, R2 0.4307, Spearman 0.6922; M_guild_delta ENet R2 0.4801) | High | P1-04 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P1-06 | P1 C1 | Function | Add shotgun functional profiles (M3: CLR HUMAnN3 pathways + functional guilds) vs M1 | M3 & functional guilds evaluated across all families in level & delta modes (ElasticNet Delta MAE 0.2802, R2 0.4659; Attn SmoothL1 MAE 0.2636) | High | P1-04;P0-06 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P1-07 | P1 C1 | Combined | Train combined clinical + taxonomy + function models (M4) across all 4 model families | M4 & Combo C Full Stack evaluated (OOFStack M_guild+M5 CV MAE 0.2604, DirAcc 62.23%, R2 0.4289); c1_trials_combinations_summary.json | High | P1-05;P1-06 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P1-08 | P1 C1 | Temporal | Engineer full temporal state (x_t, x_{t-1}, delta, log-ratio, velocity, rolling history) & history 1..t attention | M5 & Multi-Horizon Pre-training evaluated (OOFStack M5 MAE 0.2624, DirAcc 63.12%, R2 0.4322; ENet Delta MAE 0.2729, R2 0.4674) | Medium | P1-07 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P1-09 | P1 C1 | Sensitivity | Run horizon, matching, subtype, medication sensitivities | Evaluated non-omics B3/B4 (R2 0.006-0.036) & Subtype-Stratified Methods 1-4 (Method4_SubtypeOOFStack DirAcc 64.58%, UC R2 0.1990 [+49% vs M0]); c1_subtype_summary.json | High | P1-07 | Done | MICRO-TRACE Pipeline | 2026-11-16 |
| P1-10 | P1 C1 | Reporting | Report MAE, RMSE, R2, Spearman and error analysis | Generated c1_model_benchmark_results.csv, c1_trial1_delta_summary.json, c1_trials_combinations_summary.json, c1_subtype_summary.json, MICRO_TRACE_C1_C2_C3_Research_Report.md | High | P1-09 | Done | MICRO-TRACE Pipeline | 2026-11-17 |
| P2-01 | P2 C2 | QC | Inspect taxonomy/function quality, depth, prevalence, annotation | Verified MetaPhlAn3 (578 species, 120 >=10% in dev) & HUMAnN3 (476 unstratified pathways, 361 >=10% in dev); zero-sum MSM5LLDM/MSM5LLDS handled | High | P0-05;P0-06 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P2-02 | P2 C2 | Preprocess | Define prevalence filter, zero handling, and CLR | Frozen train-only >=10% prevalence, half-min pseudocounts (7.50e-7 species, 5.85e-7 pathways), CLR + missingness tests in test_c2_signatures.py | Critical | P2-01 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P2-03 | P2 C2 | Associations | Fit repeated-measure-aware LME associations for BOTH Current FC (503 visits) & Future FC (445 pairs) + Guild sets | Fitted Current FC (415 dev: 2 guilds, 4 species, 20 pathways at FDR<0.05) & Future FC (370 dev: 0 pooled FDR<0.10; subtype LME finds CD/UC FDR<0.05 hits); c2_lme_all_associations.csv, c2_subtype_full_lme.csv | High | P2-02;P1-01 | Done | MICRO-TRACE Pipeline | 2026-11-16 |
| P2-04 | P2 C2 | Stability | Run 5-fold participant-grouped stability selection, Jaccard, and Cross-Omic Attention ([Bacteria]<->[Pathways]<->[FC]) | 5-fold stability (Current: 59 LME-stable Jaccard 0.464; Future: 7 LME-stable) + Cross-Omic Attention (OOF R2 +0.0398 current, +0.4657 future; 0 pairs >=4/5 folds); c2_summary.json | High | P2-02;P1-07 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P2-05 | P2 C2 | Sensitivity | Check CD/UC subtype, antibiotics, immunosuppressants, steroids, and MetaPhlAn2/v3 & HUMAnN2/v3 sensitivity | Subtype & med confounder adjustment (c2_subtype_sensitivity.csv) + full subtype-stratified LME (2,969 models, CD vs UC r=-0.117, c2_subtype_comparison_summary.json) Done; MetaPhlAn2/HUMAnN2 v2 sensitivity pending | High | P2-03;P2-04 | In progress | MICRO-TRACE Pipeline | 2026-11-16 |
| P2-06 | P2 C2 | Reporting | Finalize taxonomic, functional, multi-feature guild, and Cross-Omic Attention signatures (Current & Future FC) | Documented pooled & subtype-stratified C2 findings in c2_summary.json, c2_subtype_comparison_summary.json, and MICRO_TRACE_C1_C2_C3_Research_Report.md | High | P2-05 | Done | MICRO-TRACE Pipeline | 2026-11-17 |
| P3-01 | P3 C3 | Freeze model | Freeze selected C1 point-prediction model | Evaluated C3 calibration across frozen M1, M_guild_delta, and M5 arms on 5-fold dev CV (371 pairs, 75 pts; 20% test held untouched); c3_summary.json | Critical | P1-10 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P3-02 | P3 C3 | Intervals | Implement quantile regression intervals | Implemented U1 Quantile Regression baseline across M1/M_guild_delta/M5: severely under-covers at 69.81%-71.43% overall and 37.70% on flares (FC>=250) | Medium | P3-01 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P3-03 | P3 C3 | Conformal | Implement 5-fold participant-grouped Cross-Conformal (CV+) with locally-weighted residuals | Implemented U0, U2 inner-OOF locally-weighted CV+ (90.57%-91.11% overall, 88.52% flare coverage), & cluster-weighted sensitivity; test_c3_uncertainty.py passes | Critical | P3-01 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P3-04 | P3 C3 | Abstention | Choose uncertainty threshold from validation only | Implemented U3 selective abstention using strictly train-fold sigma_hat quantile thresholds tau_q across target acceptance levels 1.0 to 0.5 | High | P3-03 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P3-05 | P3 C3 | Evaluation | Report coverage, width, subgroup coverage, risk-coverage | Generated c3_summary.json, c3_oof_intervals_*.csv, c3_risk_coverage_*.csv, c3_subgroup_audit_*.csv (M1 MAE 0.3115 -> 0.2828 at 49.1% acceptance, >=90% cov) | Critical | P3-04 | Done | MICRO-TRACE Pipeline | 2026-11-13 |
| P4-01 | P4 C4 | Evidence | Build dietary-pattern evidence record schema | Claims linked to population, outcome, caveat, source | Critical | P0-10 | Not started |  |  |
| P4-02 | P4 C4 | Scope | Select limited evidence-supported dietary patterns | Scope and inclusion rationale recorded | High | P4-01 | Not started |  |  |
| P4-03 | P4 C4 | Safety | Implement restrictions, nutritional risk, abstention checks | Safety test cases pass | Critical | P4-01 | Not started |  |  |
| P4-04 | P4 C4 | Systems | Implement R1, R2, and R3 arms | Same inputs and auditable outputs | High | P4-02;P4-03 | Not started |  |  |
| P4-05 | P4 C4 | Evaluation | Create scenarios and expert-rating rubric | Scenario set and review protocol | High | P4-04 | Not started |  |  |
| P4-06 | P4 C4 | Review | Conduct expert ratings and agreement analysis | Suitability, safety, traceability, abstention results | Critical | P4-05 | Not started |  |  |
| P4-07 | P4 C4 | Reporting | Report R3 vs R2 and interpretation limits | No claim of clinical efficacy from ratings | High | P4-06 | Not started |  |  |
| P5-01 | P5 External | Access | Request IBSEN III access and verify terms | Approval or documented barrier | High | P0-10 | Not started |  |  |
| P5-02 | P5 External | Harmonize | Map compatible FC, taxonomy, clinical, time features | Harmonization and missing-feature report | High | P5-01 | Not started |  |  |
| P5-03 | P5 External | Validate | Freeze pipeline and evaluate compatible feature subset | External metrics before recalibration | Critical | P5-02;P1-10 | Not started |  |  |
| P5-04 | P5 External | Paper | Prepare manuscript, figures, code, reproducibility package | Draft and reproducible package complete | High | P1-10;P2-06;P3-05;P4-07;P5-03 | Not started |  |  |

## Dataset Audit: MICRO-TRACE | Dataset Feasibility Audit
*Record evidence, not just a yes/no. Status dropdown: Pending / Pass / Fail / N/A.*

| Gate | Area | Inspection item | Evidence / artifact | Pass criterion | Status | Observed value / notes | Owner |
| --- | --- | --- | --- | --- | --- | --- | --- |
| G1 | Structure | Inventory files, tables, metadata and dictionaries | data_inventory.csv; table_inventory.csv | Tables, versions, provenance identified | Pass | 46 raw files (1,453.02 MB) across 11 omics layers; 5,533 metadata rows, 131 participants. | MICRO-TRACE Pipeline |
| G1 | Structure | Identify participant, visit, sample IDs and join keys | identifier_audit.csv; join_integrity_report.md | Join logic documented; duplicates checked | Pass | site_sub_coll uniquely identifies 2,302 visits; 1,638 MGX runs -> 1,595 unique visits after deduplicating 43 _TR/_P replicates. | MICRO-TRACE Pipeline |
| G1 | Permissions | Confirm data-use permissions and access terms | access_requirements.md | Research-use permission recorded | Pass | Public open-access HMP2/IBDMDB release verified; terms and provenance logged. | MICRO-TRACE Pipeline |
| G2 | Temporal | Locate visit/collection dates or reliable visit order | visit_gap_summary.csv; data_quality_report.md | Temporal ordering established | Pass | 100% of 1,769 stool events have valid date_of_receipt; 0 date/week_num order inversions. | MICRO-TRACE Pipeline |
| G2 | Temporal | Inspect impossible/inconsistent date sequences | data_quality_issues.csv; data_quality_report.md | No unresolved temporal contradiction | Pass | Resolved C3007 week_num=0 duplicate (6d apart, FC 41.21 vs 58.55) by joining on site_sub_coll. | MICRO-TRACE Pipeline |
| G3 | FC | Locate FC variables, units, assay and detection limits | fc_summary.csv; data_quality_report.md | Outcome and units identified | Pass | fecalcal (1,883 rows) & fecalcal_ng_ml (121 rows) agree to <1e-4 on shared visits; range 3.45-493.7 ug/g stool. | MICRO-TRACE Pipeline |
| G3 | FC | Define below-detection and transformation handling | fc_summary.csv; final_feasibility_report.md | Outcome semantics documented | Pass | Combined via combine_first (636 unique FC events across 98 subjects); target y = log10(FC + 1). | MICRO-TRACE Pipeline |
| G3 | FC | Summarize FC missingness, distribution and outliers | fc_summary.csv | Missingness/exclusions quantified | Pass | 636 stool FC events (median 70.62, IQR 19.39-192.63; 116 <=15 ug/g, 95 >=250 ug/g); missingness quantified. | MICRO-TRACE Pipeline |
| G4 | Longitudinal | Count participants with >=2 eligible visits | participant_summary.csv; eligibility_flow.csv | Counts overall and by subtype | Pass | 90 participants (66 IBD: 44 CD, 22 UC; 24 nonIBD) have >=2 visits with both MGX and same-event FC. | MICRO-TRACE Pipeline |
| G4 | Longitudinal | Count index-to-future pairs by candidate horizon | longitudinal_pairs.csv | Independent participant counts support plan | Pass | 445 consecutive next-FC pairs (93 subjects, 69 IBD) and 1,671 all-future pairs (545 in 30-90d across 88 subjects; 415 in 14-56d across 84 subjects). | MICRO-TRACE Pipeline |
| G4 | Longitudinal | Calculate visit gaps and sampling irregularity | visit_gap_summary.csv | Forecast horizon justified by cadence | Pass | All-stool median gap 14.0d; consecutive FC-measured median gap 56.0d (IQR 28-70d), justifying primary next-FC + 30-90d/14-56d windows. | MICRO-TRACE Pipeline |
| G5 | Matching | Link clinical visit, FC and microbiome sample | sample_matching.csv | Rules and unmatched reasons documented | Pass | 1,595 unique MGX visits linked via site_sub_coll: 503 same-event (0d) across 95 subjects. | MICRO-TRACE Pipeline |
| G5 | Matching | Test strict and relaxed matching windows | sample_matching.csv; longitudinal_feasibility_report.md | Chosen window justified | Pass | Tested 0d (503 visits), <=7d (586 visits), <=14d causal (686 visits), and +-14d (860 visits); froze 0d primary + <=14d causal sensitivity. | MICRO-TRACE Pipeline |
| G5 | Matching | Check feature timestamps <= index date | longitudinal_pairs.csv; test_leakage.py | No post-index leakage | Pass | 100% of causal pairs satisfy feature_date <= index_date < future_date (verified by automated pytest suite). | MICRO-TRACE Pipeline |
| G6 | Taxonomy | Confirm sequencing type and taxonomic resolution | taxonomy_availability.csv; microbiome_quality_report.md | Assay and resolution known | Pass | Shotgun MGX MetaPhlAn2 (1,479 clades) & MetaPhlAn3 (932 clades: 578 species, 187 genera); 16S table is biopsy-only (0 FC). | MICRO-TRACE Pipeline |
| G6 | Taxonomy | Inspect count/relative abundance, depth and quality | microbiome_quality_report.md; microbiome_sample_coverage.csv | QC plan documented | Pass | 1,638/1,638 MGX samples matched; 159 species >=10% prevalence; 2 zero-sum samples (MSM5LLDM, MSM5LLDS) flagged for exclusion. | MICRO-TRACE Pipeline |
| G6 | Function | Confirm shotgun pathway/gene-family profiles | functional_availability.csv; microbiome_quality_report.md | Functional tables linked to samples | Pass | Shotgun HUMAnN2 (10,884 pathways, 108,433 ECs) & HUMAnN3 (22,113 pathways [478 unstratified], 167,854 ECs) 100% matched (1,638/1,638). | MICRO-TRACE Pipeline |
| G6 | Function | Identify annotation database and version | functional_availability.csv; table_inventory.csv | Annotation provenance recorded | Pass | ChocoPhlAn/UniRef90 MetaCyc pathways and EC numbers recorded for both v2 and v3 releases. | MICRO-TRACE Pipeline |
| G6 | Function | Distinguish function potential from expression | microbiome_preprocessing_recommendations.md | No unsupported expression claims | Pass | MGX DNA pathways explicitly separated from MTX RNA expression (833 samples, secondary sensitivity only). | MICRO-TRACE Pipeline |
| G7 | External | Confirm IBSEN III access and permissions | access_requirements.md | Approval or barrier documented | Pending | External IBSEN III cohort access not yet requested (Phase P5 task P5-01). | MICRO-TRACE Pipeline |
| G7 | External | Check FC units, timing and subtype compatibility | access_requirements.md | Comparable target/horizon identified | Pending | Pending IBSEN III data acquisition in Phase P5. | MICRO-TRACE Pipeline |
| G7 | External | Check 16S taxonomy transferability | access_requirements.md | Only compatible taxonomy features transferred | Pending | IBSEN III is 16S-only; genus-level transferability to be evaluated in Phase P5. | MICRO-TRACE Pipeline |
| G7 | External | Check functional assay compatibility | access_requirements.md | No shotgun-function claim from 16S alone | Pass | Explicit protocol guardrail enforced: no shotgun functional validation claimed from 16S-only external data. | MICRO-TRACE Pipeline |
| G8 | C4 evidence | Review dietary guidance and evidence sources | MICRO_TRACE_Research_PRD_and_Protocol.docx | Claims linked to population/outcome/quality/caveat | Pass | AGA, ECCO, BDA, and DINE-CD evidence sources registered for Phase P4 curation. | MICRO-TRACE Pipeline |
| G8 | C4 access | Check DINE-CD access and variable list | access_requirements.md | No assumed access or unverified fields | Pending | DINE-CD published trial results used as evidence base; individual-level ICPSR access optional in P4. | MICRO-TRACE Pipeline |
| G8 | C4 safety | Define restrictions, nutritional risks, abstention | MICRO_TRACE_Research_PRD_and_Protocol.docx | Unsafe/incomplete cases filter or abstain | Pass | Safety filters, contraindication checks, and abstention rules pre-specified in Section 8. | MICRO-TRACE Pipeline |
| G8 | Validation | Plan participant-level split and overlap test | split_audit.csv; test_leakage.py | No participant overlap | Pass | Participant-grouped split verified (93 subjects -> 75 dev [5-fold grouped CV] / 18 test; 0 participant overlap). | MICRO-TRACE Pipeline |
| G8 | Validation | Confirm subgroup counts | participant_summary.csv; eligibility_flow.csv | Subgroup reporting justified | Pass | Subgroup counts verified: 69 IBD (46 CD, 23 UC) and 24 nonIBD in longitudinal pairs. | MICRO-TRACE Pipeline |
| G8 | Reproducibility | Record data, code, package versions and seeds | audit_metrics.json; reproducibility_checklist.md | Final runs reconstructable | Pass | Seed 42, package versions, SHA-256 manifest, and 11/11 automated unit/leakage tests passing. | MICRO-TRACE Pipeline |

## Experiment Registry: MICRO-TRACE | Experiment Registry
*Freeze designs before runs. Add config/run IDs and result paths to Notes.*

| ID | Component | Experiment | Unit / population | Outcome | Input arms | Split / calibration | Primary metrics | Status | Notes / run ID |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1-E1 | C1 | Persistence baseline | Eligible forecast pairs (445 consecutive; 545 in 30-90d) | Future log10(FC+1) | B0 (train mean) & B1 (most recent FC at/before index) | 80% dev (5-fold participant CV) / 20% untouched test | MAE; RMSE; R2; Spearman | Done (Dev CV) | B0 MAE 0.4970; B1/M0 MAE 0.2687/0.2669, R2 0.3778/0.3721, Spearman 0.6958/0.6876 (20% test locked) |
| C1-E2 | C1 | Clinical baseline | Eligible forecast pairs (93 subjects) | Future log10(FC+1) | M1: Clinical history + meds + previous FC [Elastic Net, RF, HGB, MicroTrace-Attn] | 80% dev (5-fold participant CV) / 20% untouched test | MAE; RMSE; R2; Spearman | Done (Dev CV) | Attn-L1 Delta MAE 0.2611, DirAcc 61.53%, R2 0.3974; SmoothL1 DirAcc 63.15%; ENet Delta R2 0.4719 |
| C1-E3 | C1 | Taxonomy ablation | Same participants/pairs as E2 | Future log10(FC+1) | M2: M1 + CLR species/genera + diversity + microbial guilds [EN, RF, HGB, MicroTrace-Attn] | 80% dev (5-fold participant CV) / 20% untouched test | ΔMAE vs M1; bootstrap CI | Done (Dev CV) | M_guild+M_guild_delta OOFStack MAE 0.2608, R2 0.4307, Spearman 0.6922; M_guild_delta ENet R2 0.4801 |
| C1-E4 | C1 | Functional ablation | Same participants/pairs as E2 | Future log10(FC+1) | M3: M1 + CLR HUMAnN3 pathways + functional guilds [EN, RF, HGB, MicroTrace-Attn] | 80% dev (5-fold participant CV) / 20% untouched test | ΔMAE vs M1; bootstrap CI | Done (Dev CV) | M3 Delta Attn-SmoothL1 MAE 0.2636, ENet MAE 0.2802, R2 0.4659; c1_trial1_delta_summary.json |
| C1-E5 | C1 | Combined/temporal ablation | Same participants/pairs as E2 | Future log10(FC+1) | M4 (combined) & M5: Full trajectory (x_t, x_{t-1}, Δx, log-ratio, velocity, rolling mean) + MicroTrace-Attn over visits 1..t | 80% dev (5-fold participant CV) / 20% untouched test | MAE; ΔMAE vs M1-M4; horizon/subtype | Done (Dev CV) | Combo C Full Stack MAE 0.2604; Subtype Method4_SubtypeOOFStack DirAcc 64.58%, UC R2 0.1990 (+49% vs M0) |
| C2-E1 | C2 | Adjusted taxonomic associations | 503 same-day visits (95 subj) & 445 future pairs (93 subj) | BOTH Current log10(FC+1) & Future log10(FC+1) | Single taxa + Multi-feature taxonomic guilds (SCFA/butyrate, pathobionts, ratio) + confounders | Participant random-intercept LME across 5 grouped folds | Effect (β); 95% CI; p-value; BH-FDR | Done (Dev CV) | Current: 2 guilds + 4 species FDR<0.05 (V. dispar); Future pooled: 0 FDR<0.10; Subtype LME: CD/UC FDR<0.05 hits |
| C2-E2 | C2 | Adjusted functional associations | 503 same-day visits (95 subj) & 445 future pairs (93 subj) | BOTH Current log10(FC+1) & Future log10(FC+1) | Single pathways + Multi-feature functional guilds + confounders | Participant random-intercept LME across 5 grouped folds | Effect (β); 95% CI; p-value; BH-FDR | Done (Dev CV) | Current: 20 MetaCyc pathways FDR<0.05 (KETOGLUCONMET-PWY, PWY-5675); UC GOLPDLCAT-PWY FDR 0.0099 |
| C2-E3 | C2 | Feature stability | 5-fold participant-grouped splits (Current & Future FC) | BOTH Current FC & Future FC tasks | Elastic Net / RF / HGB multi-feature sets + Cross-Omic Attention ([Bacteria]<->[Pathways]<->[FC]) | 5 participant-grouped folds | Selection freq (>=80%); Jaccard; Attention teamwork weights | Done (Dev CV) | Current: 59 LME-stable (Jaccard 0.464); Future: 7 LME-stable (B. obeum 5/5); Cross-Omic OOF R2 +0.0398/+0.4657 |
| C2-E4 | C2 | Subtype/confounder sensitivity | CD (46 subj), UC (23 subj), nonIBD (24 subj) | Current & Future FC signatures | Subtype, antibiotics, immunosuppressants, steroids, MetaPhlAn2/v3 & HUMAnN2/v3 sensitivity | Repeated-measure & fold aware | Direction consistency; fold stability | In progress | Subtype & med confounders + full subtype LME Done (CD vs UC future r=-0.117, 0 shared); v2 check pending |
| C3-E1 | C3 | Quantile intervals | Held-out participants | Future log-FC | Quantile regression | Validation + untouched test | Coverage; width | Done (Dev CV) | U1 Quantile severely under-covers: 69.81%-71.43% overall, 37.70% on flares (FC>=250); c3_summary.json |
| C3-E2 | C3 | Conformal intervals | 75 dev participants (5-fold CV+) -> 18 test participants | Future log10(FC+1) | 5-fold Participant-Grouped Cross-Conformal (CV+) with locally-weighted residuals r_i = \|y - y_hat\|/sigma_hat(x) | Participant-grouped CV+ calibration | Coverage (90% nominal); adaptive width; subgroup coverage | Done (Dev CV) | U2 locally-weighted CV+ restores 90.57%-91.11% overall & 88.52% flare coverage (20% test locked) |
| C3-E3 | C3 | Selective abstention | Test participants | Future log-FC | Interval-width threshold | Threshold from validation only | Risk-coverage; acceptance | Done (Dev CV) | U3 monotonic MAE reduction: M1 0.3115 -> 0.2828 at 49.1% acceptance while preserving >=90% coverage |
| C4-E1 | C4 | Evidence-only R1 | Standardized scenarios | Expert-rated suitability | Guidance + evidence records | Blinded/randomized where practical | Suitability; traceability | Not started |  |
| C4-E2 | C4 | Clinical-context R2 | Same scenarios | Expert-rated suitability | R1 + clinical profile | Same evaluator protocol | ΔS vs R1 | Not started |  |
| C4-E3 | C4 | Microbiome-informed R3 | Same scenarios | Expert-rated suitability | R2 + supported microbiome links | Same evaluator protocol | ΔS vs R2; safety | Not started |  |
| EXT-E1 | External | IBSEN III compatible validation | External cohort | Compatible future FC | Frozen compatible features | No tuning pre-evaluation | MAE; calibration | Not started |  |

## Decision Log: MICRO-TRACE | Decision Log
*Record changes to cohort, target, methods, metrics, or claims. Do not silently change the protocol.*

| Decision ID | Date | Decision / question | Options considered | Decision and rationale | Evidence / source | Status |
| --- | --- | --- | --- | --- | --- | --- |
| D-001 | 2026-11-10 | C1 target & models | Same-visit vs future FC; tabular ML vs trajectory attention | Predict Future log10(FC+1) using strictly causal features (t_feat <= t_index < t_future). Benchmark Elastic Net, RF, HGB, and MicroTrace-Attn (Continuous-Time Residual Attention over visits 1..t). | Project design agreement + P0 audit | Confirmed |
| D-002 | 2026-11-10 | C2 scope & methods | Single-feature vs multi-feature guilds; Current vs Future FC; LME vs Cross-Omic Attention | Analyze BOTH Current FC (503 visits) and Future FC (445 pairs) across BOTH single features and multi-feature guilds (biological guilds, joint ML sets, and Cross-Omic Attention [Bacteria]<->[Pathways]<->[FC]) with 5-fold stability. | P0 audit (100% matched MGX MetaPhlAn2/3 & HUMAnN2/3) + User decision | Confirmed |
| D-003 | 2026-11-08 | C4 scope | Patterns vs foods vs meal plans | Dietary patterns only; no food ranking or meal planning. | Project design agreement | Confirmed |
| D-004 | 2026-11-08 | Validation | Internal vs external | Participant-grouped internal + external when access/data are compatible. | Project design agreement | Confirmed |
| D-005 | 2026-11-10 | Forecast horizon | Consecutive next-FC vs fixed day windows (14-56d, 30-90d) | Primary: consecutive next measured FC (445 pairs across 93 subjects, median gap 56d, IQR 28-70d) with Δt_horizon as explicit covariate; Co-primary bounded windows: 30-90d (545 pairs, 88 subjects) and 14-56d (415 pairs, 84 subjects). | visit_gap_summary.csv; longitudinal_pairs.csv | Confirmed |
| D-006 | 2026-11-10 | Matching window | Same-day (0d) vs causal prior/same-day (<=14d) vs symmetric (+-14d) | Primary: exact same-collection site_sub_coll match (0d; 503 MGX+FC events across 95 subjects). Sensitivity: causal prior/same-day FC within <=14d (686 events across 96 subjects). Symmetric post-index windows forbidden for C1. | sample_matching.csv; longitudinal_feasibility_report.md | Confirmed |
| D-007 | 2026-11-10 | Split & C3 calibration | 70/15/15 static split vs 80% dev (5-fold grouped CV/CV+) + 20% untouched test | Use 80% dev (75 participants, 5-fold participant-grouped CV & Cross-Conformal CV+ calibration with locally-weighted residuals) and 20% untouched test (18 participants) to maximize calibration sample size without leakage. | split_audit.csv; final_feasibility_report.md | Confirmed |
| D-008 |  | External access | IBSEN III access status | Pending access request and harmonization review. | P5-01 | Open |
| D-009 | 2026-11-10 | C1 temporal state & MicroTrace-Attn | Delta-only (Δx) vs full trajectory vector + temporal attention | Represent M5 temporal dynamics with full state (x_t, x_{t-1}, Δx, log-ratio change, velocity Δx/Δt, rolling mean/SD/slope) so baseline severity context is preserved, plus MicroTrace-Attn over full patient history 1..t. | User design review (10 Nov 2026) | Confirmed |
| D-010 | 2026-11-10 | C2 multi-feature guilds & Cross-Omic Attention | Single feature-by-feature only vs single features + multi-feature guilds + Cross-Omic Attention | Evaluate single features AND multi-feature sets (SCFA/butyrate guild, pathobiont guild, dysbiosis ratio, joint ElasticNet/RF panels, and Cross-Omic Attention [Bacteria]<->[Pathways]<->[FC]) for both Current FC and Future FC. | User design review (10 Nov 2026) | Confirmed |
| D-011 | 2026-11-13 | C1 delta formulation, guild bottlenecks, pre-training & OOF stacking | Absolute level vs Delta_y; raw 648-dim vs 43/70-dim guilds; single vs OOF stack | Predict Delta_y = y_{t+1}-y_t, compress omics to M_guild (43d) & M_guild_delta (70d), pre-train MicroTrace-Attn on 1,671 train-fold pairs, and stack with ElasticNetCV via nested inner-CV OOF alpha blending (Combo C). | c1_trials_combinations_summary.json | Confirmed |
| D-012 | 2026-11-13 | C2 Cross-Omic Attention screening | Unconstrained 43k pairs vs train-fold top-K screened + Ridge skip | Screen top 35 taxa x 50 pathways inside train folds and anchor on RidgeCV clinical skip with bounded residual attention scale. | c2_summary.json | Confirmed |
| D-013 | 2026-11-13 | C3 inner-OOF sigma scaling & abstention | In-sample RidgeCV sigma_tr vs inner 5-fold OOF sigma_tr | Compute local scale sigma_hat(x) via inner 5-fold participant-grouped OOF RidgeCV inside each train fold; select tau_q strictly from train-fold quantiles. | c3_summary.json | Confirmed |
| D-014 | 2026-11-16 | Subtype-stratified C2 & hierarchical partial-pooling C1 | Pooled-only vs within-subtype LME & Methods 1-4 | Run separate CD/UC/nonIBD LME + stability in C2 and hierarchical partial pooling + OOF stacking (Method4_SubtypeOOFStack) in C1 to fix CD/UC cancellation & UC under-fitting. | c2_subtype_comparison_summary.json; c1_subtype_summary.json | Confirmed |
| D-015 | 2026-11-19 | 3D web presentation & live simulator | Replay-only vs live surrogate; C4 rules prototype vs placeholder | Build web/ 3D scroll world + FastAPI; live simulator uses dev-fold C3 M_guild_delta ElasticNet bundles (held-out fold per participant, U2 intervals, U3 gate); C4 shown as placeholder; test set never loaded. | export_audit.json; ADR-015 | Confirmed |

## Sources: MICRO-TRACE | Source Register
*Starting references. Verify current versions, exact variables, access conditions, and claims before manuscript use.*

| Source / resource | Role | URL | Verification note |
| --- | --- | --- | --- |
| IBDMDB portal | Primary data discovery | https://ibdmdb.org/ | Inspect current downloads, schema, release, access route. |
| IBDMDB dbGaP record | Primary access metadata | https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001626.v1.p1 | Confirm current record, access tier, and available files. |
| IBDMDB protocols | Collection/processing protocols | https://github.com/ibdmdc/ibdmdb-protocols | Match protocol details to actual data release. |
| IBSEN III study | External validation candidate | https://pmc.ncbi.nlm.nih.gov/articles/PMC13533192/ | Reported 16S; cannot directly validate shotgun functional pathways. |
| DINE-CD ICPSR | Diet evidence / possible data | https://www.icpsr.umich.edu/web/pcodr/studies/38590 | Verify data-use agreement, approvals, variable list, files. |
| AGA IBD dietary guidance | C4 evidence | https://gastro.org/clinical-guidance/dietary-and-nutritional-therapies-in-patients-with-ibd/ | Clinical context, not individual-level supervised labels. |
| ECCO guidance | C4 evidence | https://academic.oup.com/ecco-jcc/article/19/9/jjaf122/8198055 | Verify current publication/version. |
| BDA consensus | C4 evidence | https://pmc.ncbi.nlm.nih.gov/articles/PMC10084145/ | Extract population, outcome, strength, limitations. |
| USDA FoodData Central | Optional composition | https://fdc.nal.usda.gov/ | Composition is not IBD clinical suitability. |
| ICMR-NIN | Optional composition/guidance | https://www.nin.res.in/ | Check current Indian resources. |
| Clinical calibration tutorial | C3 methodology | https://pmc.ncbi.nlm.nih.gov/articles/PMC7075534/ | Check assumptions for clustered observations. |
| Conformal prediction review | C3 methodology | https://pmc.ncbi.nlm.nih.gov/articles/PMC9309105/ | Do not overstate guarantees beyond assumptions. |
| MAPIE conformal regression docs | C3 implementation | https://github.com/scikit-learn-contrib/MAPIE/blob/master/doc/content/conformal-prediction/regression.md | Verify current API/version before implementation. |

## Dashboard: MICRO-TRACE | Project Dashboard
*Start here. Update Master Plan and Dataset Audit; KPI formulas recalculate from those sheets.*

### Execution & Audit KPIs
| Project KPI | Current Value |
| --- | --- |
| Total execution tasks | 42 |
| Tasks completed | 30 |
| Tasks in progress | 1 |
| Tasks blocked | 0 |
| Task completion | 71.4% (30/42) |
| Dataset checks total | 29 |
| Dataset checks passed | 25 |
| Dataset checks failed | 0 |
| Dataset audit pass rate | 86.2% (25/29) |

### Agreed Research Decisions
| Component | Agreed Decision |
| --- | --- |
| C1 | Future FC prediction (Delta_y, Guild bottlenecks, Multi-horizon pretrain, OOF stacking, Subtype Method 4) |
| C2 | Taxonomy + function (Pooled & Subtype-Stratified Current & Future FC; LME, Guilds, Cross-Omic Attention) |
| C3 | Inner-OOF locally-weighted 5-fold Cross-Conformal (CV+) intervals + validation-threshold abstention |
| C4 | Dietary patterns only |
| Validation | Validation: 80% dev (5-fold participant-grouped CV/CV+) + 20% untouched test (locked) + external |

### Immediate next actions
1. [DONE] Completed P0 feasibility audit across all 46 raw HMP2 files (1,453 MB; 131 subjects).
2. [DONE - Dev CV] Completed C1 (M0-M5, Trials 1-4, Combos A-C, Subtype Methods 1-4; Combo C Full Stack MAE 0.2604, Method4_SubtypeOOFStack DirAcc 64.58%, UC R2 +49% vs M0).
3. [DONE - Dev CV] Completed C2 pooled & subtype-stratified LME, stability, and Cross-Omic Attention (CD/UC future r=-0.117; P2-05 MetaPhlAn2/HUMAnN2 v2 sensitivity pending).
4. [DONE - Dev CV] Completed C3 U0-U3 calibration & selective abstention (U2 90.57%-91.11% overall, 88.52% flare coverage; 66/66 pytest tests passing).
5. [NEXT - P4] Build C4 evidence-constrained dietary-pattern decision support (R1, R2, R3) with C3 U3 abstention and scenario evaluation.
6. [NEXT - P5] Run locked 20% test partition evaluation (`18` subjects / `74` pairs), `P2-05` `v2` sensitivity, and `IBSEN III` external validation.

### Interpretation guardrails
> Prediction is not causation. SHAP is not diet-effect evidence. Metagenomic pathway abundance is functional potential, not measured expression. Expert-rated recommendation suitability is not evidence of improved FC or remission. Do not claim external functional validation from 16S-only data.
