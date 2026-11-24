# STORMS checklist for MICRO-TRACE (C2 within-participant markers; also applies to the metagenomic data in C1)

> Scored on manuscript draft v0.3 and not re-scored on v0.4. In v0.4, old Section 2.7 is 2.8, 4.3 is 4.4 and 4.4 is 4.5; the full test-stage record of 2.6 moved to Supplementary Note 1; 2.7 and 3.5 (post hoc models per group) and 4.3 are new.

- Guideline: STORMS, Mirzayi C, Renson A, et al. Reporting guidelines for human microbiome research: the STORMS checklist. Nat Med 2021;27:1885-1892, doi:10.1038/s41591-021-01552-x.
- Sources: https://www.stormsmicrobiome.org/ (the nature.com page redirected to a login). Item list read from the editable checklist v1.03 on Zenodo (DOI 10.5281/zenodo.5703116; https://zenodo.org/records/5714305, file STORMS_Word_1.03.docx). Access date: 2026-11-23. Item text below is paraphrased.
- Manuscript checked: `docs/manuscript/manuscript.md` (draft v0.1) and `docs/manuscript/tables/tableS1.md`, re-scored 2026-11-24 after the manuscript revision. The microbiome data are public HMP2 shotgun metagenomes processed by others, so most laboratory items (section 4) are not described in the manuscript.
- Status key: ADDRESSED, PARTIAL, NOT ADDRESSED, N/A (reason).

| Item | Short text | Status | Where in manuscript / reason |
|---|---|---|---|
| 1.0 | Abstract has background, methods, results, conclusions | ADDRESSED | Abstract |
| 1.1 | Study design stated in abstract | PARTIAL | Abstract Background names the longitudinal IBDMDB/HMP2 cohort; no explicit observational or secondary-analysis statement. Gap (author can add) |
| 1.2 | Metagenomic classification strategy in abstract | ADDRESSED | Abstract Background (stool shotgun metagenomics) |
| 1.3 | Body site(s) in abstract | ADDRESSED | Abstract (stool) |
| 2.0 | Background and rationale | ADDRESSED | 1 Introduction |
| 2.1 | Pre-specified hypotheses or objectives | ADDRESSED | 1 Introduction (C1-C3, Protocol Amendment 1) |
| 3.0 | Study design (observational type, blinding) | PARTIAL | 2.1 describes a longitudinal cohort; observational design type and blinding not stated explicitly. Gap (author can add) |
| 3.1 | Population, sampling method, physiological or disease stage | ADDRESSED | 2.1 Source study (approached at presentation; five centres; paediatric and adult), 3.1, Table 1 |
| 3.2 | Geographic region | ADDRESSED | 2.1 (five US academic centres, named) |
| 3.3 | Recruitment, follow-up, data-collection dates | ADDRESSED | 2.1 (receipt dates 2013-12-11 to 2016-08-22; one-year follow-up; stool collected at visits and every two weeks) |
| 3.4 | Eligibility criteria | ADDRESSED | 2.1 (HMP2 exclusion criteria listed) and 2.1-2.2 (analysis eligibility) |
| 3.5 | Antibiotics (and PPI, probiotics) before or during sampling | PARTIAL | 2.3, 2.4 (dated antibiotic status as covariate), 5 Covariates (other treatments unavailable); PPIs and probiotics not mentioned, and the source paper text does not report them. Gap (source study) |
| 3.6 | Analytic sample size, attempted vs successful sequencing | ADDRESSED | 2.1 (1,638 samples to 1,595 visits), 2.2 (316 / 314 visits; all-zero failed profiles), Figure 1 |
| 3.7 | Longitudinal follow-ups, sample size per follow-up, loss | PARTIAL | 3.1 (FC measured share 51% to 33%); loss to follow-up in HMP2 not described, and the source paper text does not report it. Gap (source study) |
| 3.8 | Matching criteria | N/A | Not a matched study |
| 3.9 | IRB name, protocol number, consent | ADDRESSED | 7 Ethics (source-study IRBs with protocol numbers; written informed consent); ethics position for this secondary analysis is an [[OWNER]] placeholder (owner, see TRIPOD+AI 17) |
| 4.0 | Laboratory or centre, protocol reference | ADDRESSED | 2.1 Source study (Broad Institute; Chemagic and Nextera XT protocols; FC assay named) |
| 4.1 | Specimen collection, body site | ADDRESSED | 2.1 Source study (clinic visits and biweekly mail home kit; ethanol and no-preservative tubes; stool) |
| 4.2 | Shipping, time from collection to receipt | PARTIAL | 2.1 (shipped to the Broad Institute; receipt-date lag disclosed); time from collection to receipt not reported. Gap (source study) |
| 4.3 | Storage and preservation | ADDRESSED | 2.1 Source study (stored at -80 C) |
| 4.4 | DNA extraction method | ADDRESSED | 2.1 Source study (Chemagic MSM I with Chemagic DNA Blood Kit-96) |
| 4.5 | Host DNA depletion or microbial enrichment | ADDRESSED | 2.1 Source study (reads mapping to the human genome removed with KneadData 0.7.0; no wet-lab depletion described) |
| 4.6 | Primers and amplification | N/A | Shotgun metagenomics, not amplicon sequencing |
| 4.7 | Positive controls | PARTIAL | 2.1 states the source publication describes no laboratory positive controls, so none are reported; whether controls were used is unknown. Gap (source study) |
| 4.8 | Negative controls | PARTIAL | 2.1 states the source publication describes no laboratory negative controls, so none are reported; whether controls were used is unknown. Gap (source study) |
| 4.9 | Contamination mitigation and identification | NOT ADDRESSED | Not described in the manuscript or in the source paper text. Gap (source study) |
| 4.10 | Biological or technical replicates | ADDRESSED | 2.1 (technical and pilot replicates removed; visit defined by collection event) |
| 4.11 | Sequencing strategy, sequencer model | ADDRESSED | 2.1 Source study (shotgun; HiSeq 2000 or 2500, 2x101 bp, about 10 million paired-end reads) |
| 4.12 | Experimental quantification vs relative abundance; read length, depth | ADDRESSED | 2.1 (read length, about 10 million reads), 2.3-2.4 (relative abundance with CLR; log read depth covariate) |
| 4.13 | Batch effects, blocking, randomisation | PARTIAL | 2.4 (study site and log read depth as covariates); batch sources and randomisation not discussed. Gap (author can add) |
| 4.14 | Metatranscriptomics methods | N/A | No metatranscriptomic data analysed |
| 4.15 | Metaproteomics methods | N/A | No metaproteomic data analysed |
| 4.16 | Metabolomics methods | N/A | No metabolomic data analysed |
| 5.0 | Non-microbiome variables: definition, measurement, transformation, bias | ADDRESSED | 2.1 (FC, units, floor), 2.3-2.4 (covariates), 5 Limitations |
| 6.0 | Confounding and variables controlled | ADDRESSED | 2.4 (site, depth, antibiotics, immunosuppressants, age, sex, diagnosis), 5 Covariates |
| 6.1 | Selection or survival bias | ADDRESSED | 3.1 (informative FC testing), 5 Limitations |
| 7.0 | Transformations of quantitative variables | ADDRESSED | 2.3-2.4 (CLR, pseudocount, non-CLR log10, prevalence filter) |
| 7.1 | QC for reads or samples, exclusions | PARTIAL | 2.1-2.2 (failed all-zero profiles, replicates; 10% prevalence); read-depth exclusion rule not stated. Gap (author can add) |
| 7.2 | Taxonomic and functional profiling | PARTIAL | 2.1 names MetaPhlAn3 and HUMAnN3 with product dates and notes the source used MetaPhlAn2 and HUMAnN2; tool versions and reference databases of the used products not given. Gap (author can add) |
| 7.3 | Statistical methods and choice rationale, multiplicity | ADDRESSED | 2.3-2.5 (REML mixed model, Mundlak, Wald t, BH-FDR, Holm) |
| 7.4 | Longitudinal analysis accounting for repeated measures | ADDRESSED | 2.4 (participant random intercept, within/between), 2.2 (participant-grouped folds) |
| 7.5 | Subgroups and interactions | ADDRESSED | 2.4 (CD/UC interaction), 3.4 |
| 7.6 | Missing data | ADDRESSED | 2.2, 2.3, 2.4 |
| 7.7 | Sensitivity analyses | ADDRESSED | 2.4 (robustness checks), 2.3 |
| 7.8 | Criteria for selecting findings | ADDRESSED | 2.4 (BH-FDR below 0.05 within families), 2.3 (Holm) |
| 7.9 | Software with versions and parameters | ADDRESSED | 2.7 and Table S1 (package versions from uv.lock); methods give parameters |
| 8.0 | Statement on reproducibility and access procedures | PARTIAL | 2.7 (tables from committed outputs, hashes); code and archive access is an [[OWNER]] placeholder. Gap (owner) |
| 8.1 | Raw data location | ADDRESSED | 7 Data and code availability (SRA BioProject PRJNA398089, ibdmdb.org) |
| 8.2 | Processed data location | ADDRESSED | 7 Data and code availability (summarised data at ibdmdb.org and HMP DACC; per-feature C2 results path) |
| 8.3 | Participant data access and linkage | ADDRESSED | 2.1 (metadata release file named); 7 (ibdmdb.org and HMP DACC) |
| 8.4 | Source code location | NOT ADDRESSED | 2.7 and 7: [[OWNER: repository URL or archive DOI]] placeholder. Gap (owner) |
| 8.5 | Full results in machine-readable form | PARTIAL | 7 gives a repository path for full per-feature C2 results (micro_trace/reports/c2_v2/); no archived or supplement file. Gap (owner) |
| 9.0 | Descriptive participant data, missing counts | ADDRESSED | 3.1, Table 1 |
| 10.0 | Descriptive microbiome findings (diversity, relative abundance) | NOT ADDRESSED | No descriptive microbiome summary is reported. Gap (author can add) |
| 10.1 | Standardised taxonomy, unique identification | ADDRESSED | 3.3 (species named in italics, nomenclature caveat) |
| 10.2 | Differential abundance: direction, number of taxa tested | ADDRESSED | 3.3 (118 species, 361 pathways, 7 guilds; coefficient direction) |
| 10.3 | Other data types (function) | ADDRESSED | 3.3 (pathways, guilds) |
| 10.4 | Other statistical analyses, accessible visuals | ADDRESSED | 3.3 (robustness, RQ2c, test replication), Figure 3 |
| 11.0 | Key results | ADDRESSED | 4.1 |
| 12.0 | Cautious interpretation; define subjective terms | ADDRESSED | 4.4 (drivers avoided; association language in 2.4) |
| 13.0 | Limitations | ADDRESSED | 5 Limitations |
| 13.1 | Bias | ADDRESSED | 5 Limitations, 4.4 |
| 13.2 | Generalisability | ADDRESSED | 5 (one cohort, age, symptomatic nonIBD) |
| 14.0 | Future work | ADDRESSED | 5, 6 |
| 15.0 | Funding and funder role | NOT ADDRESSED | 7 Declarations: [[OWNER]] placeholder. Gap (owner) |
| 15.1 | Acknowledgements | NOT ADDRESSED | No acknowledgements section. Gap (owner) |
| 15.2 | Conflicts of interest | NOT ADDRESSED | 7 Declarations: [[OWNER]] placeholder. Gap (owner) |
| 16.0 | Where supplements are and what they contain | ADDRESSED | 7 Supplement (Table S1 listed with its contents) |
| 17.0 | Supplementary results for all taxa and outcomes, with taxonomic level | PARTIAL | 7 points to per-feature C2 results in a repository path; Table S1 holds no per-taxon results and Table 3 has summaries only. Gap (author can add) |

## Counts (re-scored 2026-11-24)

- ADDRESSED: 45
- PARTIAL: 13
- NOT ADDRESSED: 6
- N/A: 5
- Total: 69

## Remaining gaps (items not ADDRESSED, by who can close them)

Owner (needs facts only the author has)
- Items 8.0, 8.4, 8.5: code repository or archive DOI and an archived full-results file.
- Items 15.0, 15.1, 15.2: funding, acknowledgements, competing interests.

Source study (not reported by the source paper)
- Item 3.5: PPI and probiotic use.
- Item 3.7: loss to follow-up in HMP2.
- Item 4.2: time from collection to receipt.
- Items 4.7, 4.8, 4.9: positive and negative controls and contamination mitigation (none reported by the source).

Author can add
- Item 1.1: state observational secondary analysis of a cohort in the abstract.
- Item 3.0: observational design type and blinding.
- Item 4.13: sources of batch effects.
- Items 7.1, 7.2: read-depth exclusion rule and MetaPhlAn3 / HUMAnN3 versions and databases.
- Item 10.0: descriptive microbiome summary (prevalence-filter counts, depth distribution, diversity).
- Item 17.0: supplement with all 486 per-feature C2 results.
