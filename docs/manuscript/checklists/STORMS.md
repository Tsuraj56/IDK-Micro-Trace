# STORMS checklist for MICRO-TRACE (C2 within-participant markers; also applies to the metagenomic data in C1)

- Guideline: STORMS, Mirzayi C, Renson A, et al. Reporting guidelines for human microbiome research: the STORMS checklist. Nat Med 2021;27:1885-1892, doi:10.1038/s41591-021-01552-x.
- Sources: https://www.stormsmicrobiome.org/ (the nature.com page redirected to a login). Item list read from the editable checklist v1.03 on Zenodo (DOI 10.5281/zenodo.5703116; https://zenodo.org/records/5714305, file STORMS_Word_1.03.docx). Access date: 2026-11-23. Item text below is paraphrased.
- Manuscript checked: `docs/manuscript/manuscript.md` (draft v0.1, 2026-11-23). The microbiome data are public HMP2 shotgun metagenomes processed by others, so most laboratory items (section 4) are not described in the manuscript.
- Status key: ADDRESSED, PARTIAL, NOT ADDRESSED, N/A (reason).

| Item | Short text | Status | Where in manuscript / reason |
|---|---|---|---|
| 1.0 | Abstract has background, methods, results, conclusions | ADDRESSED | Abstract |
| 1.1 | Study design stated in abstract | PARTIAL | Abstract says "longitudinal" only in the title; no explicit observational secondary-analysis statement |
| 1.2 | Metagenomic classification strategy in abstract | ADDRESSED | Abstract Background (stool shotgun metagenomics) |
| 1.3 | Body site(s) in abstract | ADDRESSED | Abstract (stool) |
| 2.0 | Background and rationale | ADDRESSED | 1 Introduction |
| 2.1 | Pre-specified hypotheses or objectives | ADDRESSED | 1 Introduction (C1-C3, Protocol Amendment 1) |
| 3.0 | Study design (observational type, blinding) | PARTIAL | 2.1 describes a longitudinal cohort; design type and blinding not stated explicitly |
| 3.1 | Population, sampling method, physiological or disease stage | PARTIAL | 2.1, 3.1, Table 1 (CD/UC, age); sampling and recruitment of HMP2 not described |
| 3.2 | Geographic region | PARTIAL | "Five US centres" only in 5 Limitations |
| 3.3 | Recruitment, follow-up, data-collection dates | PARTIAL | "2013-2016" only in 5 Limitations; one-year follow-up in 1 |
| 3.4 | Eligibility criteria | PARTIAL | 2.1-2.2 for the analysis; HMP2 inclusion and exclusion not described |
| 3.5 | Antibiotics (and PPI, probiotics) before or during sampling | PARTIAL | Dated antibiotic status used as covariate (2.3, 2.4); no exclusion rule; PPIs and probiotics not mentioned; 5 notes missing treatment variables |
| 3.6 | Analytic sample size, attempted vs successful sequencing | ADDRESSED | 2.1 (1,638 samples to 1,595 visits), 2.2 (316 / 314 visits; all-zero failed profiles), Figure 1 |
| 3.7 | Longitudinal follow-ups, sample size per follow-up, loss | PARTIAL | 3.1 (FC measured share 51% to 33%); loss to follow-up in HMP2 not described |
| 3.8 | Matching criteria | N/A | Not a matched study |
| 3.9 | IRB name, protocol number, consent | NOT ADDRESSED | TODO in 7 Declarations; see `declarations_draft.md` |
| 4.0 | Laboratory or centre, protocol reference | NOT ADDRESSED | Only FC assay named (2.1); no sequencing laboratory or protocol citation |
| 4.1 | Specimen collection, body site | NOT ADDRESSED | Not described |
| 4.2 | Shipping, time from collection to receipt | PARTIAL | 2.1 notes the event date is laboratory receipt date and adds lag; shipping conditions not given |
| 4.3 | Storage and preservation | NOT ADDRESSED | Not described |
| 4.4 | DNA extraction method | NOT ADDRESSED | Not described |
| 4.5 | Host DNA depletion or microbial enrichment | NOT ADDRESSED | Not described |
| 4.6 | Primers and amplification | N/A | Shotgun metagenomics, not amplicon sequencing |
| 4.7 | Positive controls | NOT ADDRESSED | Not described |
| 4.8 | Negative controls | NOT ADDRESSED | Not described |
| 4.9 | Contamination mitigation and identification | NOT ADDRESSED | Not described |
| 4.10 | Biological or technical replicates | ADDRESSED | 2.1 (technical and pilot replicates removed; visit defined by collection event) |
| 4.11 | Sequencing strategy, sequencer model | PARTIAL | Shotgun stated (2.1); sequencer and read parameters not given |
| 4.12 | Experimental quantification vs relative abundance; read length, depth | PARTIAL | Relative abundance with CLR (2.3, 2.4) and log read depth covariate; depth values and read length not reported |
| 4.13 | Batch effects, blocking, randomisation | PARTIAL | Study site and log read depth as covariates (2.4); batch sources not discussed |
| 4.14 | Metatranscriptomics methods | N/A | No metatranscriptomic data analysed |
| 4.15 | Metaproteomics methods | N/A | No metaproteomic data analysed |
| 4.16 | Metabolomics methods | N/A | No metabolomic data analysed |
| 5.0 | Non-microbiome variables: definition, measurement, transformation, bias | ADDRESSED | 2.1 (FC, units, floor), 2.3-2.4 (covariates), 5 Limitations |
| 6.0 | Confounding and variables controlled | ADDRESSED | 2.4 (site, depth, antibiotics, immunosuppressants, age, sex, diagnosis), 5 Covariates |
| 6.1 | Selection or survival bias | ADDRESSED | 3.1 (informative FC testing), 5 Limitations |
| 7.0 | Transformations of quantitative variables | ADDRESSED | 2.3-2.4 (CLR, pseudocount, non-CLR log10, prevalence filter) |
| 7.1 | QC for reads or samples, exclusions | PARTIAL | 2.1-2.2 (failed all-zero profiles, replicates; 10% prevalence); read-depth exclusion rule not stated |
| 7.2 | Taxonomic and functional profiling | PARTIAL | 2.1 names MetaPhlAn3 and HUMAnN3 with product dates; software versions and databases not given |
| 7.3 | Statistical methods and choice rationale, multiplicity | ADDRESSED | 2.3-2.5 (REML mixed model, Mundlak, Wald t, BH-FDR, Holm) |
| 7.4 | Longitudinal analysis accounting for repeated measures | ADDRESSED | 2.4 (participant random intercept, within/between), 2.2 (participant-grouped folds) |
| 7.5 | Subgroups and interactions | ADDRESSED | 2.4 (CD/UC interaction), 3.4 |
| 7.6 | Missing data | ADDRESSED | 2.2, 2.3, 2.4 |
| 7.7 | Sensitivity analyses | ADDRESSED | 2.4 (robustness checks), 2.3 |
| 7.8 | Criteria for selecting findings | ADDRESSED | 2.4 (BH-FDR below 0.05 within families), 2.3 (Holm) |
| 7.9 | Software with versions and parameters | PARTIAL | 2.7 names Python, scikit-learn, pure-Python REML; versions are a TODO |
| 8.0 | Statement on reproducibility and access procedures | PARTIAL | 2.7 (tables from committed outputs, hashes); access statement is a TODO |
| 8.1 | Raw data location | NOT ADDRESSED | TODO in 7 Declarations |
| 8.2 | Processed data location | NOT ADDRESSED | TODO in 7 Declarations |
| 8.3 | Participant data access and linkage | PARTIAL | 2.1 names the metadata release file; access and linkage not stated |
| 8.4 | Source code location | NOT ADDRESSED | TODO in 2.7 and 7 |
| 8.5 | Full results in machine-readable form | NOT ADDRESSED | Not stated; Table 3 summarises (output files exist in repository) |
| 9.0 | Descriptive participant data, missing counts | ADDRESSED | 3.1, Table 1 |
| 10.0 | Descriptive microbiome findings (diversity, relative abundance) | NOT ADDRESSED | No descriptive microbiome summary is reported |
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
| 15.0 | Funding and funder role | NOT ADDRESSED | TODO in 7 Declarations |
| 15.1 | Acknowledgements | NOT ADDRESSED | No acknowledgements section |
| 15.2 | Conflicts of interest | NOT ADDRESSED | TODO in 7 Declarations |
| 16.0 | Where supplements are and what they contain | NOT ADDRESSED | No supplement description |
| 17.0 | Supplementary results for all taxa and outcomes, with taxonomic level | NOT ADDRESSED | Only Table 3 summaries; full per-feature results not referenced as a supplement |

## Counts

See the final report for the computed counts (status tokens in the table above are the source).

## Actionable list: items the manuscript should add

1. Items 3.1-3.4, 3.2, 3.3, 3.7: HMP2 sampling, recruitment period, centres, eligibility, follow-up (cite Lloyd-Price 2019) [[OWNER: confirm the source details]].
2. Items 3.5: state that no participants were excluded for antibiotics and list the medication variables used and missing (PPIs, probiotics).
3. Item 3.9: ethics statement (see declarations draft).
4. Items 4.0-4.5, 4.7-4.9, 4.11-4.13: a short paragraph summarising HMP2 specimen collection, storage, extraction, sequencing platform, depth, controls and batch sources with citations, or state that these are described in the source publication and that no controls data were available to us.
5. Items 7.1, 7.2, 7.9: QC rules, MetaPhlAn3/HUMAnN3 versions and databases, package versions.
6. Items 8.0-8.5 and 17.0: data, code and full-results availability and a supplement listing (all 486 per-feature results as CSV).
7. Item 10.0: a short descriptive microbiome summary (prevalence-filter counts, depth distribution, diversity).
8. Item 1.1: state design (secondary analysis of an observational cohort) in the abstract.
9. Items 15.0-15.2: funding, acknowledgements, competing interests [[OWNER: ...]].
