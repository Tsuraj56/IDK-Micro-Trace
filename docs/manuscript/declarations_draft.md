# Declarations (draft for owner review)

Status: draft prepared 2026-11-23 for `manuscript.md` section 7. Nothing here is final. Every statement that could not be verified from a source I could read is marked `[[OWNER: ...]]`. No facts about the owner, funding, ethics approvals or data terms have been invented.

## 1. Ethics

**What was verified.** The pages read on 2026-11-23 were https://ibdmdb.org/, https://ibdmdb.org/results and https://ibdmdb.org/support, and https://portal.hmpdacc.org/. None of them states data-use terms, a licence, consent conditions or citation requirements. The IBDMDB home page says only that "the data will be made publicly available" (as paraphrased by the fetch tool); the pages acknowledge funding from NIH Human Microbiome Project NIDDK U54DE023798, and the support page links NCBI BioProject PRJNA398089. The Nature paper that describes the cohort (Lloyd-Price et al. 2019, doi:10.1038/s41586-019-1237-9) could not be read (login redirect), so its ethics, consent and data-availability statements are unverified. The metadata file used is `hmp2_metadata_2018-08-20.csv` (Globus link on ibdmdb.org/results).

**Draft text.**

> This study is a secondary analysis of previously collected, publicly released data from the Inflammatory Bowel Disease Multi'omics Data (IBDMDB / HMP2) cohort. The original study obtained ethics approval and participant consent at the recruiting centres [[OWNER: confirm approving institutions, protocol numbers and consent type (including parental consent and assent for minors) from Lloyd-Price et al. 2019 and the HMP2 documentation; I could not read them]]. We analysed the metadata and metagenomic products released by the consortium, which are de-identified [[OWNER: verify that the files used are the open-access release and that no controlled-access (for example dbGaP) data were used; the IBDMDB pages I read do not state access terms]]. No new participant contact or data collection took place. [[OWNER: state whether your institution determined that this secondary analysis is exempt from or does not require IRB review, with the determination reference, or state that none was sought. Do not write "exempt" unless it was determined.]]

## 2. Data and code availability

**What was verified.** The metadata file is on Globus linked from ibdmdb.org/results; per-study products (MetaPhlAn/HUMAnN) are linked from the "Available Studies" table on the same page; the manuscript uses the metagenomic products dated 2018-05-04. The Reframe Plan section 9.2 states that derived longitudinal FC trajectories and visit counts remain linkable to open-access HMP2 metadata, and that redistribution terms for derived trajectories must be confirmed in Phase 7 before public release. I found no source stating those terms.

**Draft text.**

> Source data. The HMP2/IBDMDB metadata (`hmp2_metadata_2018-08-20.csv`) and the shotgun metagenomic products (MetaPhlAn3 taxonomic profiles and HUMAnN3 pathway abundances, dated 2018-05-04) are available from the IBDMDB website (https://ibdmdb.org/results) [[OWNER: confirm the exact product URLs or accessions, and the BioProject (PRJNA398089 appears on ibdmdb.org/support) for raw reads]]. We did not generate new sequencing data.
>
> Derived data. [[OWNER: decide and confirm whether participant-level derived values (visit-level FC, change values, out-of-fold predictions, per-participant trajectories) may be redistributed under the IBDMDB/HMP2 terms (Reframe Plan section 9.2 flags this as unconfirmed). If not confirmed, state that derived participant-level files are not redistributed and that only aggregate results (Tables 1 to 4 and feature-level C2 results) are shared.]]
>
> Code and results. The analysis code, frozen protocol (Protocol Amendment 1), and table and figure provenance (`docs/manuscript/assets_provenance.json`) are available at [[OWNER: repository URL and archive DOI (for example Zenodo) with the commit hash of the release, and licence]]. The test-stage record (commits 5ec0089, c8fa81c, 50b3297) is documented in Section 2.6 and Supplementary Note 1.

## 3. AI-assistance disclosure

**Draft text.**

> An AI coding and analysis assistant ([[OWNER: confirm tool and model names and versions, for example Claude Code with the model used]]) was used, under the author's direction, to write and review analysis code, to orchestrate analysis runs, and to draft and edit the manuscript text and tables. The author specified the study design and decisions, reviewed the outputs, and takes responsibility for the content. All numbers reported in this paper were checked against the committed output files that produced them, and tables and figures are generated from those files by a script. The assistant is not listed as an author. [[OWNER: confirm this wording, whether literature searching and reference verification were AI-assisted (the related-work search file indicates a scripted Europe PMC search), and the target journal's AI-disclosure policy.]]

## 4. Funding

**Draft text.**

> [[OWNER: state the funding source and grant numbers for this work, or write "This research received no specific grant from any funding agency" if true. Do not leave blank.]] The source cohort (IBDMDB/HMP2) was supported by the NIH Human Microbiome Project (NIDDK U54DE023798, as acknowledged on ibdmdb.org); the funders had no role in this secondary analysis. [[OWNER: confirm; the second clause is an assumption I cannot verify.]]

## 5. Competing interests

**Draft text.**

> [[OWNER: declare all competing interests, or state "The author(s) declare no competing interests" if that is correct. Include affiliations, employment, patents, consulting, and any relationship to assay or sequencing vendors.]]

## 6. Other declarations the checklists ask for

- **Acknowledgements (STORMS 15.1).** Draft: "We thank the IBDMDB/HMP2 investigators and participants for making the data publicly available." [[OWNER: add other acknowledgements; confirm that the thank-you to participants is appropriate for the journal.]]
- **Patient and public involvement (TRIPOD+AI 19).** Draft: "Patients and the public were not involved in the design, conduct or reporting of this study." [[OWNER: confirm.]]
- **Registration and protocol (TRIPOD+AI 18c, 18d).** Draft: "The study was not registered. The analysis protocol (Protocol Amendment 1) was frozen on 2026-11-23 before test-set evaluation and is available at [[OWNER: location]]." [[OWNER: confirm no registration and where the frozen protocol and its time stamp are archived.]]
- **Author contributions.** [[OWNER: provide contribution statement (for example CRediT).]]
- **Clinical-use statement.** The manuscript already states "Not for clinical use" (5); keep it consistent with the web-app banner.
