[[OWNER: date]]

[[OWNER: editor name and title]]
[[OWNER: journal name]]

Dear [[OWNER: editor name]],

We submit the manuscript "Does stool metagenomics forecast intestinal inflammation beyond today's faecal calprotectin? A leak-free longitudinal evaluation of the IBDMDB/HMP2 cohort" (working title) for consideration as [[OWNER: article type]] in [[OWNER: journal name]].

**What the paper does.** Faecal calprotectin (FC) is measured repeatedly in inflammatory bowel disease, and it is natural to ask whether stool shotgun metagenomics can forecast the next FC value beyond today's FC. On the longitudinal IBDMDB/HMP2 cohort we evaluated this with participant-grouped, leak-free methods in a pre-specified analysis (Protocol Amendment 1, frozen before the test set was opened). The primary population is people with Crohn's disease or ulcerative colitis (56 development and 13 test participants). The paper addresses three questions: whether the microbiome adds forecasting value beyond persistence-type comparators (C1), which within-participant microbial and pathway markers track inflammation (C2), and whether participant-grouped conformal intervals are valid and useful at the 50 and 250 ug/g cutoffs (C3).

**What we found.** This is a rigorous negative result. No microbiome arm beat the clinical-only arm in development (lowest Holm p 0.296), and a simple calprotectin-based autoregressive model with horizon had the lowest development error (pooled out-of-fold MAE 0.257). One within-participant marker passed FDR on development, but it was method-sensitive and its test estimate was near zero. Conformal intervals reached their target coverage on average (0.927 in development, 0.965 in the post hoc test evaluation) but were too wide to be informative at the clinical cutoffs (72% spanned both 50 and 250 ug/g). The test set is small and cannot exclude a moderate benefit; we report confidence intervals and minimum detectable effects rather than claims of equivalence.

**Why it may interest your readers.** The design, not the headline, is the contribution: arm-isolated features, participant-grouped nested model selection, a pre-specified conclusion rule (the study itself was not registered) with Holm correction, and a sealed test set. Persistence-type calprotectin models are shown to be the benchmark that microbiome-based forecasts must beat. We found no prior work forecasting next-visit FC from longitudinal stool metagenomics with conformal intervals in a bounded, documented search (`docs/manuscript/related_work_search.md`); this is a statement about that search, not proof of absence.

**Transparency about the test stage.** The frozen test run crashed before writing any result because of a defect in a subgroup audit. All test results in the paper come from post hoc reruns and are labelled post hoc throughout. The fitted models are byte-identical to the frozen ones, but some analysis code changed after the freeze, which the protocol did not allow. Section 2.6 lists this and the other departures from the planned single opening. After the pre-specified mixed model proved not estimable at 13 participants, the C2 test replication used a within-participant estimator, which we show equals the pre-specified estimate to 1.4e-15 on 486 development features. The full record (freeze manifests, approval files and run logs) is in the repository.

**Declarations.** The study is a secondary analysis of public data; this is not a clinical-use tool. Reporting checklists (TRIPOD+AI, STORMS, STROBE) are provided. Ethics, funding, competing interests, AI-assistance disclosure and data and code availability: [[OWNER: confirm each statement against `docs/manuscript/declarations_draft.md`]]. Suggested reviewers or exclusions: [[OWNER: if wanted]]. Previous submission or preprint: [[OWNER: state, or none]].

Thank you for considering our work.

Sincerely,

[[OWNER: corresponding author name, affiliation, email]]
