// MICRO-TRACE — every number shown in the three decks comes from this file.
// Source: MICRO_TRACE_paper_draft_v0.4.docx (2026-11-24). Section / table noted per block.
// Anything not in the paper is marked AUTHOR_INPUT or "illustrative".

export const PAPER = 'MICRO-TRACE paper draft v0.4 (2026-11-24)';
export const QUESTION = "Does stool metagenomics forecast intestinal inflammation beyond today's faecal calprotectin?";
export const AUTHOR_INPUT = 'Author names & affiliations — requires author input';

// §2.1, §3.1, Figure 1, Table 1
export const COHORT = {
  release: { participants: 131, cd: 66, uc: 38, nonibd: 27, samples: 1638, visits: 1595 },
  flow: [
    { n: 131, label: 'HMP2/IBDMDB participants with metadata' },
    { n: 98, label: 'with at least one faecal calprotectin event', excluded: 33 },
    { n: 95, label: 'with a same-collection stool metagenome + FC visit', excluded: 3 },
    { n: 93, label: 'with at least one consecutive visit pair', excluded: 2 },
  ],
  devAll: { participants: 75, pairs: 371 },
  testAll: { participants: 18, pairs: 74 },
  dev: { participants: 56, pairs: 286, cd: 34, uc: 22, cdPairs: 178, ucPairs: 108, under18: 26 },
  test: { participants: 13, pairs: 55, cd: 8, uc: 5, cdPairs: 38, ucPairs: 17 },
  nonIBDdev: 19, nonIBDtest: 5,
  medianIndexFC: 149.2, iqrIndexFC: [23.2, 236.0],
  medianHorizon: 54, iqrHorizon: [16, 69],
  folds: 5, seed: 42,
};

// §2.3, Table 2A — development MAE on log10(FC+1), pooled out-of-fold, 95% participant-cluster bootstrap CI
export const MAE = [
  { id: 'B0', name: 'Training mean', group: 'baseline', mae: 0.5029, ci: [0.4649, 0.5399] },
  { id: 'P', name: 'Persistence', group: 'baseline', mae: 0.2662, ci: [0.2186, 0.3171], sign: null },
  { id: 'AR', name: 'LAD AR(1)', group: 'baseline', mae: 0.2615, ci: [0.2160, 0.3105], sign: 59.8 },
  { id: 'ARH', name: 'LAD AR(1) + horizon', group: 'baseline', mae: 0.2569, ci: [0.2117, 0.3045], sign: 63.3, best: true },
  { id: 'M1', name: 'M1 clinical', group: 'clinical', mae: 0.2748, ci: [0.2286, 0.3233], sign: 59.1 },
  { id: 'M1s', name: 'M1 + sequencing', group: 'clinical', mae: 0.2631, ci: [0.2170, 0.3134], sign: 55.6 },
  { id: 'M1t', name: 'M1 trajectory', group: 'clinical', mae: 0.2658, ci: [0.2195, 0.3154], sign: 58.4 },
  { id: 'M2', name: 'M2 taxonomy', group: 'microbiome', mae: 0.2643, ci: [0.2173, 0.3150], sign: 55.2 },
  { id: 'M3', name: 'M3 pathways', group: 'microbiome', mae: 0.2663, ci: [0.2211, 0.3161], sign: 57.0 },
  { id: 'M4', name: 'M4 taxonomy + pathways', group: 'microbiome', mae: 0.2690, ci: [0.2252, 0.3163], sign: 58.7 },
  { id: 'M5', name: 'M5 both + history', group: 'microbiome', mae: 0.2697, ci: [0.2254, 0.3174], sign: 58.7 },
];

// Table 2B — confirmatory contrasts: difference = MAE(reference) − MAE(candidate); positive favours candidate
export const CONTRASTS = [
  { label: 'M2 vs M1', fam: 'microbiome', d: 0.0106, ci: [-0.0008, 0.0247], holm: 0.296, test: -0.0027, mde: 0.0379 },
  { label: 'M3 vs M1', fam: 'microbiome', d: 0.0086, ci: [-0.0044, 0.0235], holm: 0.753, test: null, mde: 0.0422 },
  { label: 'M4 vs M1', fam: 'microbiome', d: 0.0059, ci: [-0.0092, 0.0215], holm: 0.908, test: null, mde: 0.0459 },
  { label: 'M5 vs M1 trajectory', fam: 'microbiome', d: -0.0039, ci: [-0.0154, 0.0068], holm: 0.908, test: null, mde: 0.0321 },
  { label: 'M1 vs LAD AR(1)', fam: 'clinical', d: -0.0133, ci: [-0.0283, -0.0021], holm: 0.008, test: 0.0038, mde: 0.0387 },
  { label: 'M1 vs LAD AR(1) + horizon', fam: 'clinical', d: -0.0180, ci: [-0.0350, -0.0045], holm: 0.008, test: 0.0019, mde: 0.0461 },
];

// §3.2
export const C1 = {
  holmRange: [0.296, 0.908],
  bestMAE: 0.2569, persistenceMAE: 0.2662, meanMAE: 0.5029,
  signAccuracy: 63.3, rises: 32, risesFlagged: 2, sensitivity: 0.0625,
  meanReversionSign: 60, // "mean reversion alone gives about 60% sign accuracy" (§2.3)
  twoFold: 0.30,
  finalModel: 'next log10(FC+1) = 1.0381 + 0.5634·FC₀ − 0.2238·log1p(days) + 0.0887·FC₀·log1p(days)',
  fixedFamily: { m1: 0.2622, m2to5: [0.2643, 0.2645] }, // QuantileRegressor(0.5) held fixed (Table S3, post hoc)
  testRange: [0.194, 0.198], testSpread: 0.004, mdeRange: [0.032, 0.046], // post hoc
  auc250: { persistence: 0.811, line: 0.805, m1: 0.809 },
  familiesSearched: ['ElasticNet', 'QuantileRegressor(0.5)', 'HGB-L2', 'HGB-L1'],
};

// §3.3, Table 3, Figure 3
export const C2 = {
  tested: { species: 118, pathways: 361, guilds: 7 },
  passFDR05: { species: 1, pathways: 0, guilds: 0 },
  lowestFDR: { species: 0.035, pathways: 0.062, guilds: 0.182 },
  devTestR: { species: 0.163, pathways: 0.662, guilds: 0.514 }, // post hoc, descriptive
  devC2visits: 318, participants: 56,
  hit: {
    name: 'Ruminococcus bicirculans', beta: -0.086, ci: [-0.131, -0.042], fdr: 0.035,
    lopoDrops: 56, lopoFailFDR: 10, lopoMaxFDR: 0.146, lopoMinAbs: 0.075,
    halfSamples: { selected: 1, of: 100 },
    floor: { beta: -0.083, fdr: 0.031 }, all75: { beta: -0.071, fdr: 0.058 },
    testPostHoc: -0.0035,
  },
  checks: [
    { k: 'Kept its sign — every zero-handling variant & every leave-one-out drop', ok: true },
    { k: 'Unadjusted p < 0.05 — every zero-handling variant & every leave-one-out drop', ok: true },
    { k: 'FDR < 0.05 with a 1e-5 pseudocount', ok: false },
    { k: 'FDR < 0.05 with non-CLR log10 transform', ok: false },
    { k: 'FDR < 0.05 in all 56 leave-one-participant-out drops', ok: false, note: 'failed in 10 of 56 (max FDR 0.146)' },
    { k: 'Selected across 100 half-samples', ok: false, note: '1 of 100' },
    { k: 'FC-floor sensitivity', ok: true, note: 'β −0.083, FDR 0.031' },
    { k: 'All 75 participants', ok: false, note: 'β −0.071, FDR 0.058' },
  ],
  // Figure 3A — strongest within-participant associations. Feature names & FDR exact; pathway point/CI positions read from the figure.
  forest: [
    { name: 'Ruminococcus bicirculans', kind: 'species', b: -0.086, lo: -0.131, hi: -0.042, fdr: 0.035, pass: true },
    { name: 'PWY-5121 geranylgeranyl-PP superpathway', kind: 'pathway', b: 0.081, lo: 0.039, hi: 0.125, fdr: 0.062 },
    { name: 'P105-PWY TCA cycle IV', kind: 'pathway', b: 0.080, lo: 0.038, hi: 0.124, fdr: 0.062 },
    { name: 'PWY-7392 taxadiene biosynthesis', kind: 'pathway', b: 0.078, lo: 0.035, hi: 0.122, fdr: 0.062 },
    { name: 'PWY-7560 methylerythritol phosphate', kind: 'pathway', b: 0.075, lo: 0.032, hi: 0.119, fdr: 0.062 },
    { name: 'PWY-5675 nitrate reduction V', kind: 'pathway', b: 0.074, lo: 0.031, hi: 0.118, fdr: 0.062 },
    { name: 'PWY-561 glyoxylate superpathway', kind: 'pathway', b: 0.074, lo: 0.031, hi: 0.117, fdr: 0.062 },
    { name: 'NONMEVIPP-PWY methylerythritol pho…', kind: 'pathway', b: 0.074, lo: 0.030, hi: 0.118, fdr: 0.062 },
    { name: 'PWY-6270 isoprene biosynthesis I', kind: 'pathway', b: 0.072, lo: 0.029, hi: 0.116, fdr: 0.067 },
    { name: 'KETOGLUCONMET-PWY ketogluconate met…', kind: 'pathway', b: 0.068, lo: 0.025, hi: 0.112, fdr: 0.108 },
  ],
};

// §3.4, Table 4
export const C3 = {
  nominal: 0.90,
  devIBD: { pw: 0.927, ci: [0.878, 0.966], visit: 0.944, widthLog: 1.864, widthUg: 1228, spanBoth: 0.724 },
  devAll: { pw: 0.906, ci: [0.858, 0.946], visit: 0.916, widthLog: 1.686, widthUg: 511, spanBoth: 0.612 },
  testIBD: { pw: 0.965, ci: [0.912, 1.0], visit: 0.964, widthLog: 1.812, widthUg: 690, spanBoth: 0.727 }, // post hoc
  strata: [
    { k: 'Crohn’s disease', pairs: 178, n: 34, pw: 0.984, ci: [0.965, 1.0] },
    { k: 'Ulcerative colitis', pairs: 108, n: 22, pw: 0.839, ci: [0.727, 0.928] },
    { k: 'Index FC < 50', pairs: 106, n: 35, pw: 0.914, ci: [0.845, 0.971] },
    { k: 'Index FC 50 – <250', pairs: 119, n: 37, pw: 0.950, ci: [0.883, 1.0] },
    { k: 'Index FC ≥ 250', pairs: 61, n: 25, pw: 0.853, ci: [0.733, 0.953] },
  ],
  gate: { spearman: -0.0895, threshold: 0.20, all75: -0.0697 },
  cutoffs: [50, 250],
};

// §2.6, Supplementary Note 1 summary
export const TEST_STAGE = [
  'The planned frozen test run crashed before writing any result (age at consent missing for 3 of 13 test participants).',
  'Later runs produced the results: the scorer was invoked five times; four of the five read test outcomes.',
  'Analysis code changed after the freeze, which the protocol did not allow.',
  'Therefore every test-set number is post hoc — not confirmatory, not independent validation.',
];

export const SCENES = [
  { id: 'identity', act: 'I · Enter the unknown', title: 'MICRO-TRACE', min: 1.4 },
  { id: 'problem', act: 'II · The problem', title: 'Inflammation, today and next', min: 1.4 },
  { id: 'dataset', act: 'III · The investigation', title: 'The cohort', min: 1.4 },
  { id: 'method', act: 'III · The investigation', title: 'Architecture', min: 1.8 },
  { id: 'c1', act: 'IV · The evidence', title: 'C1 · Forecasting', min: 2.4 },
  { id: 'c2', act: 'IV · The evidence', title: 'C2 · Microbial associations', min: 1.8 },
  { id: 'c3', act: 'IV · The evidence', title: 'C3 · Uncertainty', min: 1.8 },
  { id: 'reveal', act: 'V · What it revealed', title: 'What the evidence supports', min: 1.6 },
  { id: 'close', act: 'V · What it revealed', title: 'Thank you', min: 0.6 },
];

// Speaker notes, shared science; each deck appends its own visual cues. "→" marks a key press.
export const NOTES = {
  identity: [
    'Steps 1–2 (cold open): Silence for a few seconds. Let the darkness and drifting particles do the work.',
    'Optional line: "Before we show you anything, look closely. Something is out there."',
    'This is a stylised, procedurally generated view of a microbial community — rods, cocci, curved cells. Illustrative, not microscopy.',
    'Every stool sample in our study carries a community like this. Shotgun metagenomics reads its DNA: which species are present (MetaPhlAn3) and what metabolic pathways they could perform (HUMAnN3).',
    '→ MICRO-TRACE: a leak-free longitudinal evaluation on the IBDMDB / HMP2 cohort.',
    'Our question: does stool metagenomics forecast intestinal inflammation beyond today\'s faecal calprotectin?',
    'The phrase "beyond today\'s calprotectin" is the whole study: the microbiome must add something the current measurement does not already tell us.',
  ],
  problem: [
    'Crohn\'s disease and ulcerative colitis follow a relapsing–remitting course; monitoring relies on repeated measurement of inflammation, including faecal calprotectin.',
    'Clinical cutoffs we use: 50 and 250 µg/g.',
    '→ Measuring today tells you where inflammation is. Forecasting asks where it will be at the next visit — median 54 days later in our development data.',
    '→ FC is strongly autocorrelated: tomorrow tends to look like today. So any new model has to beat "persistence" — not just a mean.',
    'The trajectory shown is illustrative, not a real participant.',
  ],
  dataset: [
    'HMP2 / IBDMDB metadata release: 131 participants (66 CD, 38 UC, 27 nonIBD); 1,638 metagenomic samples → 1,595 collection visits after removing replicates.',
    '→ Flow (Figure 1): 131 → 98 with any FC (33 excluded) → 95 with a same-collection metagenome + FC visit (3) → 93 with a consecutive pair (2).',
    '→ Participant partition, seed 42, stratified by diagnosis, no participant overlap: development 75 participants / 371 pairs, test 18 / 74.',
    '→ Primary IBD analysis: development 56 participants (34 CD, 22 UC), 286 visit pairs; test 13 (8 CD, 5 UC), 55 pairs. NonIBD participants enter only the all-participant sensitivity analysis.',
    '→ Why grouping matters: if visits from the same person sit in both training and evaluation, the model partly recognises the person, and error looks optimistic. Every split here is by participant.',
  ],
  method: [
    'One pipeline, four stages. Data: longitudinal clinical records and stool shotgun profiles (MetaPhlAn3 species, HUMAnN3 pathways); primary analysis 56 development / 13 test IBD participants.',
    '→ Leak-free features: clinical, taxonomy (CLR species, diversity, 7 curated guilds), pathways, microbiome and clinical trajectories. All preprocessing — prevalence filter, CLR, imputation, scaling, one-hot coding — fitted on training data only, inside every split.',
    '→ Three analyses = the three questions. C1: does metagenomics improve next-visit FC forecasts beyond today\'s FC? Baselines (mean, persistence, LAD/OLS AR(1) ± horizon) vs arms M1 → M5, each choosing among ElasticNet, QuantileRegressor, HGB-L2, HGB-L1 by inner grouped CV. C2: within-participant mixed models with BH-FDR. C3: participant-grouped cross-conformal intervals at nominal 90%.',
    '→ Evaluation: 5 participant-grouped folds, pooled out-of-fold MAE, participant-cluster bootstrap, six confirmatory contrasts with Holm. Test results are post hoc (see disclosure).',
    'Conclusion rule fixed in advance: a benefit is claimed only if a microbiome arm beats the clinical arm in development and replicates in direction on test.',
  ],
  c1: [
    'Development MAE on log10(FC+1). Training mean 0.503. Persistence 0.266 — almost halves the error by copying today.',
    '→ The full field on an honest axis from zero: every serious model sits between 0.257 and 0.275.',
    '→ Rescaled axis (0.20–0.34, labelled) with 95% intervals: they overlap heavily. Lowest error: LAD AR(1) + horizon, 0.2569 — a line on today\'s FC and elapsed days.',
    '→ Confirmatory contrasts: none of the four microbiome comparisons passed Holm (adjusted p 0.296 to 0.908). And the clinical-only model was worse than both autoregressive lines (Holm p 0.008).',
    '→ The trap of accuracy: the line got the sign of change right in 63.3% of pairs — but mean reversion alone gives about 60%. Of 32 two-fold rises, it flagged 2. Every other model flagged none correctly.',
    'Post hoc test (13 participants): all five locked models within 0.004 of each other — not confirmation of anything.',
  ],
  c2: [
    'Within-participant mixed models (Mundlak split), BH-FDR within each family.',
    '→ Tested: 118 species, 361 pathways, 7 guilds.',
    '→ One species passed FDR 0.05: Ruminococcus bicirculans. β −0.086 per within-participant SD (95% CI −0.131 to −0.042), FDR 0.035. When a participant\'s abundance was below their own average, same-visit FC was higher. No pathway (lowest FDR 0.062) and no guild (0.182) passed.',
    '→ Robustness: sign kept everywhere, but FDR failed with a 1e-5 pseudocount, with a non-CLR log10 transform, in 10 of 56 leave-one-out drops; selected in only 1 of 100 half-samples. Label: method-sensitive.',
    '→ Post hoc test estimate: −0.0035 — same sign, near zero. This is an association, not a cause, and not a validated biomarker.',
  ],
  c3: [
    'Participant-grouped cross-conformal intervals at a nominal 90%, weighted so each participant counts equally.',
    '→ Coverage: participant-weighted 92.7% (95% CI 87.8–96.6), visit-level 94.4%. Adequate on average.',
    '→ But usefulness: median width 1.864 log10 units — 1,228 µg/g. 72.4% of intervals span both 50 and 250 µg/g, so they cannot tell the cutoffs apart.',
    '→ Coverage was uneven: Crohn\'s 98.4%, ulcerative colitis 83.9%.',
    '→ The locally weighted (U2) and abstention (U3) variants were dropped by a pre-set gate: the scale estimate did not rank errors (Spearman −0.0895 vs required 0.20). There is no working abstention feature.',
  ],
  reveal: [
    'What did the investigation actually establish?',
    '→ We found no detectable added value of stool metagenomics for forecasting faecal calprotectin in this cohort. The simple calprotectin line performed best in development.',
    '→ The single microbial association was method-sensitive. Intervals were adequate on average but too wide for the clinical cutoffs.',
    '→ Test-stage disclosure: the frozen test run crashed before producing results; later runs accessed test outcomes; code changed. All test numbers are post hoc.',
    '→ The test set is 13 IBD participants; its minimum detectable effect (0.032–0.046) is several times larger than the development differences, so a moderate benefit cannot be excluded.',
  ],
  close: [
    'Thank you.',
    'Rigour is not about forcing a model to succeed. It is about testing an idea carefully, against the right baseline, and reporting what the evidence supports.',
    'The benchmark to beat: today\'s calprotectin.',
    'Research use only — not for clinical decisions.',
  ],
};
