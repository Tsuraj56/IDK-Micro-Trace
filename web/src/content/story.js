/* The whole copy deck lives here so the text can be corrected in one place.
 *
 * Rule: the copy claims only what the manuscript tables show (Tables 1-4, development results; test results are
 * post hoc and not quoted). Every number is built from the exported site data (`site_data.json`, written by
 * micro_trace.webapp.export from the committed C1-C3 reports) by the functions below; no result is typed in.
 *
 * Reviewed claim [C-6]: villi belong to the small intestine (ileum) and crypts to the colon. The 3D terrain draws
 * both, and the trajectory runs from the ileal end to the colonic end for orientation only: it is not a spatial
 * measurement and the anatomy is illustrative.
 */

const f2 = (v) => v.toFixed(2);
const f3 = (v) => v.toFixed(3);
const f4 = (v) => v.toFixed(4);
const pct = (v, d = 1) => `${(v * 100).toFixed(d)}%`;
const sgn = (v, d = 3) => `${v < 0 ? "−" : "+"}${Math.abs(v).toFixed(d)}`;
const ci = (lo, hi, d = 3) => `${lo < 0 ? "−" : ""}${Math.abs(lo).toFixed(d)} to ${hi < 0 ? "−" : ""}${Math.abs(hi).toFixed(d)}`;
const thousands = (v) => Math.round(v).toLocaleString("en-US");

export const nav = [
  { id: "cohort", label: "Cohort" },
  { id: "forecast", label: "Forecast" },
  { id: "discovery", label: "Markers" },
  { id: "safety", label: "Intervals" },
  { id: "simulator", label: "Simulator" },
];

export const banner = "Research use only, not for clinical decisions.";

export const hero = {
  title: "MICRO-TRACE",
  line: "Does the gut microbiome forecast intestinal inflammation beyond today's fecal calprotectin? A leak-free look at the IBDMDB / HMP2 cohort.",
  action: "Try the simulator",
};

export const cohort = (d) => {
  const c = d.counts;
  return {
    heading: "Who was followed",
    body: "The HMP2 / IBDMDB cohort followed people with Crohn's disease and ulcerative colitis through repeated stool samples and fecal calprotectin (FC) tests. We forecast the next visit's FC, as log10(FC+1), using only what is known today.",
    figures: [
      { value: String(c.devParticipants), label: "IBD participants in the development set" },
      { value: String(c.devCd), label: "with Crohn's disease" },
      { value: String(c.devUc), label: "with ulcerative colitis" },
    ],
    visits: [
      { value: String(c.devPairs), label: "consecutive visit pairs to forecast the next one" },
      { value: `${c.elapsedMedianDays} days`, label: `median gap to the next visit (middle half ${c.elapsedQ1Days} to ${c.elapsedQ3Days} days)` },
    ],
    extra: "Each pair is two consecutive visits of one participant. Participants never appear on both sides of a split.",
    legend: { CD: "Crohn's: ileum and colon", UC: "Ulcerative colitis: colon and rectum" },
  };
};

export const data = (d) => {
  const fam = d.c2.families;
  return {
    heading: "What was tested",
    body: "Every filter, pseudocount and scaling step was fitted inside the training folds only, and each model arm saw only its own features.",
    figures: [
      { value: String(fam.species.tested), label: "species tested against calprotectin within each person" },
      { value: String(fam.pathway.tested), label: "MetaCyc pathways tested the same way" },
      { value: String(fam.guild.tested), label: "biological guild summaries tested" },
    ],
    armsTitle: "Six ways to forecast, from least to most information",
    arms: [
      ["Persistence and AR(1) baselines", "today's FC (and the gap in days)"],
      ["M1 clinical", "adds clinical covariates"],
      ["M2 taxonomy", "adds species abundances"],
      ["M3 function", "adds pathway abundances"],
      ["M4 both", "taxonomy and function"],
      ["M5 history", "adds microbiome history"],
    ],
    note: "Stool metagenomics is judged by one question: does a microbiome arm beat the same model without it?",
  };
};

export const locked = (d) => {
  const c = d.counts;
  return {
    heading: `${c.testParticipants} participants, sealed away`,
    body: `Every development number comes from ${c.devParticipants} IBD participants tested in ${c.folds} participant-grouped rounds. The other ${c.testParticipants} were sealed until the analysis was frozen. The frozen run failed before producing results, and completing the analysis took further post hoc runs on the same test participants, all disclosed in the manuscript. Every test result is post hoc and no test significance is claimed.`,
    figures: [
      { value: String(c.devParticipants), label: `development: ${c.devCd} Crohn's, ${c.devUc} UC, ${c.devPairs} pairs` },
      { value: String(c.testParticipants), label: `sealed test: ${c.testCd} Crohn's, ${c.testUc} UC, ${c.testPairs} pairs` },
    ],
    note: "No participant appears in both training and testing.",
    legend: "Sealed test participants: counts only, no values shown",
  };
};

export const forecast = (d) => {
  const m = d.c1.models;
  const fin = m.LAD_AR1_horizon;
  return {
    steps: [
      { verb: "Observe", body: "Each development participant is a thread of visits. At every visit we know today's calprotectin and how many days until the next visit.",
        figure: { value: String(d.counts.devPairs), label: "visit pairs, each forecast out of fold" } },
      { verb: "Anchor", body: "The hard baseline is persistence: predict that the next visit looks like today. Its error is the bar every model has to clear.",
        figure: { value: f4(m.Persistence.mae), label: "error of copying today's score (MAE, log10 FC+1)" } },
      { verb: "Forecast", body: `The model selected on development is a simple line: the next value from today's value and the gap in days (LAD AR(1)+horizon). Nothing from the stool microbiome is used. Its error is ${f4(fin.mae)} (95% CI ${f3(fin.lo)} to ${f3(fin.hi)}), barely different from copying today.`,
        figure: { value: f4(fin.mae), label: "error of the final model (MAE, log10 FC+1)" } },
    ],
    legend: { observed: "Measured calprotectin", persistence: "Persistence: copy today", model: "Out-of-fold forecast" },
  };
};

/* C1 scoreboard: each model is a pillar on the crypt plain, its height the pooled out-of-fold MAE on log10(FC+1).
 * `key` is the model id in site_data.c1.models; the numbers are merged in by world/data.js `boardModels`. */
export const board = {
  heading: "Did the microbiome add anything?",
  models: [
    { key: "B0", name: "Guess the average (B0)", short: "Average" },
    { key: "M1__nested", name: "Clinical covariates (M1)", short: "M1 clinical" },
    { key: "M2__nested", name: "Clinical + taxonomy (M2)", short: "M2 taxa" },
    { key: "M3__nested", name: "Clinical + pathways (M3)", short: "M3 pathways" },
    { key: "M4__nested", name: "Clinical + both (M4)", short: "M4 both" },
    { key: "Persistence", name: "Persistence: copy today", short: "Copy today", ref: true },
    { key: "LAD_AR1", name: "AR(1): today's value, fitted", short: "AR(1)" },
    { key: "LAD_AR1_horizon", name: "AR(1) + gap (final model)", short: "AR(1) + gap", ours: true },
  ],
  label: (m) => f3(m.mae),
};

export const boardCopy = (d) => {
  const con = d.c1.contrasts;
  const micro = con.filter((c) => /^M[2-5] vs /.test(c.contrast));
  const minP = Math.min(...micro.map((c) => c.pHolm));
  const clin = con.find((c) => c.contrast === "M1 vs LAD_AR1_horizon");
  return {
    body: `Shorter pillars are better. None of the four microbiome comparisons beat its non-microbiome counterpart: the smallest Holm-adjusted p-value is ${f3(minP)}. The simple line using only today's FC and the gap is at least as good as every richer model.`,
    contrastsTitle: "Microbiome contrasts (change in error; positive favours the microbiome)",
    contrasts: micro.map((c) => ({ value: `${sgn(c.delta, 4)}`, label: `${c.contrast}: 95% CI ${ci(c.lo, c.hi, 4)}, Holm p = ${f3(c.pHolm)}` })),
    clinicalTitle: "Clinical covariates",
    clinical: [{ value: sgn(clin.delta, 4), label: `${clin.contrast}: 95% CI ${ci(clin.lo, clin.hi, 4)}, Holm p = ${f3(clin.pHolm)}. Covariates did not help` }],
    note: "Pooled out-of-fold error on log10(FC+1) over the IBD development pairs; participant-grouped; intervals are wide because there are few participants.",
  };
};

export const discovery = (d) => {
  const fam = d.c2.families, k = d.c2.marker;
  return {
    stages: [
      { id: "scan", label: "Scan", headA: "One marker", headB: "survives a first test",
        body: `We tested ${fam.species.tested} species, ${fam.pathway.tested} pathways and ${fam.guild.tested} guilds for within-person association with calprotectin, adjusted for study site, read depth and clinical confounders.`,
        details: [
          `Species: ${fam.species.hits05} passes FDR < 0.05, ${k.name} (β = ${sgn(k.beta)} per within-person SD, 95% CI ${ci(k.ciLo, k.ciHi)}, FDR = ${f3(k.fdr)})`,
          `Pathways: ${fam.pathway.hits05} pass FDR < 0.05 (lowest FDR ${f3(fam.pathway.lowestFdr)})`,
          `Guilds: ${fam.guild.hits05} pass (lowest FDR ${f3(fam.guild.lowestFdr)})`] },
      { id: "fragile", label: "Robustness", headA: "The marker", headB: "is method-sensitive", hideB: false,
        body: `Under the frozen robustness rule the marker is labelled ${k.label.replace("_", "-")}: it failed the zero-handling (pseudocount), log10 and leave-one-participant-out checks.`,
        details: [
          `Leave-one-participant-out: supported in ${k.looSupported} of ${k.looDrops} drops; worst FDR ${f3(k.looMaxFdr)}`,
          `Half-sample subsampling: selected in ${k.halfSampleHits} of ${k.halfSampleSplits} splits`,
          `Adding the non-IBD participants: FDR ${f3(k.all75Fdr)}, no longer a hit`] },
      { id: "replication", label: "Replication", headA: "It did not replicate", headB: "in size",
        body: "In the post hoc test replication (estimates only, no inference, 13 IBD participants) the estimate kept its sign but was far smaller than in development. We treat it as a hypothesis, not a finding.",
        details: [
          "No pathway or guild marker passed FDR < 0.05, so species-stratified pathway contributions were not run",
          "Exploratory analyses are reported in the manuscript and are not claimed here"] },
    ],
    hint: "The microbes in this scene are illustrative, not measured data.",
  };
};

export const safety = (d) => {
  const c3 = d.c3;
  return {
    heading: "Valid, but wide",
    toggle: { U0: "U0 conformal", U2: "U2 locally weighted" },
    stages: {
      coverage: {
        sentence: `Participant-grouped cross-conformal intervals (U0, one width for everyone) contained the next visit's FC in ${pct(c3.coverageVisit)} of development visits (95% CI ${pct(c3.coverageVisitCi[0])} to ${pct(c3.coverageVisitCi[1])}), against the 90% promised.`,
        supports: [
          { value: pct(c3.coverageParticipantWeighted), label: `participant-weighted coverage (95% CI ${pct(c3.coveragePwCi[0])} to ${pct(c3.coveragePwCi[1])})` },
          { value: `±${f2(c3.qU0Pooled)}`, label: "half-width on log10(FC+1), the same for every visit" },
        ],
      },
      strata: {
        sentence: "Visit-level coverage grouped by today's calprotectin, read at the index visit (never from the outcome). It is lowest where today's FC was already 250 µg/g or more.",
        supports: [],
      },
      width: {
        sentence: `${pct(c3.spanning50and250Visit, 0)} of intervals span both clinical cutoffs, 50 and 250 µg/g, so they cannot say whether the next visit will be low or high. Median width: ${thousands(c3.medianWidthUgG)} µg/g.`,
        supports: [
          { value: `${thousands(c3.medianWidthUgG)} µg/g`, label: "median interval width" },
          { value: sgn(c3.spearmanSigma), label: `Spearman of the scale estimate with error (needs ≥ ${c3.spearmanThreshold}); locally weighted U2 and width-based abstention U3 were dropped` },
        ],
        note: "No interval narrows enough to act on, and none is a flare warning.",
      },
    },
    accept: "Share of forecasts kept",
  };
};

export const proof = (d) => ({
  heading: "How it was built",
  columns: [
    { kind: "Data", names: ["HMP2 / IBDMDB longitudinal cohort", `${d.counts.devParticipants} IBD development participants`, "MetaPhlAn species, HUMAnN MetaCyc pathways", "Fecal calprotectin"] },
    { kind: "Models", names: ["Persistence and AR(1) baselines", "Elastic Net, quantile regression, HistGradientBoosting", "Arms M1 to M5, nested family selection", "Final: AR(1) + gap in days"] },
    { kind: "Uncertainty", names: ["U0 participant-grouped cross-conformal (reported)", "U2 locally weighted (dropped by the gate)", "U3 width-based abstention (dropped by the gate)"] },
    { kind: "Checks", names: ["Participant-grouped splits, arm-isolated features", "Models frozen before the test set was opened; every later run is disclosed as post hoc", "Test results are post hoc; no test significance claimed"] },
    { kind: "Limits", names: [`Only ${d.counts.devParticipants} development participants`, "One cohort, no external validation", "No flare-warning claim is made"] },
  ],
});

export const simulator = {
  heading: "Try the final model",
  intro: "Pick a development participant (pseudonymised) and change today's calprotectin or the days to the next visit. The final model uses nothing from the stool microbiome, so there are no microbiome sliders.",
  outputs: { c1: "Next-visit forecast", c3: "90% interval (U0)", c2: "Drivers" },
  spans: "This interval spans both clinical cutoffs (50 and 250 µg/g).",
  caveat: "Sliders show how the model responds, not cause and effect. Research use only, not for clinical decisions.",
  offline: "The live model is offline. Start the API to run what-if changes; the baseline shown is the stored out-of-fold result.",
};

export const footer = (d) => ({
  columns: [
    { title: "Project", items: ["C1 forecasting beyond today's FC", "C2 within-person markers", "C3 calibrated intervals"] },
    { title: "Data", items: ["HMP2 / IBDMDB longitudinal cohort", `${d.counts.devParticipants} IBD development participants`, `${d.counts.testParticipants} sealed test participants, counts only`] },
    { title: "Anatomy", items: ["BodyParts3D, (c) The Database Center for Life Science", "CC Attribution-Share Alike 2.1 Japan"] },
    { title: "Status", items: ["Development results; test results are post hoc", "Research use only", "Not for clinical decisions"] },
  ],
  legal: "MICRO-TRACE research project. Microbes and mucosa are sculpted from published morphology and are illustrative; gut anatomy from BodyParts3D.",
});
