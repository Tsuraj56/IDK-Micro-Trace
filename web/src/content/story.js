/* The whole copy deck lives here so the text can be corrected in one place.
 * Every number is from docs/project_notes/key_facts.md or the C1-C3 reports (5-fold development results).
 *
 * Claims to review before publishing (raised in the planning step; kept as the brief wrote them for now):
 *   [C-1] "+49% relative R²" for UC comes from C1 Method4_SubtypeOOFStack, separate from the C2 Fusicatenibacter result.
 *   [C-2] Cross-Omic Attention screened 35 taxa x 50 pathways per fold; 120 / 361 are the retained feature counts;
 *         "59 LME-stable" is the pooled Current-FC stability count; 0 attention pairs were stable at >= 4/5 folds.
 *   [C-3] PWY-5177 is glutaryl-CoA degradation (not in our butanoate guild; FDR 0.58 / 0.92).
 *   [C-4] Enterobactin is not in our guilds; the LPS guild holds ECASYN-PWY (enterobacterial common antigen).
 *   [C-5] MAE 0.2604 is matched against persistence 0.2669 in the trials; 0.2687 is the T-003 baseline.
 *   [C-6] Villi belong to the ileum; the colon has crypts (the 3D terrain already shows both).
 */

export const nav = [
  { id: "cohort", label: "Cohort" },
  { id: "forecast", label: "Forecast" },
  { id: "discovery", label: "Discovery" },
  { id: "safety", label: "Safety" },
  { id: "simulator", label: "Simulator" },
];

export const hero = {
  title: "MICRO-TRACE",
  line: "Forecasting gut inflammation weeks before a flare strikes, from the stool microbiome.",
  action: "Try the simulator",
};

export const cohort = {
  heading: "Inflammation is found too late",
  body: "Doctors usually detect gut inflammation after a flare has already caused damage. We use the HMP2 / IBDMDB longitudinal cohort to predict future fecal calprotectin, log10(FC+1), weeks before a flare strikes.",
  figures: [
    { value: "131", label: "participants followed over time" },
    { value: "66", label: "with Crohn's disease" },
    { value: "38", label: "with ulcerative colitis" },
    { value: "27", label: "without IBD" },
  ],
  visits: [
    { value: "503", label: "same-day stool metagenome and calprotectin visits" },
    { value: "445", label: "consecutive visit pairs to forecast the next one" },
  ],
  extra: "Next visits came a median of 56 days later (middle half 22 to 70 days).",
  legend: { CD: "Crohn's: ileum and colon", UC: "Ulcerative colitis: colon and rectum", nonIBD: "No IBD" },
};

export const data = {
  heading: "From raw stool to clean signals",
  body: "Forty-six raw HMP2 files (1.45 GB) became one leak-free table. Every filter, pseudocount and scaling step was fitted inside the training folds only.",
  figures: [
    { value: "1,595", label: "stool metagenomes, after removing 43 duplicate lab runs" },
    { value: "636", label: "calprotectin visits from 98 people, median 70.6 µg/g" },
    { value: "120", label: "species kept at 10% prevalence or more, centred log-ratio" },
    { value: "361", label: "MetaCyc pathways kept the same way" },
  ],
  guildsTitle: "Seven biological guilds replace hundreds of noisy features",
  guilds: [
    ["SCFA butyrate producers", "19 species"], ["Pathobionts", "53 species"], ["Butanoate fermentation", "21 pathways"],
    ["Sulfur and H₂S", "6 pathways"], ["Oxidative stress", "2 pathways"], ["Mucin breakdown", "8 pathways"], ["LPS and enterobacterial", "5 pathways"],
  ],
  note: "95 visits reached a severe flare level (250 µg/g or more); 116 sat at 15 µg/g or less. Two all-zero samples were flagged, not dropped.",
};

export const locked = {
  heading: "Eighteen people, locked away",
  body: "Every number on this page comes from 75 development participants tested in five patient-grouped rounds. The other 18 participants and their 74 visit pairs are a final exam no model has seen.",
  figures: [
    { value: "75", label: "development participants: 34 Crohn's, 22 UC, 19 non-IBD, 371 pairs" },
    { value: "18", label: "locked participants: 8 Crohn's, 5 UC, 5 non-IBD, 74 pairs" },
  ],
  note: "Five folds of 15 participants each. No participant appears in both training and testing.",
};

export const forecast = {
  steps: [
    { verb: "Remember", body: "MicroTrace-Attn reads a patient's visit history, from visit 1 to today, with continuous-time residual attention over the real gaps between visits.",
      figure: { value: "25", label: "past visits it can attend to, 15 readings each" } },
    { verb: "Anchor", body: "It starts from today's calprotectin, the clinical persistence baseline (MAE 0.2687), and only learns the change on top of it.",
      figure: { value: "0.2687", label: "error of simply copying today's score" } },
    { verb: "Forecast", body: "Biological Guild out-of-fold stacking (Combo C) forecasts the next visit at MAE 0.2604. The guild model explains R² 0.4801, and Method 4 calls the direction 64.58% of the time.",
      figure: { value: "64.58%", label: "of next visits called in the right direction" } },
  ],
  legend: { observed: "Measured calprotectin", persistence: "Persistence: copy today", model: "Out-of-fold forecast" },
};

/* C1 scoreboard: each model is a pillar on the crypt plain, its height the 5-fold MAE on log10(FC+1). */
export const board = {
  heading: "What beat copying today",
  body: "Copying today's calprotectin is a hard baseline. Standard models did worse than it, and the microbiome alone barely beat guessing the average. Only models anchored on today's score, then taught the change, got past it.",
  models: [
    { name: "Guess the average (B0)", short: "Average", mae: 0.497, label: "0.497" },
    { name: "Microbiome only (B3, B4)", short: "Microbiome only", mae: 0.4669, label: "0.467–0.492" },
    { name: "HistGradientBoosting", short: "HGB", mae: 0.3359, label: "0.336" },
    { name: "Random Forest", short: "Random Forest", mae: 0.323, label: "0.323" },
    { name: "Elastic Net", short: "Elastic Net", mae: 0.3116, label: "0.312" },
    { name: "Persistence: copy today", short: "Copy today", mae: 0.2669, label: "0.267–0.269", ref: true },
    { name: "MicroTrace-Attn", short: "MicroTrace-Attn", mae: 0.2616, label: "0.2616", ours: true },
    { name: "Combo C stack", short: "Combo C", mae: 0.2604, label: "0.2604", ours: true },
  ],
  breakthroughs: [
    { value: "0.3204 → 0.2729", label: "Elastic Net error once it predicts the change, not the level (R² 0.4674)" },
    { value: "R² 0.4801", label: "70 guild features beat 648 raw ones (RMSE 0.3821)" },
    { value: "0.6922", label: "Spearman rank after pre-training on 1,671 wider-gap pairs" },
  ],
  byDisease: [
    { value: "0.2239", label: "Crohn's forecast error, best model (Method 4 reaches R² 0.4789)" },
    { value: "0.1990", label: "UC R², up from 0.1335 for persistence (MAE 0.3195 vs 0.3249)" },
    { value: "68.38%", label: "non-IBD direction calls" },
  ],
  note: "Shorter is better. Persistence scored 0.2687 in the first benchmark and 0.2669 in the trials; error falls only about 2.4%, because day-to-day lab noise caps what any stool test can predict.",
};

export const discovery = {
  stages: [
    { id: "current", label: "Today", headA: "Inflammation today", headB: "leaves a clear trace",
      body: "On the same day (415 development visits), the pathobiont guild rises with calprotectin (β = +0.084, FDR = 0.0017) and the protective-to-pathobiont balance falls (β = −0.0745, FDR = 0.0067).",
      details: ["4 species pass FDR < 0.05, led by Veillonella dispar (β = +0.0883)",
        "20 MetaCyc pathways pass, led by ketogluconate metabolism and nitrate reduction V (FDR = 0.0005)",
        "59 features stay stable in at least 4 of 5 folds (Jaccard 0.46)"] },
    { id: "pooled", label: "Pooled", headA: "Two diseases,", headB: "no shared warning signs", hideB: true,
      body: "Pooled together, no single bacterium predicts next month's inflammation: 0 pooled hits. Crohn's and ulcerative colitis effects run in opposite directions (r = -0.117, p = 0.011).",
      details: ["0 future features at FDR < 0.10 when the diseases are mixed",
        "7 features still stable across folds, led by Blautia obeum in 5 of 5 (β = −0.0665)",
        "COLANSYN-PWY and PRPP-PWY stable in 4 of 5 folds"] },
    { id: "CD", label: "Crohn's", headA: "Two diseases,", headB: "no shared warning signs",
      body: "Separated, Crohn's reveals Barnesiella intestinihominis (β = -0.1618, FDR = 0.00059) as a protective future predictor, with Dialister invisus pointing the other way.",
      details: ["Dialister invisus: β = +0.0995, FDR = 0.0092",
        "Barnesiella and PRPP-PWY stable in 5 of 5 folds across LME, Elastic Net and Random Forest",
        "Crohn's today: Bacteroides fragilis up (β = +0.1383), Alistipes indistinctus down (β = −0.1205)"] },
    { id: "UC", label: "UC", headA: "Two diseases,", headB: "no shared warning signs",
      body: "Ulcerative colitis reveals Fusicatenibacter saccharivorans (β = -0.1841, FDR = 0.0053), boosting UC prediction by +49% in relative R².",
      details: ["Fusicatenibacter stable in 5 of 5 folds across all three methods",
        "UC today: one pathway, GOLPDLCAT-PWY (β = −0.1923, FDR = 0.0099)",
        "Non-IBD controls: 24 future hits led by the oxidative-stress guild, read with caution (19 people)"] },
    { id: "attention", label: "Attention", headA: "Bacteria, pathways,", headB: "then calprotectin",
      body: "Our Cross-Omic Attention Network, bacteria to MetaCyc pathways to calprotectin, links 120 species and 361 pathways (future out-of-fold R² = +0.4657, 59 LME-stable features).",
      details: ["Future calprotectin: R² +0.4657, positive in 5 of 5 folds (Spearman 0.67)",
        "Today's calprotectin: R² +0.0398",
        "0 bacterium-to-pathway pairs stayed stable in 4 of 5 folds, so the links here rewire with every fold"] },
  ],
  streams: { protective: "PWY-5177 butyrate stream", pathobiont: "Enterobactin and H₂S stream" },
  hint: "Select a bacterium or a disease to switch the scene.",
};

export const safety = {
  heading: "Knowing when to doubt",
  stages: {
    arena: {
      figure: { U1: "69.8%", U2: "90.6%" },
      sentence: { U1: "Standard AI intervals (U1 quantile regression) cover only 69.8% of next visits, 20 points under the 90% they promise.", U2: "Our 5-fold participant-grouped, locally weighted CV+ (U2) covers 90.6% of next visits." },
      supports: [{ value: "89.8%", label: "plain conformal (U0), one width for everyone" }, { value: "93.3%", label: "cluster-weighted CV+, the stricter sensitivity check" }],
    },
    flare: {
      figure: { U1: "37.7%", U2: "88.5%" },
      sentence: { U1: "Standard AI intervals (U1 quantile regression) cover only 37.7% of severe flares, FC ≥ 250 µg/g.", U2: "Our 5-fold participant-grouped, locally weighted CV+ (U2) covers 88.5% of severe flares." },
      supports: [{ value: "1.379", label: "U2 interval width in flares, against 1.273 in remission: it widens where it must" }, { value: "94.5%", label: "coverage in mild activity (50–250 µg/g); 93.8% in Crohn's" }],
    },
    abstain: {
      figure: "0.2828",
      sentence: "Selective abstention (U3) steps back on the least certain forecasts. The error of the ones it keeps falls from 0.3115 to 0.2828 while coverage holds at 90%.",
      supports: [{ value: "0.3036", label: "error keeping 77.4% of forecasts" }, { value: "0.2899", label: "error keeping 59.6%" }],
      note: "Figures above are for the M1 model. The wall shows the M_guild_delta model, measured live as you change the share kept.",
    },
  },
  toggle: { U1: "Standard AI (U1)", U2: "MICRO-TRACE CV+ (U2)", U3: "U3 safety gates" },
  accept: "Share of forecasts kept",
};

export const proof = {
  heading: "How it was built",
  columns: [
    { kind: "Data", names: ["HMP2 / IBDMDB", "1,595 metagenomic visits", "636 calprotectin visits", "MetaPhlAn3 species", "HUMAnN3 MetaCyc pathways"] },
    { kind: "Models", names: ["Elastic Net", "Random Forest", "HistGradientBoosting", "MicroTrace-Attn", "Guild out-of-fold stacking", "Subtype stacking (Method 4)"] },
    { kind: "Uncertainty", names: ["U0 homoscedastic conformal", "U1 quantile regression", "U2 locally weighted CV+", "U3 selective abstention"] },
    { kind: "Checks", names: ["66 of 66 research tests", "5 of 5 web leakage tests", "0 participants shared by train and test", "Test set untouched"] },
    { kind: "Still to do", names: ["Final exam on the 18 locked participants", "MetaPhlAn2 and HUMAnN2 version check", "C4 diet decision support", "External check on IBSEN III"] },
  ],
};

export const simulator = {
  heading: "Try the pipeline",
  intro: "Pick a real development participant, move the guild sliders, and watch the mucosa answer.",
  sliders: {
    scfa_butyrate: "SCFA butyrate guild, 19 species",
    pathobiont: "Pathobiont guild, 53 species",
    butanoate_pathways: "Butanoate pathways, 21",
    current_fc: "Current calprotectin",
  },
  outputs: { c1: "Future calprotectin", c2: "Top drivers", c3: "90% interval", c4: "Diet support" },
  c4Placeholder: "In development (Phase P4). No dietary recommendation is produced yet.",
  c4Planned: ["R1 Mediterranean anti-inflammatory", "R2 Gentle low-FODMAP", "R3 Clinical flare abstention and GI escalation"],
  caveat: "Sliders show how the model responds, not cause and effect. Research demo, not medical advice.",
  offline: "The live model is offline. Start the API to run what-if changes; the baseline shown is the stored out-of-fold result.",
};

export const footer = {
  columns: [
    { title: "Project", items: ["C1 future flare forecasting", "C2 biological discovery", "C3 calibrated uncertainty", "C4 diet support, planned"] },
    { title: "Data", items: ["HMP2 / IBDMDB longitudinal cohort", "75 development participants", "18 test participants untouched"] },
    { title: "Anatomy", items: ["BodyParts3D, (c) The Database Center for Life Science", "CC Attribution-Share Alike 2.1 Japan"] },
    { title: "Status", items: ["Five-fold development results", "Research demonstration", "Not medical advice"] },
  ],
  legal: "MICRO-TRACE research project. Microbes and mucosa are sculpted from published morphology; gut anatomy from BodyParts3D.",
};
