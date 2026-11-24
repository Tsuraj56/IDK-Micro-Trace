# Architectural Decisions (ADRs)

This file logs all architectural and experimental protocol decisions (`ADR-001` through `ADR-017`, aligned with `D-001`–`D-022` in `MICRO_TRACE_Project_Tracker.md`) for the MICRO-TRACE project.

---

### ADR-001: C1 Future FC Target & Four Model Families including `MicroTrace-Attn` (2026-11-10)

**Context:**
- Same-visit FC prediction is clinically less actionable than early-warning prediction of the next visit's inflammation level.
- Tabular models (`Elastic Net`, `Random Forest`, `HistGradientBoosting`) handle high-dimensional microbiome features well on 93 participants, but standard tabular models only see fixed lag columns rather than the patient's variable-length visit trajectory $1 \dots t$.

**Decision:**
- Predict future transformed Fecal Calprotectin $y_{i, t+h} = \log_{10}(\text{FC}_{i, t+h} + 1)$ using strictly causal features ($t_{\text{feature}} \le t_{\text{index}} < t_{\text{future}}$).
- Benchmark four model families across identical participant splits (`M0`–`M5`):
  1. `Elastic Net` (L1+L2 regularized linear model)
  2. `Random Forest`
  3. `HistGradientBoosting` (`HGB`)
  4. `MicroTrace-Attn` — Continuous-Time Residual Cross-Attention over full patient history $1 \dots t$ with time-decay encoding $\phi(\Delta t)$ and a linear residual skip connection anchored on $(\text{FC}_t, \Delta t_{\text{horizon}}, \text{clinical state})$.

**Alternatives Considered:**
- Same-visit FC only for C1 -> Rejected: does not test genuine forecasting utility.
- Unconstrained deep Transformer without residual anchor -> Rejected: high overfitting risk on 93 independent participants.

**Consequences:**
- ✅ Tests both classic regularizers/trees and continuous-time trajectory attention on identical participant folds.
- ✅ Residual skip connection guarantees `MicroTrace-Attn` cannot collapse below the linear persistence baseline.

---

### ADR-002: C2 Dual Current/Future FC Scope, Multi-Feature Guilds, and Cross-Omic Attention (2026-11-10)

**Context:**
- Testing features one-by-one against Future FC (`445` pairs across variable $14\text{–}90\text{d}$ gaps) misses two crucial biological realities:
  1. Many bacteria/pathways drive **active same-day inflammation (`Current FC`, `503` visits)** even if their signal decays over a 56-day gap, while others act as **early-warning indicators (`Future FC`, `445` pairs)**.
  2. Gut inflammation is rarely driven by a single isolated bacterium—microbes act in **functional guilds/teams** and interact with metabolic pathways.

**Decision:**
- Run all C2 signature discovery analyses on **BOTH**:
  1. **Current FC (`503` same-day visits across `95` participants)** — active concurrent biological coupling.
  2. **Future FC (`445` next-visit pairs across `93` participants)** — early-warning transition signal (adjusted for current FC).
- Evaluate **BOTH single features AND multi-feature sets**:
  - **Domain-informed Microbial & Functional Guilds**: SCFA/butyrate producer guild (*Faecalibacterium prausnitzii*, *Roseburia* spp., *Eubacterium rectale*, *Subdoligranulum*, *Anaerostipes*), Pathobiont/Proteobacteria bloom guild (*Escherichia coli*, *Klebsiella*, *Veillonella*, *Ruminococcus gnavus*, *Enterococcus*), Protective-to-Pathobiont log-ratio index, and HUMAnN3 metabolic pathway guilds (SCFA fermentation, sulfur/$\text{H}_2\text{S}$, oxidative stress, mucin degradation, LPS biosynthesis).
  - **Joint Multi-Feature ML Panels**: `Elastic Net`, `Random Forest`, and `HGB` across 5 participant-grouped folds.
  - **Cross-Omic Attention (`[Every Bacterium] <-> [Every Pathway] <-> [FC]`)**: Bipartite cross-attention bottleneck trained across all 5 participant folds to extract reproducible bacterium-pathway teamwork weights ($\ge 4/5$ folds).

**Alternatives Considered:**
- Single feature-by-feature LME on Future FC only -> Rejected: ignores microbial teamwork and conflates biological coupling with 56-day temporal decay.

**Consequences:**
- ✅ Distinguishes concurrent inflammation drivers (`Current FC`) from early-warning flare predictors (`Future FC`).
- ✅ Captures both additive biological guilds and learned bacterium-pathway interactions (`Cross-Omic Attention`).

---

### ADR-003: C4 Dietary-Pattern Scope & Safety Guardrails (2026-11-08)

**Context:**
- Clinical IBD dietary evidence (AGA, ECCO, BDA, DINE-CD trial) supports whole dietary patterns (e.g., Mediterranean diet, Specific Carbohydrate Diet) rather than individualized single-food or calorie prescriptions from observational microbiome data.

**Decision:**
- Restrict C4 (`R1` guideline-only, `R2` + clinical context, `R3` + microbiome links) strictly to evidence-graded dietary patterns with mandatory allergy, stricture/malnutrition safety filters, C3 uncertainty abstention pass-through, and source traceability.

**Alternatives Considered:**
- Individual food ranking or meal-plan generation -> Rejected: unsupported by causal clinical evidence and unsafe without dietitian supervision.

**Consequences:**
- ✅ 100% traceable to peer-reviewed clinical guidelines and randomized trials.
- ✅ Prevents hallucinated or unsafe nutrition advice.

---

### ADR-004: Participant-Grouped Validation & External Cohort Guardrails (2026-11-08)

**Context:**
- Repeated longitudinal visits from the same participant are strongly correlated; random visit-level splits leak participant baseline identity across train and test sets.
- Candidate external cohort (`IBSEN III`) uses 16S amplicon sequencing rather than shotgun metagenomics.

**Decision:**
- Enforce strict participant-level partitioning (zero participant overlap across train/validation/test) verified by automated unit tests (`tests/test_leakage.py`).
- Restrict external 16S validation (`Phase P5`) to harmonized genus-level taxonomic features; never claim external validation of shotgun functional pathways from 16S data.

**Alternatives Considered:**
- Visit-level random split or inferring functional pathways from 16S via PICRUSt -> Rejected: causes severe data leakage and unverified functional claims.

**Consequences:**
- ✅ Zero participant leakage (`split_audit.csv`).
- ✅ Scientifically defensible external validation claims.

---

### ADR-005: Forecast Horizon Specification (2026-11-10)

**Context:**
- Phase P0 cadence audit showed all-stool median gap is `14.0d`, while consecutive FC-measured visits have median gap `56.0d` (`IQR 28–70d`), yielding `445` consecutive pairs (`93` subjects) and `1,671` total causal future pairs (`545` in `30–90d` across `88` subjects; `415` in `14–56d` across `84` subjects).

**Decision:**
- Use **consecutive next measured FC (`445` pairs across `93` subjects)** with explicit elapsed horizon $\Delta t_{\text{horizon}}$ as the primary C1 formulation, alongside co-primary bounded horizon windows of **`30–90` days (`545` pairs, `88` subjects)** and **`14–56` days (`415` pairs, `84` subjects)**, plus short-term **`14–35` days (`190` pairs, `44` subjects)** sensitivity.

**Alternatives Considered:**
- Restricting solely to a narrow `7–21d` window (`113` pairs, `36` subjects) -> Rejected: discards 60% of participants due to HMP2's ~4–8 week FC assay cadence.

**Consequences:**
- ✅ Preserves all `93` longitudinal participants while explicitly testing horizon-window sensitivity.

---

### ADR-006: Modality Matching Window (`0d` Primary + `<=14d` Causal Sensitivity) (2026-11-10)

**Context:**
- Out of `1,595` deduplicated MGX stool visits, `503` visits (`95` subjects) have FC measured on the exact same `site_sub_coll` collection (`0d`), and `686` visits (`96` subjects) have a causal prior/same-day FC within `<=14` days before the MGX sample.

**Decision:**
- Lock **exact same-collection matching (`0d`, `503` visits across `95` subjects)** as the primary matching rule, and **causal prior/same-day matching (`<=14d`, `686` visits across `96` subjects)** as the primary sensitivity cohort.
- Strictly forbid symmetric (`+-14d`) post-index matching for C1 index features.

**Alternatives Considered:**
- Symmetric `+-14d` window (`860` visits) -> Rejected for C1 index features because using an FC measured after $t_{\text{index}}$ violates strict temporal causality.

**Consequences:**
- ✅ Zero post-index temporal leakage (`100%` of pairs satisfy $t_{\text{feature}} \le t_{\text{index}} < t_{\text{future}}$).

---

### ADR-007: 80/20 Participant Partition + 5-Fold Participant-Grouped Cross-Conformal (`CV+`) with Locally-Weighted Residuals (2026-11-10)

**Context:**
- With `93` longitudinal participants (`69` IBD, `24` nonIBD), a static `70/15/15` split leaves only ~14 participants in the calibration set, which is noisy for 90% quantile estimation.
- Standard split-conformal uses a constant interval width $\pm q$ for every patient, which cannot trigger selective abstention (`U3`) because every patient receives the same width.

**Decision:**
- Partition participants into an **80% Development set (`75` participants)** and a **20% Untouched Final Test set (`18` participants)** stratified by diagnosis (`CD`, `UC`, `nonIBD`).
- Inside the `75` development participants, use **5-fold Participant-Grouped Cross-Conformal Prediction (`CV+`)** so all `75` dev participants contribute out-of-fold calibration residuals without participant leakage.
- Compute **Locally-Weighted Conformal Residuals** $r_i = |y_i - \hat{y}_i| / \hat{\sigma}(x_i)$, where $\hat{\sigma}(x_i)$ is an out-of-fold uncertainty scaler (ensemble spread / quantile width), yielding patient-specific intervals $[\hat{y}_i - q_\alpha \hat{\sigma}(x_i),\ \hat{y}_i + q_\alpha \hat{\sigma}(x_i)]$ for selective abstention (`U3`).

**Alternatives Considered:**
- Static 15% (`14`-participant) unscaled split conformal -> Rejected: small calibration sample size and constant interval width across all patients.

**Consequences:**
- ✅ 5x larger calibration pool (`75` dev participants via `CV+`) while keeping `18` test participants 100% untouched.
- ✅ Adaptive patient-specific interval widths enable meaningful selective abstention (`U3`) and risk-coverage evaluation.

---

### ADR-008: External Cohort Harmonization Scope (2026-11-10)

**Context:**
- External validation on `IBSEN III` requires formal data access (`Phase P5`) and harmonization between HMP2 shotgun metagenomics and IBSEN III 16S profiles.

**Decision:**
- Keep `ADR-008` (`D-008`) open for Phase P5 execution; freeze internal HMP2 pipelines before any external evaluation and restrict external transfer to compatible clinical + genus-level features.

**Alternatives Considered:**
- Blocking internal P1–P4 development on external cohort access -> Rejected: internal participant-held-out evaluation is self-contained and ready now.

**Consequences:**
- ✅ Unblocks P1–P4 execution while preserving strict external validation integrity for P5.

---

### ADR-009: C1 `M5` Full Causal Trajectory State Representation (2026-11-10)

**Context:**
- A raw delta alone ($\Delta \text{FC} = +20$) means something completely different when moving from $100 \to 120$ vs $180 \to 200$, or over 14 days vs 70 days.

**Decision:**
- For every dynamic feature in `M5` (FC, clinical activity scores, medications, alpha/beta diversity, top CLR taxa/pathways, and guilds), provide the **complete causal state vector**:
  1. Current value $x_{i,t}$
  2. Previous value $x_{i,t-1}$
  3. Raw change $\Delta x = x_{i,t} - x_{i,t-1}$
  4. Relative log-ratio change $\log((x_{i,t}+1)/(x_{i,t-1}+1))$
  5. Velocity (rate of change per day) $\Delta x / \Delta t_{\text{prev}}$
  6. Rolling participant history up to $t$ ($\text{mean}_{\le t}, \text{SD}_{\le t}, \text{min}_{\le t}, \text{max}_{\le t}, \text{slope}_{\le t}$)

**Alternatives Considered:**
- Providing $\Delta x = x_t - x_{t-1}$ alone -> Rejected: loses baseline severity context and elapsed time rate.

**Consequences:**
- ✅ Preserves both current/previous levels and rate of change for tree, linear, and attention models.

---

### ADR-010: Bioinformatic Version Policy (`v3` Primary + `v2` Sensitivity) (2026-11-10)

**Context:**
- The HMP2 dataset provides both legacy (`MetaPhlAn2` / `HUMAnN2`) and updated (`MetaPhlAn3` / `HUMAnN3`) tables across all `1,638` MGX samples (`100%` matched).

**Decision:**
- Use **`MetaPhlAn3` (`578` species, `187` genera) and `HUMAnN3` (`478` unstratified MetaCyc pathways)** as the primary representations for C1 and C2, and run **`MetaPhlAn2` / `HUMAnN2`** as a pre-specified bioinformatic version sensitivity check (`P2-05`).

**Alternatives Considered:**
- Mixing `v2` and `v3` features in the same model arm -> Rejected: creates colinearity and duplicate biological clades.

**Consequences:**
- ✅ Clean, non-redundant primary feature matrices with a built-in pipeline reproducibility sensitivity check.

---

### ADR-011: C1 Target Delta Formulation ($\Delta y = y_{t+1} - y_t$), Biological Guild Bottlenecks (`M_guild` / `M_guild_delta`), Multi-Horizon Pre-Training, and Leak-Free OOF Stacking (2026-11-13)

**Context:**
- Predicting absolute future level $y_{t+1}$ caused regularized tabular models (`ElasticNetCV`, `RF`, `HGB`) to shrink toward the cohort mean (MAE `0.3116`–`0.3558` vs persistence `0.2687`) and overfit across 648 raw sparse features.

**Decision:**
- Predict longitudinal change $\Delta y = y_{t+1} - y_t$ with reconstructed forecast $\hat{y}_{t+1} = y_t + \hat{\Delta y}$ (`Trial 1`).
- Compress sparse omics features into low-dimensional curated biological guild arms `M_guild` (`43` features) and `M_guild_delta` (`70` features) (`Trial 2`).
- Pre-train `MicroTrace-Attn` on all `1,671` causal multi-horizon pairs (`[7, 90]d`) strictly within each training fold before fine-tuning on consecutive pairs (`Trial 4`).
- Combine `MicroTrace-Attn` (L1-optimized) and `ElasticNetCV` (L2 variance-capturing) via nested inner-CV out-of-fold (`OOF`) $\alpha$-stacking (`Trial 3` / `Combo C`).

**Alternatives Considered:**
- Level-mode prediction alone or raw 648-feature end-to-end tuning -> Rejected: suffered mean shrinkage and high-dimensional overfitting on 75 dev participants.

**Consequences:**
- ✅ Raises single-model $R^2$ to `0.4801` (`M_guild_delta ElasticNetCV`), lowers CV MAE to `0.2604` (`Combo C Full Stack`) and `0.2608` (`Combo C Compact Champion`, `70` features, $R^2 = 0.4307$, Spearman $\rho = 0.6922$), and achieves `62.23%`–`63.15%` directional accuracy (vs `0%` persistence).

---

### ADR-012: C2 Train-Fold Top-$K$ Screened Ridge-Anchored Cross-Omic Attention (2026-11-13)

**Context:**
- Full bipartite attention across `120` species $\times$ `361` pathways (`43,320` raw pairs) on `N = 370–415` dev samples severely overfit (`oof_r2 = -0.6507` on `current_fc`, `-0.9683` on `future_fc`).

**Decision:**
- Perform train-fold-only marginal Pearson screening (`top_k_taxa = 35`, `top_k_pathways = 50`) and anchor `CrossOmicAttentionNet` on a train-fold `RidgeCV` linear clinical skip connection with bounded residual attention scaling.

**Alternatives Considered:**
- Unconstrained all-pair attention without linear skip -> Rejected: severe negative OOF $R^2$ due to parameter-to-sample mismatch.

**Consequences:**
- ✅ Achieves positive OOF $R^2$ for both `Current FC` (`+0.0398`, $4/5$ folds positive) and `Future FC` (`+0.4657`, $5/5$ folds positive), while transparently reporting that individual `[Bacterium] <-> [Pathway]` attention weights remain diffuse across folds (`0` pairs stable at $\ge 4/5$ folds).

---

### ADR-013: C3 Inner-OOF Locally-Weighted Conformal Scaling (`U2`) & Validation-Threshold Selective Abstention (`U3`) (2026-11-13)

**Context:**
- Standard Quantile Regression (`U1`) severely under-covers at nominal `90%` (`69.81%`–`71.43%` overall, collapsing to `37.70%` on active flares `FC >= 250`), while in-sample residual scalers overfit high-dimensional feature arms (`M5` `U2` coverage dropped to `87.60%`).

**Decision:**
- Estimate local residual scale $\hat{\sigma}(x_i)$ via inner 5-fold participant-grouped OOF `RidgeCV` predictions on $\log(1 + |y - \hat{y}|)$ strictly inside each training fold.
- Calibrate normalized residuals $r_i = |y_i - \hat{y}_i| / \hat{\sigma}(x_i)$ via 5-fold participant-grouped `CV+` (`U2`), and select abstention thresholds $\tau_q$ strictly from training-fold $\hat{\sigma}$ quantiles (`U3`).

**Alternatives Considered:**
- In-sample residual scaling or uncalibrated quantile regression -> Rejected: systematic under-coverage on flares and high-dimensional arms.

**Consequences:**
- ✅ Restores calibrated `90.57%`–`91.11%` overall coverage and `88.52%` active flare coverage (`M_guild_delta`), with monotonic MAE reduction under selective abstention (`0.3115` $\to$ `0.2828` on `M1` at `49.1%` observed acceptance).

---

### ADR-014: Subtype-Stratified Discovery (`C2`) and Hierarchical Partial-Pooling + Subtype OOF Stacking (`C1 Method 4`) (2026-11-16)

**Context:**
- Pooled `Future FC` LME yielded `0` global `BH-FDR < 0.10` hits, and global pooled C1 models under-fitted Ulcerative Colitis (`UC` MAE `0.3247` vs persistence `0.3249`) because `CD` (`178` dev pairs) dominated `UC` (`108` dev pairs).

**Decision:**
- In `C2`, execute full Guild + Species + Pathway LME (`BH-FDR` within each subtype and feature family) and 5-fold stability selection separately within `CD`, `UC`, and `nonIBD` (`micro_trace/src/micro_trace/c2/subtype_stratified.py`).
- In `C1`, benchmark 4 small-sample-safe subtype strategies (`Method1_SubtypeOnly`, `Method2_PartialPooling`, `Method3_PretrainSubtypeFT`, `Method4_SubtypeOOFStack`) in `micro_trace/src/micro_trace/c1/subtype_models.py`.

**Alternatives Considered:**
- Pooled-only LME and pooled-only forecasting -> Rejected: cancels opposing `CD`/`UC` prospective microbiome effects and leaves `UC` near persistence.

**Consequences:**
- ✅ Uncovers subtype-specific `Future FC` `FDR < 0.05` signatures (*Barnesiella intestinihominis* and *Dialister invisus* in `CD`; *Fusicatenibacter saccharivorans* in `UC`) and proves `CD` and `UC` have negatively correlated prospective effects ($r = -0.117$, `0` shared stable predictors).
- ✅ In `C1`, `Method4_SubtypeOOFStack` (`M_guild_delta`) achieves `64.58%` overall directional accuracy (`MAE = 0.2619`, $R^2 = 0.4290$) and boosts `UC` $R^2$ from `0.1335` (persistence) to `0.1990` (**+49% relative $R^2$**, `MAE = 0.3195`).

---

### ADR-015: 3D Web Presentation Layer with a Dev-Only Live C1/C3 Surrogate and a C4 Placeholder (2026-11-19)

**Context:**
- The project needed a public-facing, interactive presentation of `C1`–`C4` (3D scroll story + live simulator) without touching the locked 20% test partition, and without trained model artifacts on disk (`MicroTrace-Attn` was trained on Colab; `torch` is not installed locally).

**Decision:**
- Frontend `web/` (Vite + React 19, `three` r177, R3F 9, drei 10, `@react-three/postprocessing` 3, GSAP 3.13 + Lenis 1.3): one persistent WebGL world of four connected sets (BodyParts3D anatomy -> mucosal villi/crypts -> microbes -> conformal arena) joined by a fog veil, driven by a native-scroll conductor.
- Live simulator model = the C3 `M_guild_delta` ElasticNetCV fold models (C1 "Combo A"), refit per dev fold by `micro_trace.webapp.export`; each dev participant is scored by the fold model that held them out, giving U2 locally weighted intervals and U3 abstention from train-fold taus.
- C4 is shown as a clearly labelled placeholder (no recommendation produced) until Phase P4 is built.
- Backend `micro_trace.webapp.api` (FastAPI) serves dev-partition data only; test participants are never loaded (count-only in site data).

**Alternatives Considered:**
- Replay-only simulator (no sliders) -> Rejected by user in favour of live what-if.
- Building the C4 rules prototype now -> Deferred by user (placeholder).
- Pre-rendered video / 2D dashboard -> Rejected: brief requires real spatial 3D.

**Consequences:**
- ✅ Baseline ElasticNet point predictions reproduce `c3_oof_intervals_M_guild_delta.csv` to `1.1e-15`; U2 bounds differ by up to `0.078` because the RandomForest tree-spread term in `sigma_hat` varies with sklearn version/platform (local sklearn `1.9.1` OOF coverage `90.84%` vs published `90.57%`; recorded in `export_audit.json`).
- ⚠️ Sliders show model sensitivity of an associational model, not causal effects; the UI states this.
- ⚠️ The headline Combo C stack and MicroTrace-Attn are shown from stored results only; the live point model is the ElasticNet guild model.
- ⚠️ Six copy claims flagged during planning are kept as the brief wrote them, centralised in `web/src/content/story.js` for later correction.

---

### ADR-016: Reframe to a C1–C3 Paper: RD-1–RD-5, Nested Family Selection, Holm Multiplicity, and Wald-t df Rule (2026-11-22)

**Context:**
- Two 2026-11-21 audits (`docs/audits/`) and the reframe plan (`docs/MICRO_TRACE_Reframe_Plan.md`) led to a re-analysis of IBDMDB/HMP2 with an IBD-only primary population (`56` dev participants, `286` pairs; test set sealed). Reframe decisions are prefixed `RD-1`–`RD-5` to avoid colliding with `D-001`–`D-015`; they were agreed by the owner on 2026-11-22 and are entered into project memory at Phase 0 (tracker rows `D-016`–`D-022`).

**Decision:**
- `RD-1` (one paper, `C1` + `C2` + `C3`): combine forecasting (`C1`), within-participant discovery (`C2`), and conformal uncertainty (`C3`) into a single manuscript.
- `RD-2` (secondary neural model, locked): retain `MicroTrace-Attn` strictly as a secondary temporal-attention neural comparison on longitudinal trajectory arms (`M1_traj`, `M5`; `§5.3`, `Δy`) with mandatory Phase 2 arm-gating (`§5.6` item 5), inner-epoch refit (`§5.6` item 6), and deterministic CPU PyTorch settings (`§5.6` item 12), excluded from primary `final_model.json` winner selection; drop `TabPFN v2` (`§5.8`).
- `RD-3` (venue route, **Provisional — pending mentor confirmation**): no fixed target journal prior to results; staged route of (1) preprint (`medRxiv`, `bioRxiv`, or `arXiv q-bio/cs.LG`), then (2) a peer-reviewed venue (`ML4H` Findings, `CHIL`, `IEEE BIBM`, `ACM BCB`; `PLOS ONE`, `Scientific Reports`, `BMC Bioinformatics`, `Frontiers in Microbiology`; or `npj Digital Medicine`, `Gut Microbes` contingent on clinical co-authorship). Seek a clinical co-author and statistical review of `C1`/`C3` inference.
- `RD-4` (pediatric and adult reporting): report children (`<18` at consent, `26` IBD dev participants / `123` pairs) and adults (`>=18`, `30` IBD dev participants / `163` pairs) separately as subgroup metrics within the same primary models.
- `RD-5` (web app, locked): keep `web/` as a research demonstration with rewritten copy matching manuscript evidence, a visible `research-use-only, not for clinical decisions` banner, removal of the `"attention"` 3D chapter and all `C4` placeholder copy, live `/api/simulate` binding to the frozen final `C1` model (`final_model.json`, selected in Phase 3) with sliders adapted to that winner's active low-dimensional inputs (zero dead sliders), and `web/public/data/site_data.json` restricted to anonymized/relative-day `56` IBD dev records plus `13` count-only IBD test stubs (full Phase 8 contract in `§8.2`).
- Nested family selection per arm (frozen in Amendment 1, `§4.2`/`§5.3`): inside every outer training fold, the model family is chosen among the 4 primary families (`ElasticNet`, `QuantileRegressor(0.5)`, `HGB-L2`, `HGB-L1`) by inner participant-grouped CV (middle `GroupKFold(n_splits=3)` on `participant_id`; lowest middle-OOF MAE; ties within `+0.002` go to the simpler family, `ElasticNet < QuantileRegressor(0.5) < HGB-L2 < HGB-L1`), then refit on the whole outer training fold and scored once on the outer fold. Confirmatory contrasts use these nested-arm OOF predictions; fixed-family results, `RandomForest`, and `MicroTrace-Attn` are descriptive only.
- Holm correction within each of two claim families (`§4.2`): Microbiome family (4 contrasts: `M2` vs `M1`, `M3` vs `M1`, `M4` vs `M1`, `M5` vs `M1_traj`) and Clinical family (2 contrasts: `M1` vs `LAD AR(1)`, `M1` vs `LAD AR(1)+horizon`). Holm-adjusted two-sided bootstrap p-values (`p = min(1, 2 · min(P*(ΔMAE ≤ 0), P*(ΔMAE ≥ 0)))` over `B = 2,000` participant-cluster resamples) at family-wise `α = 0.05`; dev-stage criterion is Holm-adjusted `p < 0.05` with unadjusted 95% CIs reported. `M1+seq` vs `M1` and `final_model` vs baselines are secondary and unadjusted. Test-set replication on the `13` IBD test participants: a contrast that passes on dev replicates if its point estimate has the same sign; no test-set significance is required or claimed (`§9.3`).
- Wald-t df rule (`§5.4`): `C2` inference uses Wald-`t` on the `56` IBD dev participants, `t = β̂_within / SE`, referred to a t-distribution with `df = G − p_between` (`G` = participants in the fit; `p_between` = intercept + time-invariant covariates and their dummies + all `_between` terms + `_is_missing` indicators), replacing the asymptotic `z` reference and staying pure Python. This is a conservative approximation, not Satterthwaite or Kenward-Roger; stated limitation.

**Alternatives Considered:**
- `RD-1`: two separate papers (`C2` biology vs `C1`+`C3` methods) -> Rejected: `C1` forecasting, `C2` concurrent coupling, and `C3` cutoff-spanning uncertainty form one coherent argument on the same HMP2 visits (`N = 56` IBD).
- `RD-2`: (a) headline status or primary winner eligibility for `MicroTrace-Attn` -> Rejected: `56` IBD dev participants cannot support deep temporal attention without overfitting, `C3` and `webapp/` remain `torch`-free (`§5.2`), and prior leak-free inner-split `MicroTrace-Attn` MAE (`0.2643`) was worse than `LAD AR(1)` (`0.2622`); (b) keeping `TabPFN v2` -> Rejected per `§5.8`; (c) dropping both models -> Rejected so the manuscript includes a leak-free temporal-attention comparison.
- `RD-3`: fixed journal target (`Microbiome`, `npj Digital Medicine`, or `Gut Microbes`) prior to Phase 6 test results -> Rejected: locking a venue before locked evaluation risks desk-rejection mismatch or framing bias.
- `RD-4`: adult-only primary cohort or separate pediatric/adult models -> Rejected: excluding `46%` of participants leaves only `30` adult IBD dev participants, halving statistical power while losing pediatric generalizability.
- `RD-5`: taking the web app offline indefinitely, retaining disconnected microbiome sliders if a clinical/`AR(1)` model wins, or exposing raw HMP2 study IDs -> Rejected to communicate cohort/conformal findings accurately while avoiding model-UI mismatch and reducing direct-identifier exposure (stripping HMP2 participant IDs and exact calendar dates while acknowledging derived trajectories remain linkable to open-access HMP2 metadata).
- Best-of-four family picked on the outer folds (the `A1-F5` selection problem) -> Rejected in favour of nested family selection, so each arm's OOF predictions include the cost of choosing a family.

**Consequences:**
- ✅ `C4` (diet decision support) and cross-omic attention are removed from this paper (cross-omic attention replaced by `RQ2b` stratified pathway contributions); `IBD`-only (`CD`+`UC`) is the primary population, `nonIBD` sensitivity only.
- ✅ `MicroTrace-Attn` is secondary only and never eligible for primary winner selection.
- ⚠️ `RD-3` is provisional until mentor confirmation.
- ⚠️ The `G − p_between` t-reference is a conservative approximation and is reported as a limitation.
- These rules are frozen in Protocol Amendment 1 (Phase 1).

---

### ADR-017: Curated Guild Allowlist v2 (guilds_v2.yaml) Replaces Substring Matching (2026-11-23)

**Context:**
- The second audit found the v1 guilds were built by case-insensitive substring matching on keyword lists in `c1/features.py` (for example `"Roseburia_"` and `"butan"`-style patterns), which pulled in wrong members: uncharacterised `*_sp_*`/`*_CAG_*` taxa, a malformed `Subdoligranulum_` token, non-gut and biosynthesis pathways, and sulfur/`PWY0-1261` entries that do not belong. v1 guild sizes (`19`, `53`, `21`, `6`, `2`, `8`, `5`) therefore did not reflect the intended biology.
- Reframe plan `§5.6` item 3 requires a frozen, cited, exactly-matched allowlist, delivered as `micro_trace/configs/guilds_v2.yaml` with every guild column list derived from it.

**Decision:**
- Freeze the `48`-member cited allowlist (`29` species, `19` MetaCyc pathways; `7` guilds of sizes `16`, `13`, `7`, `1`, `1`, `6`, `4`) from Protocol Amendment 1 `§7.2` into `micro_trace/configs/guilds_v2.yaml` (schema `{type, name, aggregation: sum_then_log10, members: [{id, citation}]}`, plus `derived_ratios`). Path: `paths.guilds_v2_path` in `c1_config.yaml`; `analysis.ibd_only_primary: true`.
- Exact token parsers, no substring matching: species = `col.split("|s__")[-1].strip()` (MetaPhlAn3); pathway ID = `col.split(":", 1)[0].strip()` (HUMAnN3).
- Aggregation `log10(S + 1e-6)` with `S` the summed member relative abundance on the `0-1` scale (the omics caches are per-sample renormalised to sum `1.0`, so no rescale); derived ratio `log10((S_prot + 1e-5) / (S_path + 1e-5))` (`guild_scfa_butyrate` over `guild_pathobiont`).
- Gate: every guild must match `>= 1` HMP2 feature, enforced at load (`match_guild_members` raises on `0` matches) and tested against the real tables (`48/48` members each match exactly one feature).
- Evidence-independence rule: each member has at least one supporting citation that does not analyse IBDMDB/HMP2 data; selecting members from disease differences in the study's own samples is circular and prohibited.
- Owner decisions (Gate 1, 2026-11-23): `G-1` single-member guilds (`fguild_oxidative_stress`: `PWY-4041`; `fguild_sulfur_h2s`: `PWY-1541`) are kept; `G-2` nested superpathways are all kept (log of the sum, double-weighting disclosed as a limitation); `G-3` species-level citation search added `Coprococcus_comes`, `Coprococcus_catus`, `Roseburia_inulinivorans`, and rejected five `Citrobacter` species under the evidence-independence rule.
- `guilds_v2.yaml` edits require an owner-approved deviation; `tests/test_guilds_v2.py` compares it to Amendment `§7.2`.

**Alternatives Considered:**
- Keep keyword/substring matching with corrected keywords -> Rejected: substring matching cannot exclude `Roseburia_intestinalis_CAG_123`-style names and silently re-admits wrong members when taxa are renamed.
- Data-driven guild selection (members chosen by FC association or prevalence in HMP2) -> Rejected: circular, because selection would use the same samples and outcome later tested.
- MetaCyc superpathway pruning to remove nested pathways (`G-2`) -> Rejected by the owner: all members are kept and the double-weighting is disclosed.

**Consequences:**
- ⚠️ v1 guild results (`c1_guild_definitions.csv` counts, M2/M3/M4/M5 guild features, C2 guild signatures) are not comparable with v2; the old `c1_guild_definitions.csv` is superseded when reports are rebuilt (T-2.9).
- ⚠️ `fguild_sulfur_h2s` (`PWY-1541` nonzero in `33` of `1,638` samples) is expected to fail the `>= 10%` retention rule downstream and be reported as insufficient prevalence; this is expected, not an error.
- ✅ All guild column lists (`c1/features.py`, `c2/lme_signatures.py`) are derived from the YAML; column names (`<guild_id>_log`, `guild_protective_vs_pathobiont_logratio`) are unchanged.

### ADR-018: Failed MGX profiles excluded per omics family in C2 (2026-11-23)
**Context:**
- The C2 cohort relied on a stale v1 zero-sum list; failed profiles were silently imputed as compositional centres (I-038).

**Decision:**
- Owner decision 2026-11-23: C2 uses all 318 IBD dev current-FC visits; a visit is dropped only from the families whose profile is empty in the data (species/taxonomic guilds 316, pathways/functional guilds 314; 56 participants). The same rule applies to robustness, RQ2c and the Phase 6 replication.
- Operational definitions fixed before results: an RQ2a hit is "supported" by a check if it keeps its sign with BH-FDR < 0.05 (checks: pc 1e-5, multiplicative replacement, non-CLR log10, all 56 LOO drops); RQ2b is not run when RQ2a has no pathway hit.

**Alternatives Considered:**
- Drop all 6 failed-profile visits from every family (loses valid species data) -> Rejected.
- Keep the frozen 317-visit cohort (silent imputation) -> Rejected.

**Consequences:**
- ✅ No imputed microbiome values in C2 inference.
- ❌ Per-family n differs from the Amendment's "317 visits"; disclosed as a deviation.

### ADR-019: C3 rebuilt as participant-grouped OOF cross-conformal around the final C1 model only (2026-11-23)
**Context:**
- v1 C3 wrapped several models with leakage-prone preprocessing and was labelled CV+. Amendment 1 §6 freezes a single-model, leak-free design.

**Decision:**
- C3 wraps only `final_model.json` (LAD AR(1)+horizon), refitted inside every inner fold, plus Persistence as reference; U0 (exact 1/m_p participant-cluster quantile), U2 (Ridge σ̂ on M1 clinical covariates, cross-fitted on a second shuffled partition) with the Spearman ≥ 0.2 drop gate, U1 diagnostic only, U3 width-based abstention.
- Development result: the gate fails (Spearman −0.09 IBD, −0.07 all), so U2 and U3 are dropped and U0 is the reported method; §6.3 calibration values are computed for freezing in Phase 6.

**Alternatives Considered:**
- Barber CV+ / CQR / three-class sets -> Rejected (Amendment §6, P-5(e)).

**Consequences:**
- ✅ Valid participant-weighted coverage (0.927, CI contains 0.90) with no leakage.
- ❌ Intervals are wide and rarely decisive at 50/250 µg/g; no usable abstention signal.


### ADR-020: Post hoc exploratory subtype models (CD, UC, nonIBD) on development data (2026-11-24)
**Context:**
- Amendment 1 §10.2 replaced subtype-specific models with error strata. The owner asked for separate C1 and next-visit C2 models per group after seeing the pooled results.

**Decision:**
- Run them as post hoc, exploratory and development-only (`micro_trace.exploratory.subtype_models`). The Amendment is not edited. Rules and code fixed before results (`82d2e11`): group-inapplicable disease scores blanked, frozen folds, unchanged nested selection, t reference (df = G - participant-level columns) for C2.

**Alternatives Considered:**
- Keep error strata only -> Declined by the owner. Use the RQ2c normal reference -> Rejected before results (too optimistic at 19 to 34 clusters); its p-values are saved and reported.

**Consequences:**
- ✅ Shows no hidden subtype benefit: no contrast passes Holm in any group, no C2 feature passes FDR 0.05.
- ❌ Small groups, wide intervals, unstable nonIBD fits; no claim can rest on these results.
