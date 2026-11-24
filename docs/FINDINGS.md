# MICRO-TRACE findings: previous (v1) and current (v2)

Compiled 2026-11-24. The current results are from the v2 re-analysis. The v1 results are shown for comparison only and must not be cited: they are superseded (`micro_trace/reports/MICRO_TRACE_C1_C2_C3_Research_Report.md`).

## In one paragraph

v1 reported a modest forecasting gain from the microbiome, many bacterial signals, and prediction ranges that adapt to each patient. v2 finds **no detectable forecasting benefit from stool metagenomics**, **one fragile bacterial marker that did not hold up in size**, and **prediction intervals with adequate average coverage that are too wide to be useful** at the clinical cutoffs. The evidence is 56 development participants with IBD plus a post hoc evaluation on 13 test participants, which is too small to exclude a moderate benefit.

## Reading the comparison

- **Population.** v1 pooled 75 development participants, including 19 without IBD (371 visit pairs). v2's main analysis is IBD only: 56 participants, 286 pairs. The two are not like for like. v2 also ran all 75 as a sensitivity analysis, with the same conclusion: no microbiome contrast passed. The reasons for IBD only: the original protocol specified confirmed CD or UC, so v1's inclusion of nonIBD was an undisclosed deviation; and v1's nonIBD C2 result fell from 103 pathways to 2 when one person was removed. The cost is fewer people and less power.
- **Method.** v2 uses arm-isolated features, participant-grouped nested model selection, pre-specified contrasts with Holm correction, and, for C2, a within-participant model adjusted for study site and read depth. v1 had none of these together.
- **Test set.** v1 did not use it. All v2 test results are **post hoc** (see "Limits").
- **Error unit.** MAE on log10(FC+1), where FC is faecal calprotectin. Lower is better.

## C1: forecasting the next visit's calprotectin

| | v1 (75 participants) | v2 (56 participants with IBD) |
|---|---|---|
| Best model | 691-feature blend with a neural network | LAD AR(1)+horizon: today's FC and days to the next visit |
| Development MAE, best model | 0.2604 | 0.2569 (95% CI 0.212 to 0.304) |
| Development MAE, copying today's value | 0.2669 | 0.2662 |
| Microbiome | 70 guild and clinical features reported to beat 648 raw ones | No arm beat the clinical model: M2 +0.011, M3 +0.009, M4 +0.006, M5 vs M1_traj -0.004; smallest Holm p 0.296 |
| Clinical features (M1) | Part of the best single-arm model (MAE 0.2616) | Worse than AR(1) by 0.013 and than AR(1)+horizon by 0.018 (Holm p 0.008 for both) |
| Up/down direction accuracy | 62.2% to 62.3% (blends) | Final line **63.3%**, AR(1) 59.8%, M1 59.1%, M5 58.7%, M2 55.2%; not defined for persistence (supplementary metric) |
| Meaningful change (2-fold rise) | not reported in this form | The final model flagged 2 and both were real, but there were 32; balanced accuracy 0.354 (0.333 is chance) |
| Test set (post hoc, 13 participants, 55 pairs) | not run | M1 0.194, final 0.196, persistence 0.197, M2 0.197, AR(1) 0.198: all within 0.004 |

- On all 75 development participants, v2's two-input line has MAE **0.2604**, the same as v1's 691-feature blend. The setups differ, so this is suggestive rather than proof.
- Direction accuracy counts every small change, and mean reversion alone gives about 60% (Amendment 1, section 4.8). The two-input line scores as high as v1's blends, and adding the microbiome lowered it in v2.
- The development result that M1 is worse than AR(1) did not replicate in sign on the test set (+0.004).

### C1 by group

Separate models for CD, UC and nonIBD were **not** fitted in v2. The frozen Amendment (section 10.2) replaced them with error by group, from models trained on everyone. v1 fitted them after its pooled results had been seen. Error in v2's all-participant models, development only:

| Model | CD (178 pairs) | UC (108) | nonIBD (85) |
|---|---|---|---|
| Persistence | 0.231 | 0.324 | 0.277 |
| AR(1)+horizon | 0.224 | 0.313 | 0.270 |
| M1 clinical | 0.228 | 0.318 | 0.273 |
| M2 taxonomy | 0.228 | 0.322 | 0.274 |
| M4 both | 0.228 | 0.323 | 0.275 |

The simple line has the lowest error in all three groups. These are descriptive point estimates from pooled models; no group difference was tested. v1's subtype models used different features and populations, so they are not comparable line by line.

## C2: bacteria and pathways linked to inflammation

| | v1 | v2 |
|---|---|---|
| Same-visit hits at FDR < 0.05 | 2 guilds, 4 species, 20 pathways | 1 of 118 species, 0 of 361 pathways, 0 of 7 guilds |
| Main marker | Pathobiont guild up, protective ratio down, *Veillonella dispar* up | *Ruminococcus bicirculans* lower when FC is higher (beta -0.086, 95% CI -0.131 to -0.042, FDR 0.035) |
| Robustness | not applied in this form | Method-sensitive: FDR fails with a 1e-5 pseudocount (0.055), non-CLR log10 (0.069) and 10 of 56 leave-one-out drops; selected in 1 of 100 half-samples |
| Test set (post hoc, estimates only) | not run | Same sign, near zero: -0.004 against -0.086 |
| Next visit | "Clear predictors" after splitting CD and UC | 0 main effects. Two species differ between CD and UC: *Barnesiella intestinihominis* (FDR 0.0009) and *Fusicatenibacter saccharivorans* (FDR 0.0004); exploratory |
| nonIBD participants | 103 pathways and 3 guilds | 0 hits at FDR < 0.05 |

- **C2 by group.** Same-visit models were fitted separately for CD (197 visits, 34 people), UC (121 visits, 22 people) and nonIBD (98 visits, 19 people). None has a hit at FDR < 0.05. Next-visit models (RQ2c) were not fitted separately: they test a feature-by-diagnosis interaction in one model. All of this is supplementary or exploratory.
- **Not all of the v1 signal disappears.** Adding the nonIBD participants back (75 people), 28 pathways and 1 guild pass FDR 0.05 in v2. The drop from v1 therefore reflects the IBD-only population as well as the stricter method, and the two cannot be separated here.
- The two CD/UC species also appeared in v1. It is the same data, so this is not independent confirmation.
- Across all 361 pathways, development and test effects correlate (r 0.66, 74% same sign). This is descriptive: pathways are strongly inter-correlated. For species r is 0.16.
- v1 and an early v2 run used a stale list of "empty" samples, which dropped one valid visit and kept failed profiles. Corrected in v2 (ADR-018).
- No species-level evidence linking *R. bicirculans* to IBD was found. Describe it as an inflammation-associated marker, never a driver.

## C3: uncertainty of the forecasts

| | v1 (75 participants) | v2 (56 participants with IBD) |
|---|---|---|
| Reported method | U2, adapts its width | U0, fixed width. U2 failed its pre-set gate (Spearman -0.09, required 0.20) |
| Coverage, per visit (target 90%) | U2 90.6%; U0 89.8% | U0 94.4% |
| Coverage, participant-weighted | U2 91.6% (sensitivity) | U0 92.7% (95% CI 87.8 to 96.6) |
| Coverage on the test set (post hoc) | not run | U0 96.4% per visit, 96.5% participant-weighted |
| Abstention (U3) | MAE 0.31 to 0.28 when keeping 49% of visits | Dropped with U2 |
| Usefulness | Described as a safe range | 72% of intervals span both 50 and 250 ug/g |
| Uneven coverage | 88.5% in "active flares" | CD 98%, UC 84%; today's FC 250 or above: 85% participant-weighted, 90% per visit |

- v1's "active flare" group was defined by the **next** visit's FC, which is unknown when forecasting. v2 groups by today's FC.
- v1's own fixed-width method already covered about 90%, so its adaptive method added little.

## Limits that apply to all v2 results

1. **Small.** 56 development and 13 test participants. The minimum detectable difference on the test set is 0.032 to 0.046, several times larger than the development effects.
2. **Post hoc test stage.** The frozen run crashed before writing results. Code changed after the freeze, which the protocol did not allow, and the test set was read by four scorer runs. The fitted models did not change. The C2 replication used a within-participant estimator chosen after unblinding, without any C2 test result having been seen. Full record: manuscript section 2.6. Gate 6 is recorded as **not met**.
3. **One cohort**, with no external validation; about half of the development participants were under 18 at consent.
4. **Observational.** No result supports a causal or clinical claim, and there is no flare-prediction claim.
5. **Not fully re-reviewed.** Two independent reviews checked the manuscript numbers. The wording added after the second review has not been reviewed again, and this document has not been independently reviewed.

## Where the numbers come from

- v2 C1: `micro_trace/reports/c1_v2/{primary,analysis}/`, `final_model.json`. C2: `c2_v2/` (`c2_lme_all.csv`, `robustness/`, `rq2c/`, `supplement/`). C3: `c3_v2/`. Test: `test_v2/post_hoc/` (C1, C3) and its nested run 3 folder (C2 replication). Tables: `docs/manuscript/tables/`.
- v1: `micro_trace/reports/MICRO_TRACE_C1_C2_C3_{Research,Simple_English}_Report.md`; v1's flare definition is in `c3/conformal.py` at commit `04a8da6`.
