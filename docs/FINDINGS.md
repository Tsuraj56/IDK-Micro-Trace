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

**Pooled models, error by group (pre-specified form).** The frozen Amendment (section 10.2) replaced subtype-specific models with error by group. Error in v2's all-participant models, development only:

| Model (trained on all 75) | CD (178 pairs) | UC (108) | nonIBD (85) |
|---|---|---|---|
| Persistence | 0.231 | 0.324 | 0.277 |
| AR(1)+horizon | **0.224** | **0.313** | 0.270 |
| M1 clinical | 0.228 | 0.318 | 0.273 |
| M1_traj clinical with history | 0.231 | 0.317 | **0.260** |
| M2 taxonomy | 0.228 | 0.322 | 0.274 |
| M4 both | 0.228 | 0.323 | 0.275 |

Among the baselines and nested arms, the simple line has the lowest error in CD and UC. In nonIBD, M1_traj is lower. No group difference was tested. *Correction (2026-11-24): an earlier version of this section said the line was lowest in all three groups; it had compared only five models and left out M1_traj.*

**Separate models per group (POST HOC, EXPLORATORY).** Fitted on 2026-11-24 at the owner's request. This departs from Amendment section 10.2. Development data only; the test set was not read; the final model, C3 and the primary results are unchanged. Code was committed before any result (`82d2e11`). Each group uses its own participants only, the frozen outer folds and the unchanged nested selection. Disease scores that do not apply to a group are blanked.

| Model (trained on one group) | CD (34 people) | UC (22) | nonIBD (19) |
|---|---|---|---|
| Persistence | 0.231 | 0.324 | **0.277** |
| AR(1) | 0.228 | 0.323 | 0.349 |
| AR(1)+horizon | **0.225** | **0.318** | 0.394 |
| M1 clinical | 0.230 | 0.320 | 0.330 |
| M1_traj | 0.242 | 0.332 | 0.317 |
| M2 taxonomy | 0.230 | 0.333 | 0.314 |
| M3 function | 0.234 | 0.339 | 0.325 |
| M4 both | 0.230 | 0.334 | 0.305 |
| M5 both with history | 0.231 | 0.324 | 0.314 |

- **No microbiome arm improved on its clinical counterpart in any group.** None of the 18 contrasts passes Holm within its group (smallest p 0.144). The two with an unadjusted interval that excludes zero both show function (M3) making the forecast **worse** than M1: CD -0.005, UC -0.019. A positive delta means the richer model is better.
- **Splitting by group did not help the simple line.** CD 0.225 against 0.224 and UC 0.318 against 0.311 for the pooled IBD model on the same pairs. Other arms move either way (for example CD M1 0.230 against 0.246, UC M1+seq 0.345 against 0.320); these differences were not tested.
- **In nonIBD nothing beats copying today's value, and the fits are unstable.** When fold 3, which contains E5002, is held out, the fitted dependence on today's FC largely disappears and that fold's error is 0.81. E5002 and H4008 carry the largest errors. The microbiome arms look better than M1 there (M4 by 0.025, 95% CI -0.024 to 0.094), but all are worse than persistence. Leaving E5002's pairs out of the scoring (models not refitted), persistence is still first, but M1_traj is only 0.0003 behind (0.2912 against 0.2915).
- **Up/down accuracy is not informative here.** Predicting a constant (B0) already scores 56% in CD, 62% in UC and 66% in nonIBD. The best values are CD 62% (AR(1)+horizon), UC 63% (M1) and nonIBD 67% (OLS AR(1)); all microbiome arms are at 47% to 59%.
- Intervals are wide (nonIBD AR(1)+horizon 0.234 to 0.585) and no group model is claimed as a result. v1's subtype models used different features and populations, so they are not comparable line by line.

## C2: bacteria and pathways linked to inflammation

| | v1 | v2 |
|---|---|---|
| Same-visit hits at FDR < 0.05 | 2 guilds, 4 species, 20 pathways | 1 of 118 species, 0 of 361 pathways, 0 of 7 guilds |
| Main marker | Pathobiont guild up, protective ratio down, *Veillonella dispar* up | *Ruminococcus bicirculans* lower when FC is higher (beta -0.086, 95% CI -0.131 to -0.042, FDR 0.035) |
| Robustness | not applied in this form | Method-sensitive: FDR fails with a 1e-5 pseudocount (0.055), non-CLR log10 (0.069) and 10 of 56 leave-one-out drops; selected in 1 of 100 half-samples |
| Test set (post hoc, estimates only) | not run | Same sign, near zero: -0.004 against -0.086 |
| Next visit | "Clear predictors" after splitting CD and UC | 0 main effects. Two species differ between CD and UC: *Barnesiella intestinihominis* (FDR 0.0009) and *Fusicatenibacter saccharivorans* (FDR 0.0004); exploratory |
| nonIBD participants | 103 pathways and 3 guilds | 0 hits at FDR < 0.05 |

- **C2 by group.** Same-visit models were fitted separately for CD (197 visits, 34 people), UC (121 visits, 22 people) and nonIBD (98 visits, 19 people). None has a hit at FDR < 0.05. In the pre-specified analysis, next-visit models (RQ2c) were not fitted separately: they test a feature-by-diagnosis interaction in one model. All of this is supplementary or exploratory.
- **Next-visit models per group (POST HOC, EXPLORATORY; same terms as the C1 subtype models).** No feature passes FDR 0.05 in CD (489 features), UC (484) or nonIBD (504), nor in nonIBD without H4009 or without E5002. P-values use a t reference chosen before results, because the normal one is too optimistic with 19 to 34 people. v1's three hits keep their sign: *B. intestinihominis* in CD -0.167 (v1 -0.162; FDR 0.15), *F. saccharivorans* in UC -0.167 (v1 -0.184; FDR 0.54), *D. invisus* in CD +0.092 (v1 +0.100; FDR 0.81). With the normal reference, used by the pre-specified RQ2c, *B. intestinihominis* in CD would pass (FDR 0.040) and the other two would not (0.10, 0.55). Same people as v1, so not independent evidence.
- **Limits of those fits.** In each nonIBD run, 5 features have no usable standard error (kept in the correction with p = 1, but labelled `ok` and counted as tested in the output files), 3 to 5 more have a degenerate standard error above 1, and 7 to 13 used the fallback covariance. None is a hit. The CD and UC fits had none of these problems.
- **Not all of the v1 signal disappears.** Adding the nonIBD participants back (75 people), 28 pathways and 1 guild pass FDR 0.05 in v2. The drop from v1 therefore reflects the IBD-only population as well as the stricter method, and the two cannot be separated here.
- The two species that differ between CD and UC also appeared in v1. It is the same data, so this is not independent confirmation.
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
5. **Not fully re-reviewed.** Two independent reviews checked the manuscript numbers. The wording added after the second review has not been reviewed again, and this document, including the subtype models, has not been independently reviewed.

## Where the numbers come from

- v2 C1: `micro_trace/reports/c1_v2/{primary,analysis}/`, `final_model.json`. C2: `c2_v2/` (`c2_lme_all.csv`, `robustness/`, `rq2c/`, `supplement/`). C3: `c3_v2/`. Test: `test_v2/post_hoc/` (C1, C3) and its nested run 3 folder (C2 replication). Tables: `docs/manuscript/tables/`. Post hoc subtype models: `exploratory_subtype/`.
- v1: `micro_trace/reports/MICRO_TRACE_C1_C2_C3_{Research,Simple_English}_Report.md`; v1's flare definition is in `c3/conformal.py` at commit `04a8da6`.
