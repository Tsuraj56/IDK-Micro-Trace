# Table 2. C1: forecasting beyond today's fecal calprotectin

### Development pooled out-of-fold MAE: baselines and nested arms

- Final model selected on development: LAD_AR1_horizon (pooled OOF MAE 0.2569, 95% CI 0.2117-0.3045).
- MAE on log10(FC+1); pooled out-of-fold, participant-grouped; IBD development (CD+UC).

| partition | model | arm | selected_family | n_pairs | n_participants | pooled_oof_mae (95% CI) |
|---|---|---|---|---|---|---|
| development | B0 | baseline | B0 | 286 | 56 | 0.5029 [0.4649, 0.5399] |
| development | LAD_AR1 | baseline | LAD_AR1 | 286 | 56 | 0.2615 [0.2160, 0.3105] |
| development | LAD_AR1_horizon | baseline | LAD_AR1_horizon | 286 | 56 | 0.2569 [0.2117, 0.3045] |
| development | M1+seq__nested | M1+seq | QuantileRegressor(0.5) | 286 | 56 | 0.2631 [0.2170, 0.3134] |
| development | M1__nested | M1 | HGB-L1 | 286 | 56 | 0.2748 [0.2286, 0.3233] |
| development | M1_traj__nested | M1_traj | HGB-L1 | 286 | 56 | 0.2658 [0.2195, 0.3154] |
| development | M2__nested | M2 | QuantileRegressor(0.5) | 286 | 56 | 0.2643 [0.2173, 0.3150] |
| development | M3__nested | M3 | QuantileRegressor(0.5) | 286 | 56 | 0.2663 [0.2211, 0.3161] |
| development | M4__nested | M4 | QuantileRegressor(0.5) | 286 | 56 | 0.2690 [0.2252, 0.3163] |
| development | M5__nested | M5 | QuantileRegressor(0.5) | 286 | 56 | 0.2697 [0.2254, 0.3174] |
| development | OLS_AR1 | baseline | OLS_AR1 | 286 | 56 | 0.2969 [0.2621, 0.3342] |
| development | OLS_AR1_horizon | baseline | OLS_AR1_horizon | 286 | 56 | 0.2934 [0.2575, 0.3316] |
| development | Persistence | baseline | Persistence | 286 | 56 | 0.2662 [0.2186, 0.3171] |

### Confirmatory paired contrasts (development)

- delta_mae = MAE(reference) - MAE(candidate), log10(FC+1); positive favours the candidate.
- Six confirmatory contrasts, Holm-adjusted; win = the candidate is better (positive delta_mae) and the Holm-adjusted test is significant; as read from the input flag.

| partition | n_pairs | analysis | contrast | delta_mae (95% CI) | p | p_holm | win |
|---|---|---|---|---|---|---|---|
| development | 286 | primary IBD | M2 vs M1 | 0.0106 [-0.0008, 0.0247] | 0.074 | 0.296 | no |
| development | 286 | primary IBD | M3 vs M1 | 0.0086 [-0.0044, 0.0235] | 0.251 | 0.753 | no |
| development | 286 | primary IBD | M4 vs M1 | 0.0059 [-0.0092, 0.0215] | 0.487 | 0.908 | no |
| development | 286 | primary IBD | M5 vs M1_traj | -0.0039 [-0.0154, 0.0068] | 0.454 | 0.908 | no |
| development | 286 | primary IBD | M1 vs LAD_AR1 | -0.0133 [-0.0283, -0.0021] | 0.008 | 0.008 | no |
| development | 286 | primary IBD | M1 vs LAD_AR1_horizon | -0.0180 [-0.0350, -0.0045] | 0.004 | 0.008 | no |

### Sensitivity analyses of the confirmatory contrasts (development)

- Same confirmatory contrasts under the pre-specified sensitivity populations.

| partition | n_pairs | analysis | contrast | delta_mae (95% CI) | p | p_holm | win |
|---|---|---|---|---|---|---|---|
| development | 286 | P-1 (calprotectin floor) | M2 vs M1 | 0.0069 [-0.0015, 0.0168] | 0.122 | 0.488 | no |
| development | 286 | P-1 (calprotectin floor) | M3 vs M1 | 0.0069 [-0.0015, 0.0168] | 0.122 | 0.488 | no |
| development | 286 | P-1 (calprotectin floor) | M4 vs M1 | 0.0069 [-0.0015, 0.0168] | 0.122 | 0.488 | no |
| development | 286 | P-1 (calprotectin floor) | M5 vs M1_traj | -0.0040 [-0.0106, 0.0023] | 0.211 | 0.488 | no |
| development | 286 | P-1 (calprotectin floor) | M1 vs LAD_AR1 | -0.0079 [-0.0177, 0.0005] | 0.059 | 0.118 | no |
| development | 286 | P-1 (calprotectin floor) | M1 vs LAD_AR1_horizon | -0.0072 [-0.0184, 0.0021] | 0.165 | 0.165 | no |
| development | 229 | P-4 (medication-stable pairs) | M2 vs M1 | 0.0112 [-0.0010, 0.0262] | 0.084 | 0.336 | no |
| development | 229 | P-4 (medication-stable pairs) | M3 vs M1 | 0.0093 [-0.0045, 0.0256] | 0.225 | 0.675 | no |
| development | 229 | P-4 (medication-stable pairs) | M4 vs M1 | 0.0055 [-0.0101, 0.0229] | 0.546 | 0.675 | no |
| development | 229 | P-4 (medication-stable pairs) | M5 vs M1_traj | -0.0063 [-0.0177, 0.0056] | 0.258 | 0.675 | no |
| development | 229 | P-4 (medication-stable pairs) | M1 vs LAD_AR1 | -0.0134 [-0.0289, -0.0016] | 0.017 | 0.022 | no |
| development | 229 | P-4 (medication-stable pairs) | M1 vs LAD_AR1_horizon | -0.0173 [-0.0361, -0.0024] | 0.011 | 0.022 | no |
| development | 371 | all-participant (IBD + nonIBD) | M2 vs M1 | -0.0016 [-0.0036, 0.0003] | 0.107 | 0.214 | no |
| development | 371 | all-participant (IBD + nonIBD) | M3 vs M1 | -0.0023 [-0.0042, -0.0003] | 0.021 | 0.084 | no |
| development | 371 | all-participant (IBD + nonIBD) | M4 vs M1 | -0.0023 [-0.0042, -0.0003] | 0.021 | 0.084 | no |
| development | 371 | all-participant (IBD + nonIBD) | M5 vs M1_traj | -0.0039 [-0.0115, 0.0037] | 0.305 | 0.305 | no |
| development | 371 | all-participant (IBD + nonIBD) | M1 vs LAD_AR1 | -0.0000 [-0.0017, 0.0017] | 0.955 | 0.955 | no |
| development | 371 | all-participant (IBD + nonIBD) | M1 vs LAD_AR1_horizon | -0.0040 [-0.0093, 0.0011] | 0.155 | 0.310 | no |

### RQ1b probability of next-visit FC >= 250 (development)

- RQ1b: Platt-calibrated probability of next-visit FC >= 250 ug/g, IBD development.

| partition | model | n_pairs | stratum | events (FC>=250 next visit) | auroc (95% CI) | brier (95% CI) |
|---|---|---|---|---|---|---|
| development | Persistence | 286 | all pairs | 58 | 0.811 [0.721, 0.884] | 0.124 [0.088, 0.160] |
| development | LAD_AR1 | 286 | all pairs | 58 | 0.812 [0.721, 0.886] | 0.125 [0.089, 0.161] |
| development | LAD_AR1_horizon | 286 | all pairs | 58 | 0.805 [0.713, 0.880] | 0.128 [0.092, 0.164] |
| development | M1__nested | 286 | all pairs | 58 | 0.809 [0.717, 0.881] | 0.127 [0.091, 0.164] |
| development | Persistence | 225 | index FC < 250 (new flare) | 23 | 0.680 [0.553, 0.785] | 0.090 [0.061, 0.125] |
| development | LAD_AR1 | 225 | index FC < 250 (new flare) | 23 | 0.679 [0.553, 0.783] | 0.091 [0.061, 0.125] |
| development | LAD_AR1_horizon | 225 | index FC < 250 (new flare) | 23 | 0.667 [0.540, 0.776] | 0.092 [0.062, 0.126] |
| development | M1__nested | 225 | index FC < 250 (new flare) | 23 | 0.694 [0.554, 0.798] | 0.089 [0.060, 0.122] |

### RQ1d direction of change (development)

- RQ1d: three-class direction (Rise = delta log10(FC+1) >= +0.30), IBD development.

| partition | model | stratum | n_true_rise | n_pred_rise | balanced_accuracy (95% CI) | rise_sensitivity (95% CI) |
|---|---|---|---|---|---|---|
| development | Persistence | all pairs | 32 | 0 | 0.333 [0.333, 0.333] | 0.000 [0.000, 0.000] |
| development | LAD_AR1 | all pairs | 32 | 0 | 0.333 [0.333, 0.333] | 0.000 [0.000, 0.000] |
| development | LAD_AR1_horizon | all pairs | 32 | 2 | 0.354 [0.333, 0.383] | 0.062 [0.000, 0.148] |
| development | M1__nested | all pairs | 32 | 1 | 0.329 [0.323, 0.334] | 0.000 [0.000, 0.000] |
| development | M2__nested | all pairs | 32 | 0 | 0.333 [0.333, 0.333] | 0.000 [0.000, 0.000] |
| development | Persistence | index FC < 250 | 32 | 0 | 0.333 [0.333, 0.333] | 0.000 [0.000, 0.000] |
| development | LAD_AR1 | index FC < 250 | 32 | 0 | 0.333 [0.333, 0.333] | 0.000 [0.000, 0.000] |
| development | LAD_AR1_horizon | index FC < 250 | 32 | 2 | 0.354 [0.333, 0.381] | 0.062 [0.000, 0.143] |
| development | M1__nested | index FC < 250 | 32 | 1 | 0.328 [0.319, 0.334] | 0.000 [0.000, 0.000] |
| development | M2__nested | index FC < 250 | 32 | 0 | 0.333 [0.333, 0.333] | 0.000 [0.000, 0.000] |

### Test MAE per locked suite member (post hoc)

- Locked suite members only (Persistence, LAD AR(1), LAD AR(1)+horizon, M1, M2); post hoc run.

| partition | model | n_pairs | n_participants | block | mae (95% CI) | mae_participant_weighted (95% CI) |
|---|---|---|---|---|---|---|
| test (post hoc) | LAD_AR1 | 55 | 13 | primary IBD | 0.1980 [0.1321, 0.2682] | 0.1844 [0.1193, 0.2589] |
| test (post hoc) | LAD_AR1_horizon | 55 | 13 | primary IBD | 0.1962 [0.1292, 0.2648] | 0.1826 [0.1171, 0.2554] |
| test (post hoc) | M1 | 55 | 13 | primary IBD | 0.1943 [0.1253, 0.2671] | 0.1815 [0.1145, 0.2583] |
| test (post hoc) | M2 | 55 | 13 | primary IBD | 0.1970 [0.1270, 0.2709] | 0.1845 [0.1160, 0.2616] |
| test (post hoc) | Persistence | 55 | 13 | primary IBD | 0.1966 [0.1255, 0.2734] | 0.1831 [0.1157, 0.2621] |
| test (post hoc) | LAD_AR1 | 74 | 18 | all-participant sensitivity | 0.1765 [0.1216, 0.2311] | 0.1678 [0.1168, 0.2279] |
| test (post hoc) | LAD_AR1_horizon | 74 | 18 | all-participant sensitivity | 0.1754 [0.1209, 0.2288] | 0.1672 [0.1179, 0.2252] |
| test (post hoc) | M1 | 74 | 18 | all-participant sensitivity | 0.1730 [0.1164, 0.2297] | 0.1646 [0.1117, 0.2262] |
| test (post hoc) | M2 | 74 | 18 | all-participant sensitivity | 0.1739 [0.1166, 0.2318] | 0.1653 [0.1118, 0.2281] |
| test (post hoc) | Persistence | 74 | 18 | all-participant sensitivity | 0.1755 [0.1180, 0.2350] | 0.1667 [0.1126, 0.2296] |

### Test contrasts with same-sign replication flag (post hoc)

- Replication note from the input: same-direction agreement of point estimates only; no test significance claimed.
- Same sign refers to the point estimates only.

| partition | n_pairs | contrast | block | test_delta_mae (95% CI) | dev_delta_mae | p_unadjusted_descriptive | same_sign_as_dev |
|---|---|---|---|---|---|---|---|
| test (post hoc) | 55 | M1 vs LAD_AR1 | primary IBD | 0.0038 [-0.0008, 0.0100] | -0.0133 | 0.141 | no |
| test (post hoc) | 55 | M1 vs LAD_AR1_horizon | primary IBD | 0.0019 [-0.0049, 0.0088] | -0.0180 | 0.599 | no |
| test (post hoc) | 55 | M2 vs M1 | primary IBD | -0.0027 [-0.0069, 0.0017] | 0.0106 | 0.259 | no |
| test (post hoc) | 55 | final vs LAD_AR1 | primary IBD | 0.0019 [-0.0041, 0.0083] | 0.0047 | 0.537 | yes |
| test (post hoc) | 55 | LAD_AR1 vs Persistence | primary IBD | -0.0015 [-0.0111, 0.0078] | 0.0047 | 0.786 | no |
| test (post hoc) | 55 | LAD_AR1_horizon vs Persistence | primary IBD | 0.0004 [-0.0106, 0.0120] | 0.0093 | 0.949 | yes |
| test (post hoc) | 55 | M1 vs Persistence | primary IBD | 0.0023 [-0.0040, 0.0084] | -0.0086 | 0.435 | no |
| test (post hoc) | 55 | M2 vs Persistence | primary IBD | -0.0005 [-0.0057, 0.0066] | 0.0019 | 0.893 | no |
| test (post hoc) | 74 | M1 vs LAD_AR1 | all-participant sensitivity | 0.0035 [0.0004, 0.0070] | -0.0000 | 0.029 | no |
| test (post hoc) | 74 | M1 vs LAD_AR1_horizon | all-participant sensitivity | 0.0024 [-0.0047, 0.0100] | -0.0040 | 0.541 | no |
| test (post hoc) | 74 | M2 vs M1 | all-participant sensitivity | -0.0009 [-0.0033, 0.0012] | -0.0016 | 0.450 | yes |
| test (post hoc) | 74 | final vs LAD_AR1 | all-participant sensitivity | 0.0011 [-0.0062, 0.0081] | 0.0039 | 0.714 | yes |
| test (post hoc) | 74 | LAD_AR1 vs Persistence | all-participant sensitivity | -0.0010 [-0.0074, 0.0051] | 0.0044 | 0.752 | no |
| test (post hoc) | 74 | LAD_AR1_horizon vs Persistence | all-participant sensitivity | 0.0001 [-0.0105, 0.0100] | 0.0083 | 0.948 | yes |
| test (post hoc) | 74 | M1 vs Persistence | all-participant sensitivity | 0.0025 [-0.0019, 0.0066] | 0.0043 | 0.267 | yes |
| test (post hoc) | 74 | M2 vs Persistence | all-participant sensitivity | 0.0016 [-0.0011, 0.0039] | 0.0027 | 0.232 | yes |

### Minimum detectable effect (MDE)

- Minimum detectable effect on the test partition at its participant count.

| partition | contrast | set | delta_mae_dev | mde_test | g_dev | g_test |
|---|---|---|---|---|---|---|
| development-derived design quantity | M2 vs M1 | primary_ibd | 0.0106 | 0.0379 | 56 | 13 |
| development-derived design quantity | M3 vs M1 | primary_ibd | 0.0086 | 0.0422 | 56 | 13 |
| development-derived design quantity | M4 vs M1 | primary_ibd | 0.0059 | 0.0459 | 56 | 13 |
| development-derived design quantity | M5 vs M1_traj | primary_ibd | -0.0039 | 0.0321 | 56 | 13 |
| development-derived design quantity | M1 vs LAD_AR1 | primary_ibd | -0.0133 | 0.0387 | 56 | 13 |
| development-derived design quantity | M1 vs LAD_AR1_horizon | primary_ibd | -0.0180 | 0.0461 | 56 | 13 |
| development-derived design quantity | M2 vs M1 | all | -0.0016 | 0.0057 | 75 | 18 |
| development-derived design quantity | M3 vs M1 | all | -0.0023 | 0.0057 | 75 | 18 |
| development-derived design quantity | M4 vs M1 | all | -0.0023 | 0.0057 | 75 | 18 |
| development-derived design quantity | M5 vs M1_traj | all | -0.0039 | 0.0221 | 75 | 18 |
| development-derived design quantity | M1 vs LAD_AR1 | all | -0.0000 | 0.0049 | 75 | 18 |
| development-derived design quantity | M1 vs LAD_AR1_horizon | all | -0.0040 | 0.0154 | 75 | 18 |

_Test-partition values are post hoc: the original frozen locked run failed before writing results; the valid test results come from the post hoc run (commit c8fa81c) with the fitted model artifacts byte-identical, except the C2 replication in Table 3, which comes from the later post hoc run 3 (test_v2/post_hoc/post_hoc/post_hoc/post_hoc/test_c2_replication.json). No test significance is claimed._
