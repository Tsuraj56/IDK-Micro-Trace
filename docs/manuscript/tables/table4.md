# Table 4. C3: participant-grouped cross-conformal intervals

### Interval systems on development

- U0 is the reported method; U2 and U3 are dropped by the Spearman gate (scale estimate does not rank error); U2 intervals are shown for transparency only.
- Coverage target 0.90; participant-weighted coverage uses 1/m_p weights; widths on log10(FC+1) and in ug/g.

| partition | population | system | role | n_pairs | n_participants | coverage_visit (95% CI) | coverage_participant_weighted (95% CI) | median_participant_coverage (95% CI) | median_width_log10 | median_width_ug_per_g | spanning_50_and_250_visit | spanning_50_and_250_pw |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| development | primary IBD | U0 (reported) | reported method | 286 | 56 | 0.944 [0.914, 0.972] | 0.927 [0.878, 0.966] | 1.000 [1.000, 1.000] | 1.864 | 1228 | 0.724 | 0.697 |
| development | primary IBD | U0 (Persistence reference) | reference | 286 | 56 | 0.930 [0.890, 0.966] | 0.928 [0.885, 0.965] | 1.000 [1.000, 1.000] | 1.872 | 1338 | 0.717 | 0.688 |
| development | primary IBD | U2 locally weighted | dropped_by_gate (Spearman -0.0895; threshold 0.20) | 286 | 56 | 0.923 [0.878, 0.961] | 0.921 [0.876, 0.961] | 1.000 [1.000, 1.000] | 1.838 | 1050 | 0.734 | 0.717 |
| development | primary IBD | U3 width-based abstention | dropped_by_gate (Spearman -0.0895; threshold 0.20) | NA | NA |  |  |  |  |  |  |  |
| development | all-participant sensitivity | U0 (reported) | reported method | 371 | 75 | 0.916 [0.875, 0.950] | 0.906 [0.858, 0.946] | 1.000 [1.000, 1.000] | 1.686 | 511 | 0.612 | 0.571 |
| development | all-participant sensitivity | U0 (Persistence reference) | reference | 371 | 75 | 0.919 [0.883, 0.951] | 0.909 [0.864, 0.947] | 1.000 [1.000, 1.000] | 1.751 | 569 | 0.609 | 0.570 |
| development | all-participant sensitivity | U2 locally weighted | dropped_by_gate (Spearman -0.0697; threshold 0.20) | 371 | 75 | 0.922 [0.882, 0.955] | 0.912 [0.863, 0.952] | 1.000 [1.000, 1.000] | 1.784 | 582 | 0.642 | 0.604 |
| development | all-participant sensitivity | U3 width-based abstention | dropped_by_gate (Spearman -0.0697; threshold 0.20) | NA | NA |  |  |  |  |  |  |  |

### Interval systems on the test partition (post hoc)

- U2 and U3 were dropped on development and are not applied to the test partition.

| partition | population | system | role | n_pairs | n_participants | coverage_visit (95% CI) | coverage_participant_weighted (95% CI) | median_participant_coverage (95% CI) | median_width_log10 | median_width_ug_per_g | spanning_50_and_250_visit | spanning_50_and_250_pw |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| test (post hoc) | primary IBD | U0 (reported) | reported method | 55 | 13 | 0.964 [0.909, 1.000] | 0.965 [0.912, 1.000] | 1.000 [1.000, 1.000] | 1.812 | 690 | 0.727 | 0.777 |
| test (post hoc) | primary IBD | U0 (Persistence reference) | reference | 55 | 13 | 0.982 [0.937, 1.000] | 0.981 [0.942, 1.000] | 1.000 [1.000, 1.000] | 1.872 | 736 | 0.727 | 0.777 |
| test (post hoc) | primary IBD | U3 width-based abstention | dropped_by_gate (Spearman -0.0895; threshold 0.20) | NA | NA |  |  |  |  |  |  |  |
| test (post hoc) | all-participant sensitivity | U0 (reported) | reported method | 74 | 18 | 0.973 [0.933, 1.000] | 0.975 [0.936, 1.000] | 1.000 [1.000, 1.000] | 1.643 | 396 | 0.541 | 0.558 |
| test (post hoc) | all-participant sensitivity | U0 (Persistence reference) | reference | 74 | 18 | 0.973 [0.933, 1.000] | 0.975 [0.936, 1.000] | 1.000 [1.000, 1.000] | 1.751 | 370 | 0.541 | 0.558 |
| test (post hoc) | all-participant sensitivity | U3 width-based abstention | dropped_by_gate (Spearman -0.0697; threshold 0.20) | NA | NA |  |  |  |  |  |  |  |

### Coverage by diagnosis and index-FC stratum (development)

- U0 final-model intervals by diagnosis and by index-FC stratum (ug/g).

| partition | population | n_pairs | n_participants | subgroup | coverage_visit | coverage_pw (95% CI) | mean_width_log10_pw | mean_width_ug_pw |
|---|---|---|---|---|---|---|---|---|
| development | primary IBD | 286 | 56 | overall | 0.944 | 0.927 [0.878, 0.966] | 1.847 | 1108 |
| development | primary IBD | 178 | 34 | diagnosis=CD | 0.983 | 0.984 [0.965, 1.000] | 1.846 | 1153 |
| development | primary IBD | 108 | 22 | diagnosis=UC | 0.880 | 0.839 [0.727, 0.928] | 1.849 | 1039 |
| development | primary IBD | 106 | 35 | index_fc_stratum=<50 | 0.934 | 0.914 [0.845, 0.971] | 1.842 | 216 |
| development | primary IBD | 119 | 37 | index_fc_stratum=50_to_<250 | 0.975 | 0.950 [0.883, 1.000] | 1.850 | 1251 |
| development | primary IBD | 61 | 25 | index_fc_stratum=>=250 | 0.902 | 0.853 [0.733, 0.953] | 1.850 | 2317 |
| development | all-participant sensitivity | 371 | 75 | overall | 0.916 | 0.906 [0.858, 0.946] | 1.679 | 743 |
| development | all-participant sensitivity | 178 | 34 | diagnosis=CD | 0.949 | 0.950 [0.882, 0.991] | 1.682 | 925 |
| development | all-participant sensitivity | 108 | 22 | diagnosis=UC | 0.861 | 0.822 [0.712, 0.908] | 1.675 | 803 |
| development | all-participant sensitivity | 85 | 19 | diagnosis=nonIBD | 0.918 | 0.924 [0.867, 0.972] | 1.678 | 346 |
| development | all-participant sensitivity | 164 | 53 | index_fc_stratum=<50 | 0.933 | 0.914 [0.852, 0.964] | 1.681 | 167 |
| development | all-participant sensitivity | 144 | 48 | index_fc_stratum=50_to_<250 | 0.917 | 0.856 [0.759, 0.936] | 1.677 | 954 |
| development | all-participant sensitivity | 63 | 27 | index_fc_stratum=>=250 | 0.873 | 0.809 [0.679, 0.926] | 1.664 | 1777 |

### Coverage by diagnosis and index-FC stratum (test, post hoc)

- Small strata: intervals are descriptive.

| partition | population | n_pairs | n_participants | subgroup | coverage_visit | coverage_pw (95% CI) | mean_width_log10_pw | mean_width_ug_pw |
|---|---|---|---|---|---|---|---|---|
| test (post hoc) | primary IBD | 55 | 13 | overall | 0.964 | 0.965 [0.912, 1.000] | 1.812 | 1093 |
| test (post hoc) | primary IBD | 38 | 8 | diagnosis=CD | 1.000 | 1.000 [NA, NA] | 1.812 | 861 |
| test (post hoc) | primary IBD | 17 | 5 | diagnosis=UC | 0.882 | 0.910 [NA, NA] | 1.812 | 1465 |
| test (post hoc) | primary IBD | 19 | 6 | index_fc_stratum=<50 | 0.895 | 0.875 [NA, NA] | 1.812 | 225 |
| test (post hoc) | primary IBD | 29 | 9 | index_fc_stratum=50_to_<250 | 1.000 | 1.000 [NA, NA] | 1.812 | 1149 |
| test (post hoc) | primary IBD | 7 | 4 | index_fc_stratum=>=250 | 1.000 | 1.000 [NA, NA] | 1.812 | 2051 |
| test (post hoc) | all-participant sensitivity | 74 | 18 | overall | 0.973 | 0.975 [0.936, 1.000] | 1.643 | 668 |
| test (post hoc) | all-participant sensitivity | 38 | 8 | diagnosis=CD | 1.000 | 1.000 [NA, NA] | 1.643 | 689 |
| test (post hoc) | all-participant sensitivity | 17 | 5 | diagnosis=UC | 0.882 | 0.910 [NA, NA] | 1.643 | 1169 |
| test (post hoc) | all-participant sensitivity | 19 | 5 | diagnosis=nonIBD | 1.000 | 1.000 [NA, NA] | 1.643 | 133 |
| test (post hoc) | all-participant sensitivity | 37 | 11 | index_fc_stratum=<50 | 0.946 | 0.932 [0.818, 1.000] | 1.643 | 153 |
| test (post hoc) | all-participant sensitivity | 30 | 10 | index_fc_stratum=50_to_<250 | 1.000 | 1.000 [1.000, 1.000] | 1.643 | 881 |
| test (post hoc) | all-participant sensitivity | 7 | 4 | index_fc_stratum=>=250 | 1.000 | 1.000 [NA, NA] | 1.643 | 1630 |

### RQ3b Brier score (development)

- RQ3b: Brier score of the Platt-calibrated P(FC >= 250 ug/g).

| partition | population | n_pairs | model | stratum | n_events | brier (95% CI) | brier_constant_prevalence |
|---|---|---|---|---|---|---|---|
| development | primary IBD | 225 | LAD_AR1_horizon | index FC < 250 | 23 | 0.092 [0.062, 0.126] | 0.092 |
| development | primary IBD | 286 | LAD_AR1_horizon | all pairs | 58 | 0.128 [0.092, 0.164] | 0.162 |
| development | primary IBD | 225 | Persistence | index FC < 250 | 23 | 0.090 [0.061, 0.125] | 0.092 |
| development | primary IBD | 286 | Persistence | all pairs | 58 | 0.124 [0.088, 0.160] | 0.162 |
| development | all-participant sensitivity | 308 | LAD_AR1_horizon | index FC < 250 | 26 | 0.076 [0.050, 0.103] | 0.077 |
| development | all-participant sensitivity | 371 | LAD_AR1_horizon | all pairs | 61 | 0.108 [0.078, 0.139] | 0.137 |
| development | all-participant sensitivity | 308 | Persistence | index FC < 250 | 26 | 0.074 [0.049, 0.102] | 0.077 |
| development | all-participant sensitivity | 371 | Persistence | all pairs | 61 | 0.103 [0.075, 0.133] | 0.137 |

### RQ3b Brier score (test, post hoc)

- Test CIs are not reported (fewer than 10 events: point metrics only).

| partition | population | n_pairs | model | stratum | n_events | brier (95% CI) | brier_constant_prevalence |
|---|---|---|---|---|---|---|---|
| test (post hoc) | primary IBD | 48 | LAD_AR1 | index FC < 250 | 3 | 0.049 [NA, NA] | 0.059 |
| test (post hoc) | primary IBD | 55 | LAD_AR1 | all pairs | 7 | 0.075 [NA, NA] | 0.111 |
| test (post hoc) | primary IBD | 48 | LAD_AR1_horizon | index FC < 250 | 3 | 0.047 [NA, NA] | 0.059 |
| test (post hoc) | primary IBD | 55 | LAD_AR1_horizon | all pairs | 7 | 0.074 [NA, NA] | 0.111 |
| test (post hoc) | primary IBD | 48 | Persistence | index FC < 250 | 3 | 0.048 [NA, NA] | 0.059 |
| test (post hoc) | primary IBD | 55 | Persistence | all pairs | 7 | 0.073 [NA, NA] | 0.111 |
| test (post hoc) | all-participant sensitivity | 67 | LAD_AR1 | index FC < 250 | 3 | 0.035 [NA, NA] | 0.043 |
| test (post hoc) | all-participant sensitivity | 74 | LAD_AR1 | all pairs | 7 | 0.056 [NA, NA] | 0.086 |
| test (post hoc) | all-participant sensitivity | 67 | LAD_AR1_horizon | index FC < 250 | 3 | 0.033 [NA, NA] | 0.043 |
| test (post hoc) | all-participant sensitivity | 74 | LAD_AR1_horizon | all pairs | 7 | 0.055 [NA, NA] | 0.086 |
| test (post hoc) | all-participant sensitivity | 67 | Persistence | index FC < 250 | 3 | 0.034 [NA, NA] | 0.043 |
| test (post hoc) | all-participant sensitivity | 74 | Persistence | all pairs | 7 | 0.054 [NA, NA] | 0.086 |

### RQ3c area under the risk-coverage curve (development)

- RQ3c: area under the risk-coverage curve (MAE on log10(FC+1)); U3 abstention was dropped by the gate.

| partition | population | u3_status | aurc_final (95% CI) | aurc_persistence (95% CI) | aurc_persistence_minus_final (95% CI) | observed_acceptance_range |
|---|---|---|---|---|---|---|
| development | primary IBD | dropped_by_gate | 0.1398 [0.0960, 0.1932] | 0.1440 [0.0986, 0.1996] | 0.0042 [-0.0003, 0.0094] | 0.458-1.000 |
| development | all-participant sensitivity | dropped_by_gate | 0.1481 [0.1087, 0.1940] | 0.1529 [0.1119, 0.2002] | 0.0048 [0.0003, 0.0096] | 0.434-1.000 |

### RQ3c area under the risk-coverage curve (test, post hoc)

| partition | population | aurc_final |
|---|---|---|
| test (post hoc) | primary IBD | not computed in the post hoc test run |
| test (post hoc) | all-participant sensitivity | not computed in the post hoc test run |

_Test-partition values are post hoc: the original frozen locked run failed before writing results; the valid test results come from the post hoc run (commit c8fa81c) with the fitted model artifacts byte-identical, except the C2 replication in Table 3, which comes from the later post hoc run 3 (test_v2/post_hoc/post_hoc/post_hoc/post_hoc/test_c2_replication.json). No test significance is claimed._
