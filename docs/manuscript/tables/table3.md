# Table 3. C2: within-participant markers of inflammation

### RQ2a primary hits with robustness (development)

- Primary RQ2a hits: BH-FDR < 0.05; beta is per within-participant SD of CLR abundance on log10(FC+1). Labels follow the frozen robustness rule (robust or method-sensitive).

| partition | family | feature | beta_within (95% CI) | fdr_bh | robustness_label | failing_checks | loo_min_abs_beta | loo_max_fdr | loo_drops_supported | half_sample_frequency | P-1 floor | 75 participants |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| development | species | Ruminococcus bicirculans | -0.086 [-0.131, -0.042] | 0.035 | method_sensitive | pc_1e-5;log10;loo | 0.075 | 0.146 | 46/56 | 0.01 (1/100) | -0.083 [-0.126, -0.041], FDR 0.031, hit | -0.071 [-0.109, -0.033], FDR 0.058, not a hit |

### RQ2a by family: hits and lowest FDR (development)

| partition | family | n_tested | hits_fdr<0.05 | hits_fdr<0.10 | lowest_fdr | statement |
|---|---|---|---|---|---|---|
| development | guild | 7 | 0 | 0 | 0.182 | 0 hits (lowest FDR 0.182) |
| development | pathway | 361 | 0 | 8 | 0.062 | 0 hits (lowest FDR 0.062) |
| development | species | 118 | 1 | 1 | 0.035 | 1 hit(s) |

### RQ2b (development)

| partition | analysis | status | pathways_tested_in_rq2a |
|---|---|---|---|
| development | RQ2b species-stratified pathway contributions | not run (0 pathway hits) | 361 |

### RQ2c exploratory GEE (development)

- RQ2c is exploratory (status in input: exploratory).

| partition | family | hits_fdr<0.05 | hits_fdr<0.10 | analysis | n_features | permutation_r | permutation_p | B |
|---|---|---|---|---|---|---|---|---|
| development | guild | 0 | 0 | RQ2c GEE main | 7 |  |  |  |
| development | pathway | 0 | 0 | RQ2c GEE main | 361 |  |  |  |
| development | species | 0 | 0 | RQ2c GEE main | 119 |  |  |  |
| development | guild | 0 | 0 | RQ2c GEE interaction | 7 |  |  |  |
| development | pathway | 0 | 0 | RQ2c GEE interaction | 361 |  |  |  |
| development | species | 2 | 3 | RQ2c GEE interaction | 119 |  |  |  |
| development | all |  |  | RQ2c cross-subtype permutation | 487 | -0.206 | 0.303 | 2000 |

### Test replication of the RQ2a hits (post hoc)

- Test beta estimates only (run 3, within-participant estimator); no test-set inference or FDR at N = 13. Status values are read from the input; a status of pending would show no estimate.

| partition | status | item | n_test_participants | n_test_models_fitted | sign_concordant_hits | detail | beta_dev | beta_test | sign_concordant | pearson_r_beta | spearman_r_beta | sign_concordance |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| test (post hoc, run 3, within-participant estimator; beta only, no test inference) | available (estimate_only) | replication status | 13 | 486 | 1/1 testable of 1 | primary_ibd only; one-shot directional replication; no test-set FDR (N = 13) |  |  |  |  |  |  |
| test (post hoc, run 3, within-participant estimator; beta only, no test inference) | available (input status_test: estimate_only) | dev hit Ruminococcus bicirculans |  |  |  |  | -0.0863 | -0.0035 | yes |  |  |  |
| test (post hoc, run 3, within-participant estimator; beta only, no test inference) |  | all guild features (descriptive agreement) |  | 7/7 |  |  |  |  |  | 0.514 | 0.357 | 0.571 |
| test (post hoc, run 3, within-participant estimator; beta only, no test inference) |  | all pathway features (descriptive agreement) |  | 361/361 |  |  |  |  |  | 0.662 | 0.670 | 0.742 |
| test (post hoc, run 3, within-participant estimator; beta only, no test inference) |  | all species features (descriptive agreement) |  | 118/118 |  |  |  |  |  | 0.163 | 0.150 | 0.534 |

_Test-partition values are post hoc: the original frozen locked run failed before writing results; the valid test results come from the post hoc run (commit c8fa81c) with the fitted model artifacts byte-identical, except the C2 replication in Table 3, which comes from the later post hoc run 3 (test_v2/post_hoc/post_hoc/post_hoc/post_hoc/test_c2_replication.json). No test significance is claimed._
