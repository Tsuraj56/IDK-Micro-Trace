# Supplementary Table S1. Final model, error strata, agreement, and software

### Final model equation

- y_next = intercept + sum(coefficient x term) on the log10(FC+1) scale; fitted on all development pairs.

| fit | training participants | intercept | y_index | log1p_elapsed_days | y_index_x_log1p_elapsed_days |
|---|---|---|---|---|---|
| primary_ibd | 56 | 1.0381 | 0.5634 | -0.2238 | 0.0887 |
| sensitivity_all | 75 | 0.9992 | 0.5898 | -0.2150 | 0.0812 |

### RQ1c error by stratum

- IBD development pairs, out of fold. Descriptive; no between-stratum test was pre-specified.

| variable | stratum | model | pairs | participants | MAE [95% CI] |
|---|---|---|---|---|---|
| age_group | age_ge_18 | LAD_AR1 | 163 | 30 | 0.2550 [0.2026, 0.3184] |
| age_group | age_ge_18 | LAD_AR1_horizon | 163 | 30 | 0.2488 [0.1973, 0.3113] |
| age_group | age_ge_18 | M1__nested | 163 | 30 | 0.2744 [0.2203, 0.3359] |
| age_group | age_ge_18 | M2__nested | 163 | 30 | 0.2576 [0.2024, 0.3224] |
| age_group | age_ge_18 | Persistence | 163 | 30 | 0.2589 [0.2029, 0.3239] |
| age_group | age_lt_18 | LAD_AR1 | 123 | 26 | 0.2702 [0.1916, 0.3610] |
| age_group | age_lt_18 | LAD_AR1_horizon | 123 | 26 | 0.2676 [0.1911, 0.3558] |
| age_group | age_lt_18 | M1__nested | 123 | 26 | 0.2755 [0.1955, 0.3673] |
| age_group | age_lt_18 | M2__nested | 123 | 26 | 0.2732 [0.1915, 0.3668] |
| age_group | age_lt_18 | Persistence | 123 | 26 | 0.2759 [0.1930, 0.3703] |
| cd_montreal | colonic_involving | LAD_AR1 | 108 | 22 | 0.2092 [0.1612, 0.2535] |
| cd_montreal | colonic_involving | LAD_AR1_horizon | 108 | 22 | 0.2031 [0.1542, 0.2499] |
| cd_montreal | colonic_involving | M1__nested | 108 | 22 | 0.2266 [0.1673, 0.2794] |
| cd_montreal | colonic_involving | M2__nested | 108 | 22 | 0.2096 [0.1581, 0.2559] |
| cd_montreal | colonic_involving | Persistence | 108 | 22 | 0.2128 [0.1619, 0.2603] |
| cd_montreal | ileal_only | LAD_AR1 | 45 | 8 | 0.2808 (CI withheld: <10 rule) |
| cd_montreal | ileal_only | LAD_AR1_horizon | 45 | 8 | 0.2761 (CI withheld: <10 rule) |
| cd_montreal | ileal_only | M1__nested | 45 | 8 | 0.3055 (CI withheld: <10 rule) |
| cd_montreal | ileal_only | M2__nested | 45 | 8 | 0.2778 (CI withheld: <10 rule) |
| cd_montreal | ileal_only | Persistence | 45 | 8 | 0.2810 (CI withheld: <10 rule) |
| cd_montreal | missing | LAD_AR1 | 25 | 4 | 0.2148 (CI withheld: <10 rule) |
| cd_montreal | missing | LAD_AR1_horizon | 25 | 4 | 0.2194 (CI withheld: <10 rule) |
| cd_montreal | missing | M1__nested | 25 | 4 | 0.2204 (CI withheld: <10 rule) |
| cd_montreal | missing | M2__nested | 25 | 4 | 0.2193 (CI withheld: <10 rule) |
| cd_montreal | missing | Persistence | 25 | 4 | 0.2198 (CI withheld: <10 rule) |
| diagnosis | CD | LAD_AR1 | 178 | 34 | 0.2281 [0.1749, 0.2919] |
| diagnosis | CD | LAD_AR1_horizon | 178 | 34 | 0.2239 [0.1710, 0.2866] |
| diagnosis | CD | M1__nested | 178 | 34 | 0.2457 [0.1904, 0.3089] |
| diagnosis | CD | M2__nested | 178 | 34 | 0.2282 [0.1738, 0.2924] |
| diagnosis | CD | Persistence | 178 | 34 | 0.2310 [0.1756, 0.2964] |
| diagnosis | UC | LAD_AR1 | 108 | 22 | 0.3167 [0.2393, 0.3978] |
| diagnosis | UC | LAD_AR1_horizon | 108 | 22 | 0.3113 [0.2378, 0.3904] |
| diagnosis | UC | M1__nested | 108 | 22 | 0.3229 [0.2441, 0.4038] |
| diagnosis | UC | M2__nested | 108 | 22 | 0.3237 [0.2414, 0.4098] |
| diagnosis | UC | Persistence | 108 | 22 | 0.3243 [0.2417, 0.4099] |
| horizon | h_36_70 | LAD_AR1 | 132 | 48 | 0.2966 [0.2338, 0.3610] |
| horizon | h_36_70 | LAD_AR1_horizon | 132 | 48 | 0.2959 [0.2339, 0.3610] |
| horizon | h_36_70 | M1__nested | 132 | 48 | 0.3020 [0.2414, 0.3637] |
| horizon | h_36_70 | M2__nested | 132 | 48 | 0.2985 [0.2338, 0.3650] |
| horizon | h_36_70 | Persistence | 132 | 48 | 0.3009 [0.2353, 0.3684] |
| horizon | h_gt_70 | LAD_AR1 | 51 | 42 | 0.2464 [0.1646, 0.3284] |
| horizon | h_gt_70 | LAD_AR1_horizon | 51 | 42 | 0.2450 [0.1584, 0.3294] |
| horizon | h_gt_70 | M1__nested | 51 | 42 | 0.2537 [0.1691, 0.3388] |
| horizon | h_gt_70 | M2__nested | 51 | 42 | 0.2427 [0.1569, 0.3285] |
| horizon | h_gt_70 | Persistence | 51 | 42 | 0.2433 [0.1588, 0.3278] |
| horizon | h_le_35 | LAD_AR1 | 103 | 32 | 0.2241 [0.1633, 0.2936] |
| horizon | h_le_35 | LAD_AR1_horizon | 103 | 32 | 0.2127 [0.1543, 0.2812] |
| horizon | h_le_35 | M1__nested | 103 | 32 | 0.2506 [0.1822, 0.3248] |
| horizon | h_le_35 | M2__nested | 103 | 32 | 0.2310 [0.1668, 0.3043] |
| horizon | h_le_35 | Persistence | 103 | 32 | 0.2331 [0.1687, 0.3074] |
| site | Cedars-Sinai | LAD_AR1 | 95 | 19 | 0.2780 [0.2080, 0.3526] |
| site | Cedars-Sinai | LAD_AR1_horizon | 95 | 19 | 0.2662 [0.2003, 0.3368] |
| site | Cedars-Sinai | M1__nested | 95 | 19 | 0.3016 [0.2260, 0.3764] |
| site | Cedars-Sinai | M2__nested | 95 | 19 | 0.2818 [0.2069, 0.3617] |
| site | Cedars-Sinai | Persistence | 95 | 19 | 0.2823 [0.2063, 0.3621] |
| site | Cincinnati | LAD_AR1 | 77 | 16 | 0.2201 [0.1384, 0.3045] |
| site | Cincinnati | LAD_AR1_horizon | 77 | 16 | 0.2181 [0.1379, 0.2994] |
| site | Cincinnati | M1__nested | 77 | 16 | 0.2223 [0.1415, 0.3046] |
| site | Cincinnati | M2__nested | 77 | 16 | 0.2192 [0.1346, 0.3057] |
| site | Cincinnati | Persistence | 77 | 16 | 0.2190 [0.1348, 0.3050] |
| site | Emory | LAD_AR1 | 18 | 3 | 0.4183 (CI withheld: <10 rule) |
| site | Emory | LAD_AR1_horizon | 18 | 3 | 0.4001 (CI withheld: <10 rule) |
| site | Emory | M1__nested | 18 | 3 | 0.4171 (CI withheld: <10 rule) |
| site | Emory | M2__nested | 18 | 3 | 0.4287 (CI withheld: <10 rule) |
| site | Emory | Persistence | 18 | 3 | 0.4366 (CI withheld: <10 rule) |
| site | MGH | LAD_AR1 | 68 | 11 | 0.2229 [0.1435, 0.3259] |
| site | MGH | LAD_AR1_horizon | 68 | 11 | 0.2245 [0.1403, 0.3344] |
| site | MGH | M1__nested | 68 | 11 | 0.2363 [0.1598, 0.3313] |
| site | MGH | M2__nested | 68 | 11 | 0.2237 [0.1437, 0.3267] |
| site | MGH | Persistence | 68 | 11 | 0.2263 [0.1440, 0.3313] |
| site | MGH Pediatrics | LAD_AR1 | 28 | 7 | 0.3128 (CI withheld: <10 rule) |
| site | MGH Pediatrics | LAD_AR1_horizon | 28 | 7 | 0.3186 (CI withheld: <10 rule) |
| site | MGH Pediatrics | M1__nested | 28 | 7 | 0.3307 (CI withheld: <10 rule) |
| site | MGH Pediatrics | M2__nested | 28 | 7 | 0.3217 (CI withheld: <10 rule) |
| site | MGH Pediatrics | Persistence | 28 | 7 | 0.3291 (CI withheld: <10 rule) |

### Agreement and calibration

- IBD development pairs, out of fold.

| model | 3-class agreement (50/250) | 4-class agreement (50/150/250) | median absolute error (ug/g) | OLS calibration slope | OLS calibration intercept |
|---|---|---|---|---|---|
| LAD_AR1 | 0.6713 | 0.6119 | 30.8 | 0.7416 | 0.4702 |
| LAD_AR1_horizon | 0.6713 | 0.6049 | 29.4 | 0.7596 | 0.4310 |
| M1__nested | 0.6748 | 0.6154 | 31.3 | 0.7190 | 0.5250 |
| M2__nested | 0.6923 | 0.6294 | 30.4 | 0.6984 | 0.5582 |
| Persistence | 0.6713 | 0.6049 | 32.2 | 0.6892 | 0.5642 |

### Intervals containing 150 ug/g

- IBD development pairs.

| interval | share containing 150 ug/g, visit | share containing 150 ug/g, participant_weighted |
|---|---|---|
| U0 final | 0.8497 [0.7806, 0.9158] | 0.8345 [0.7616, 0.9026] |
| U0 Persistence | 0.8392 [0.7670, 0.9058] | 0.8432 [0.7771, 0.9051] |

### Software versions (uv.lock)

| package | version |
|---|---|
| numpy | 2.5.4 |
| pandas | 3.1.1 |
| scipy | 1.18.1 |
| scikit-learn | 1.9.1 |
| statsmodels | 0.15.0 |
| joblib | 1.6.0 |
| matplotlib | 3.11.2 |
| torch | 2.6.0 |

_Development results only; no test value appears in this table._
