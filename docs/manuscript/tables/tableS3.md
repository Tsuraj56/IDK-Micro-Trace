# Supplementary Table S3. C1 by group and by model family

### Error by group, models trained on all 75 participants (pre-specified form; descriptive)

- Pooled out-of-fold MAE on log10(FC+1). No between-group test.

| Model trained on all 75 | CD | UC | nonIBD |
| --- | --- | --- | --- |
| Training mean (B0) | 0.4879 | 0.5460 | 0.4663 |
| Persistence | 0.2310 | 0.3243 | 0.2769 |
| LAD AR(1) | 0.2280 | 0.3181 | 0.2720 |
| LAD AR(1)+horizon | 0.2236 | 0.3134 | 0.2702 |
| OLS AR(1) | 0.2726 | 0.3439 | 0.2888 |
| OLS AR(1)+horizon | 0.2649 | 0.3469 | 0.2831 |
| M1 clinical | 0.2276 | 0.3182 | 0.2728 |
| M1+seq | 0.2278 | 0.3187 | 0.2731 |
| M1_traj clinical + history | 0.2312 | 0.3168 | 0.2595 |
| M2 taxonomy | 0.2281 | 0.3221 | 0.2741 |
| M3 pathways | 0.2284 | 0.3231 | 0.2751 |
| M4 taxonomy + pathways | 0.2284 | 0.3231 | 0.2751 |
| M5 both + history | 0.2282 | 0.3230 | 0.2749 |

### Microbiome arms with the model family held fixed (IBD development; descriptive, post hoc)

- Nested differences between arms include the family each arm selected; this view removes that component.

| Arm | Family fixed: QuantileRegressor(0.5) | Nested family selection |
| --- | --- | --- |
| M1 | 0.2622 | 0.2748 |
| M1+seq | 0.2631 | 0.2631 |
| M1_traj | 0.2613 | 0.2658 |
| M2 | 0.2643 | 0.2643 |
| M3 | 0.2643 | 0.2663 |
| M4 | 0.2645 | 0.2690 |
| M5 | 0.2644 | 0.2697 |

### Separate models per group (POST HOC, EXPLORATORY, development only)

- Participant-bootstrap intervals. The pooled model is the IBD model for CD and UC and the 75-participant model for nonIBD.

| Group | Model | MAE (95% CI) | Up/down accuracy, % | MAE of the pooled model on the same pairs |
| --- | --- | --- | --- | --- |
| CD | Training mean (B0) | 0.4841 [0.4323, 0.5392] | 56.2 | 0.4804 |
| CD | Persistence | 0.2310 [0.1756, 0.2964] | n/a | 0.2310 |
| CD | LAD AR(1) | 0.2275 [0.1744, 0.2909] | 60.1 | 0.2281 |
| CD | LAD AR(1)+horizon | 0.2254 [0.1733, 0.2883] | 62.4 | 0.2239 |
| CD | OLS AR(1) | 0.2540 [0.2133, 0.3069] | 58.4 | 0.2701 |
| CD | OLS AR(1)+horizon | 0.2481 [0.2067, 0.3009] | 60.7 | 0.2628 |
| CD | M1 clinical | 0.2296 [0.1753, 0.2943] | 58.4 | 0.2457 |
| CD | M1+seq | 0.2296 [0.1753, 0.2943] | 58.4 | 0.2288 |
| CD | M1_traj clinical + history | 0.2422 [0.1915, 0.3029] | 57.3 | 0.2336 |
| CD | M2 taxonomy | 0.2303 [0.1759, 0.2952] | 56.7 | 0.2282 |
| CD | M3 pathways | 0.2343 [0.1774, 0.3013] | 56.2 | 0.2316 |
| CD | M4 taxonomy + pathways | 0.2304 [0.1757, 0.2949] | 57.3 | 0.2374 |
| CD | M5 both + history | 0.2314 [0.1806, 0.2902] | 55.6 | 0.2376 |
| UC | Training mean (B0) | 0.5497 [0.5036, 0.5989] | 62.0 | 0.5401 |
| UC | Persistence | 0.3243 [0.2417, 0.4099] | n/a | 0.3243 |
| UC | LAD AR(1) | 0.3233 [0.2480, 0.4014] | 59.3 | 0.3167 |
| UC | LAD AR(1)+horizon | 0.3178 [0.2454, 0.3950] | 59.3 | 0.3113 |
| UC | OLS AR(1) | 0.3614 [0.3068, 0.4181] | 62.0 | 0.3411 |
| UC | OLS AR(1)+horizon | 0.3813 [0.3251, 0.4393] | 61.1 | 0.3438 |
| UC | M1 clinical | 0.3203 [0.2473, 0.3979] | 63.0 | 0.3229 |
| UC | M1+seq | 0.3447 [0.2715, 0.4182] | 58.3 | 0.3195 |
| UC | M1_traj clinical + history | 0.3319 [0.2581, 0.4080] | 63.0 | 0.3188 |
| UC | M2 taxonomy | 0.3326 [0.2665, 0.3999] | 56.5 | 0.3237 |
| UC | M3 pathways | 0.3390 [0.2611, 0.4182] | 47.2 | 0.3234 |
| UC | M4 taxonomy + pathways | 0.3340 [0.2598, 0.4117] | 53.7 | 0.3210 |
| UC | M5 both + history | 0.3242 [0.2496, 0.4024] | 58.3 | 0.3226 |
| nonIBD | Training mean (B0) | 0.3713 [0.2850, 0.4778] | 65.9 | 0.4663 |
| nonIBD | Persistence | 0.2769 [0.1966, 0.3618] | n/a | 0.2769 |
| nonIBD | LAD AR(1) | 0.3488 [0.2365, 0.4657] | 65.9 | 0.2720 |
| nonIBD | LAD AR(1)+horizon | 0.3942 [0.2337, 0.5854] | 65.9 | 0.2702 |
| nonIBD | OLS AR(1) | 0.3326 [0.2383, 0.4347] | 67.1 | 0.2888 |
| nonIBD | OLS AR(1)+horizon | 0.3912 [0.2546, 0.5649] | 63.5 | 0.2831 |
| nonIBD | M1 clinical | 0.3299 [0.2354, 0.4257] | 62.4 | 0.2728 |
| nonIBD | M1+seq | 0.3363 [0.2349, 0.4413] | 62.4 | 0.2731 |
| nonIBD | M1_traj clinical + history | 0.3173 [0.2245, 0.4136] | 64.7 | 0.2595 |
| nonIBD | M2 taxonomy | 0.3143 [0.2314, 0.3986] | 57.6 | 0.2741 |
| nonIBD | M3 pathways | 0.3246 [0.2337, 0.4156] | 56.5 | 0.2751 |
| nonIBD | M4 taxonomy + pathways | 0.3046 [0.2258, 0.3840] | 57.6 | 0.2751 |
| nonIBD | M5 both + history | 0.3136 [0.2293, 0.3971] | 58.8 | 0.2749 |

### Contrasts within group (POST HOC, EXPLORATORY, development only)

- MAE(reference) minus MAE(candidate); positive favours the candidate. Holm over the six contrasts of each group, for information only.

| Group | Contrast | Difference in MAE (95% CI) | p | Holm p within group |
| --- | --- | --- | --- | --- |
| CD | M2 vs M1 | -0.0007 [-0.0020, 0.0005] | 0.257 | 0.780 |
| CD | M3 vs M1 | -0.0047 [-0.0096, -0.0006] | 0.024 | 0.144 |
| CD | M4 vs M1 | -0.0008 [-0.0021, 0.0005] | 0.244 | 0.780 |
| CD | M5 vs M1_traj | 0.0108 [-0.0045, 0.0272] | 0.195 | 0.780 |
| CD | M1 vs LAD_AR1 | -0.0021 [-0.0048, 0.0007] | 0.154 | 0.770 |
| CD | M1 vs LAD_AR1_horizon | -0.0042 [-0.0141, 0.0050] | 0.419 | 0.780 |
| UC | M2 vs M1 | -0.0123 [-0.0400, 0.0116] | 0.372 | 1.000 |
| UC | M3 vs M1 | -0.0187 [-0.0385, -0.0007] | 0.045 | 0.270 |
| UC | M4 vs M1 | -0.0137 [-0.0306, 0.0026] | 0.102 | 0.510 |
| UC | M5 vs M1_traj | 0.0076 [-0.0091, 0.0277] | 0.440 | 1.000 |
| UC | M1 vs LAD_AR1 | 0.0029 [-0.0111, 0.0178] | 0.667 | 1.000 |
| UC | M1 vs LAD_AR1_horizon | -0.0025 [-0.0138, 0.0093] | 0.684 | 1.000 |
| nonIBD | M2 vs M1 | 0.0156 [-0.0250, 0.0647] | 0.525 | 1.000 |
| nonIBD | M3 vs M1 | 0.0053 [-0.0242, 0.0340] | 0.725 | 1.000 |
| nonIBD | M4 vs M1 | 0.0253 [-0.0243, 0.0943] | 0.441 | 1.000 |
| nonIBD | M5 vs M1_traj | 0.0037 [-0.0242, 0.0352] | 0.834 | 1.000 |
| nonIBD | M1 vs LAD_AR1 | 0.0189 [-0.0117, 0.0518] | 0.271 | 1.000 |
| nonIBD | M1 vs LAD_AR1_horizon | 0.0642 [-0.0255, 0.1778] | 0.204 | 1.000 |
