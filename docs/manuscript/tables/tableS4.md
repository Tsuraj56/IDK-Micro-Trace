# Supplementary Table S4. C2 by group

### Same-visit models per group (pre-specified supplement; no FDR-based claim)

- Within-participant REML models (Section 2.4) fitted in each group.

| Group | Visits | Participants | Family | Tested | FDR < 0.05 | FDR < 0.10 |
| --- | --- | --- | --- | --- | --- | --- |
| CD | 197 | 34 | species | 117 | 0 | 1 |
| CD | 197 | 34 | pathway | 364 | 0 | 0 |
| CD | 197 | 34 | guild | 7 | 0 | 0 |
| UC | 121 | 22 | species | 122 | 0 | 0 |
| UC | 121 | 22 | pathway | 352 | 0 | 0 |
| UC | 121 | 22 | guild | 7 | 0 | 0 |
| nonIBD | 98 | 19 | species | 138 | 0 | 0 |
| nonIBD | 98 | 19 | pathway | 361 | 0 | 0 |
| nonIBD | 98 | 19 | guild | 7 | 0 | 2 |
| nonIBD without one influential participant | 91 | 18 | species | 135 | 0 | 0 |
| nonIBD without one influential participant | 91 | 18 | pathway | 359 | 0 | 0 |
| nonIBD without one influential participant | 91 | 18 | guild | 7 | 0 | 0 |

### CD/UC interaction in next-visit models (RQ2c; exploratory)

- All species with interaction FDR below 0.10 among 119.

| Species | Interaction, UC vs CD (95% CI) | FDR | CD slope | UC slope |
| --- | --- | --- | --- | --- |
| Fusicatenibacter saccharivorans | -0.196 [-0.279, -0.113] | 0.0004 | 0.065 | -0.132 |
| Barnesiella intestinihominis | 0.215 [0.117, 0.312] | 0.0009 | -0.166 | 0.049 |
| Bacteroides massiliensis | 0.161 [0.060, 0.263] | 0.0726 | -0.068 | 0.093 |

### Next-visit models per group (POST HOC, EXPLORATORY, development only)

- Features with no usable standard error stay in the correction with p = 1. Participants A and B are the two influential nonIBD participants named in the repository.

| Group | Participants | Family | Features | No usable SE | SE above 1 | Fallback covariance | FDR < 0.05 (t) | Lowest FDR (t) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD | 34 | species | 118 | 0 | 0 | 0 | 0 | 0.154 |
| CD | 34 | pathway | 364 | 0 | 0 | 0 | 0 | 0.998 |
| CD | 34 | guild | 7 | 0 | 0 | 0 | 0 | 0.963 |
| UC | 22 | species | 122 | 0 | 0 | 0 | 0 | 0.540 |
| UC | 22 | pathway | 355 | 0 | 0 | 0 | 0 | 0.781 |
| UC | 22 | guild | 7 | 0 | 0 | 0 | 0 | 0.839 |
| nonIBD | 19 | species | 138 | 1 | 1 | 3 | 0 | 0.982 |
| nonIBD | 19 | pathway | 359 | 4 | 3 | 4 | 0 | 1.000 |
| nonIBD | 19 | guild | 7 | 0 | 1 | 0 | 0 | 0.853 |
| nonIBD without participant A | 18 | species | 142 | 3 | 0 | 3 | 0 | 1.000 |
| nonIBD without participant A | 18 | pathway | 360 | 2 | 3 | 9 | 0 | 1.000 |
| nonIBD without participant A | 18 | guild | 7 | 0 | 0 | 1 | 0 | 0.907 |
| nonIBD without participant B | 18 | species | 140 | 0 | 1 | 7 | 0 | 0.966 |
| nonIBD without participant B | 18 | pathway | 359 | 5 | 4 | 5 | 0 | 1.000 |
| nonIBD without participant B | 18 | guild | 7 | 0 | 0 | 0 | 0 | 0.848 |

### Three species flagged in an earlier analysis of the same participants (POST HOC, EXPLORATORY)

- The earlier analysis is superseded; the same participants were used, so this is not independent evidence.

| Species | Group | Effect per SD on next-visit change | FDR, t reference (primary here) | FDR, normal reference |
| --- | --- | --- | --- | --- |
| Barnesiella intestinihominis | CD | -0.167 | 0.154 | 0.040 |
| Fusicatenibacter saccharivorans | CD | 0.056 | 0.918 | 0.677 |
| Dialister invisus | CD | 0.092 | 0.815 | 0.551 |
| Barnesiella intestinihominis | UC | 0.077 | 0.915 | 0.890 |
| Fusicatenibacter saccharivorans | UC | -0.167 | 0.540 | 0.100 |
| Dialister invisus | UC | -0.044 | 0.925 | 0.918 |
| Barnesiella intestinihominis | nonIBD | 0.014 | 0.986 | 0.984 |
| Fusicatenibacter saccharivorans | nonIBD | -0.032 | 0.982 | 0.979 |
| Dialister invisus | nonIBD | -0.004 | 1.000 | 1.000 |
