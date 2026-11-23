# C2 RQ2a — literature notes for reported hits (Amendment 1 §5.5)

Prepared 2026-11-23 by the orchestrator, after the corrected RQ2a run (commit `39e8b7d`) and the robustness run (commit `f7fa860`). Development set only (56 IBD participants); test-set replication is Phase 6.

## Primary hits (BH-FDR < 0.05)

### `Ruminococcus bicirculans` (species family) — method-sensitive
- **Result:** within-participant β = −0.086 (95% CI −0.131 to −0.042) per within-participant SD of CLR abundance on `log10(FC+1)`; FDR 0.036 (316 visits, 56 participants). Lower abundance than a participant's own average goes with higher same-visit calprotectin.
- **Robustness label (frozen rule, decisions.md 2026-11-23):** method-sensitive. Same sign and unadjusted p < 0.05 in every zero-handling variant and in all 56 leave-one-participant-out drops, but FDR ≥ 0.05 with pseudocount 1e-5 (0.055), non-CLR log10 (0.069), and in 10 of 56 drops (max FDR 0.146); half-sample selection frequency 1/100. P-1 FC floor: still a hit (β −0.083 [−0.126, −0.041], FDR 0.031). 75-participant sensitivity: β −0.071, FDR 0.058 (not a hit). Sources: `robustness/c2_lme_lloq.csv`, `robustness/c2_lme_all75.csv`, `robustness/c2_robustness_summary.json`.
- **Biology (supporting context):** described as a new species of the dominant human colonic microbiota by Wegmann et al. (2014); its genome encodes enzymes for selected hemicelluloses, with growth on β-glucans and xyloglucan confirmed experimentally, while the cellulose- and xylan-degrading machinery of related ruminococci is absent. LPSN now lists the name as not validly published and a synonym of *Hominimerdicola aceti* (Hitch et al., 2022). A dietary-fibre-degrading commensal falling during inflammation is consistent with the general depletion of fibre-fermenting Firmicutes in active IBD.
- **Disease literature (direct evidence):** no species-level report on *R. bicirculans* in IBD was found in this search. Valentino et al. (2024) analysed *Ruminococcus* species prevalence against disease in > 5,000 metagenomes, but its full text was not accessible (publisher 403) and its abstract does not name *R. bicirculans*; genus-level depletion of *Ruminococcus* in CD and UC is reported in reviews. Verdict: **plausible, not directly supported**; must not be described as a known IBD marker.
- **Wording rule:** "inflammation-associated marker", never "driver"; report as method-sensitive.

## Sources
- Wegmann U, Louis P, Goesmann A, Henrissat B, Duncan SH, Flint HJ. Complete genome of a new Firmicutes species belonging to the dominant human colonic microbiota ('*Ruminococcus bicirculans*') reveals two chromosomes and a selective capacity to utilize plant glucans. *Environ Microbiol* 2014;16(9):2879–2890. doi:10.1111/1462-2920.12217 — https://quadram.ac.uk/publications/complete-genome-of-a-new-firmicutes-species-belonging-to-the-dominant-human-colonic-microbiota-ruminococcus-bicirculans-reveals-two-chromosomes-and-a-selective-capacity-to-utilize-plan/
- LPSN entry — https://lpsn.dsmz.de/species/ruminococcus-bicirculans
- Valentino V, De Filippis F, Marotta R, Pasolli E, Ercolini D. Genomic features and prevalence of *Ruminococcus* species in humans are associated with age, lifestyle, and disease. *Cell Rep* 2024;43(12):115018. doi:10.1016/j.celrep.2024.115018 (abstract only; full text not accessed) — https://www.cell.com/cell-reports/fulltext/S2211-1247(24)01369-X
- Genus-level IBD review table — https://pmc.ncbi.nlm.nih.gov/articles/PMC10859715/table/ueg212485-tbl-0002

## Pathways and guilds
- No pathway or guild reached FDR < 0.05, so no literature notes are required. The 8 pathways at FDR < 0.10 (lowest FDR 0.062) are reported descriptively with their P-2 labels in `c2_lme_all.csv`.
