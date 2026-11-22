# MICRO-TRACE — Project Instructions & Memory System

## Project Overview

**MICRO-TRACE** (*Microbiome-Informed Temporal and Reliable Analysis for Calprotectin Estimation*) is being re-analysed as a single-paper design covering **C1-C3** on the longitudinal **IBDMDB / HMP2** cohort (reframed 2026-11-22; `C4` dietary decision support is deferred and not part of this paper). The primary analysis is **IBD-only (CD + UC): 56 development / 13 test participants**; nonIBD is a sensitivity analysis. The test set is sealed and is opened once, after a recorded freeze (Phase 6).

> Working question / provisional title (finalized after Phase 6 test results): *Does the gut microbiome forecast intestinal inflammation beyond fecal calprotectin? A leak-free longitudinal evaluation of the IBDMDB/HMP2 cohort.*

- **C1**: Tests, with participant-grouped splits and arm-isolated features, whether stool metagenomics adds forecasting value beyond today's fecal calprotectin (FC), including a new-flare endpoint among participants not in active flare (index `FC < 250 µg/g`). Comparators: persistence, `LAD AR(1)`, `LAD AR(1)+horizon`; arms `M1`, `M1+seq`, `M1_traj`, `M2`-`M5`; four primary families (`ElasticNet`, `QuantileRegressor(0.5)`, `HGB-L2`, `HGB-L1`) chosen per arm by nested family selection. `MicroTrace-Attn` is a secondary comparison only (arms `M1_traj`, `M5`).
- **C2**: Within-participant microbial and pathway markers of inflammation using pure-Python REML mixed-effects models (`RQ2a`, within/between decomposition, BH-FDR) adjusted for study site, read depth, and clinical confounders, with leave-one-participant-out, half-sample subsampling, and non-CLR/pseudocount robustness checks. `RQ2b` identifies which bacteria carry inflammation-associated pathways via `HUMAnN3` species-stratified contributions; `RQ2c` is an exploratory GEE.
- **C3**: Participant-grouped out-of-fold cross-conformal intervals (not Barber CV+) with `1/m_p` participant weighting, targeting participant-weighted marginal 90% coverage across unseen participants and usefulness at the clinical cutoffs (50 and 250 µg/g). Variants `U0`, `U2` (locally weighted; dropped if the scale estimate does not rank error), and `U3` width-based abstention that withholds unreliable next-visit forecasts.

Source of truth for the reframe: `docs/MICRO_TRACE_Reframe_Plan.md`; the frozen scientific contract will be `docs/MICRO_TRACE_Protocol_Amendment_1.md` (Phase 1). Decisions: `ADR-016` and tracker rows `D-016`-`D-022`. Everything below the overview predating the reframe is v1 context and is superseded where it conflicts with the plan.

---

## Project Memory System

This project maintains institutional knowledge in `docs/project_notes/` for consistency across sessions and AI tools.

### Memory Files

- **[docs/project_notes/bugs.md](docs/project_notes/bugs.md)** — Bug log with dates, root causes, solutions, and prevention notes (including HMP2 join rules and replicate handling).
- **[docs/project_notes/decisions.md](docs/project_notes/decisions.md)** — Architectural Decision Records (`ADR-001` to `ADR-016`) with context and trade-offs.
- **[docs/project_notes/key_facts.md](docs/project_notes/key_facts.md)** — Verified HMP2 cohort numbers, file paths (local & Google Drive/Colab), outcome semantics, and frozen 80/20 participant split & benchmark constants.
- **[docs/project_notes/issues.md](docs/project_notes/issues.md)** — Phase-by-phase work log (v1 `P0`–`P3`, superseded by the reframe; reframe v2 Phases 0–9 per `docs/MICRO_TRACE_Reframe_Plan.md` §8) linked to [MICRO_TRACE_Project_Tracker.md](MICRO_TRACE_Project_Tracker.md) and [MICRO_TRACE_Research_PRD_and_Protocol.md](MICRO_TRACE_Research_PRD_and_Protocol.md).

### Memory-Aware Protocols

**Before proposing architectural or protocol changes:**
- Check `docs/project_notes/decisions.md` for existing ADRs (`ADR-001` through `ADR-016`).
- Verify the proposed approach does not conflict with frozen protocol decisions in `MICRO_TRACE_Research_PRD_and_Protocol.md`.
- If a change is warranted, document the rationale and update both `docs/project_notes/decisions.md` and `MICRO_TRACE_Project_Tracker.xlsx` (`.md`).

**When encountering errors, join discrepancies, or bugs:**
- Search `docs/project_notes/bugs.md` for known HMP2 data pitfalls (e.g., `External ID` reuse across omics layers, `site_sub_coll` vs `week_num`, `_TR`/`_P` replicates).
- Document new bugs and solutions in `docs/project_notes/bugs.md` when resolved.

**When looking up dataset counts, paths, or configuration:**
- Check `docs/project_notes/key_facts.md` first rather than guessing paths or re-deriving cohort counts from scratch.

**When completing phase tasks (`P1`–`P5`):**
- Log completed work in `docs/project_notes/issues.md` and update task statuses in `MICRO_TRACE_Project_Tracker.xlsx` and `MICRO_TRACE_Project_Tracker.md`.

### Style Guidelines for Memory Files

- **Prefer bullet lists over wide tables** inside `docs/project_notes/` for simplicity and fast scanning.
- **Keep entries concise** and factual with exact verified metrics.
- **Always include dates (`YYYY-MM-DD`)** for temporal context.
