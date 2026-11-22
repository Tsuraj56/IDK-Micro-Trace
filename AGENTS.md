# MICRO-TRACE — Multi-Agent & AI Tool Instructions (`AGENTS.md`)

## Project Overview

**MICRO-TRACE** (*Microbiome-Informed Temporal and Reliable Analysis for Calprotectin Estimation*) is being re-analysed as a single-paper design covering **C1-C3** on the longitudinal **IBDMDB / HMP2** cohort (reframed 2026-11-22; `C4` dietary decision support is deferred and not part of this paper). The primary analysis is **IBD-only (CD + UC): 56 development / 13 test participants**; nonIBD is a sensitivity analysis. The test set is sealed and is opened once, after a recorded freeze (Phase 6).

> Working question / provisional title (finalized after Phase 6 test results): *Does the gut microbiome forecast intestinal inflammation beyond fecal calprotectin? A leak-free longitudinal evaluation of the IBDMDB/HMP2 cohort.*

- **C1**: Tests, with participant-grouped splits and arm-isolated features, whether stool metagenomics adds forecasting value beyond today's fecal calprotectin (FC), including a new-flare endpoint among participants not in active flare (index `FC < 250 µg/g`). Comparators: persistence, `LAD AR(1)`, `LAD AR(1)+horizon`; arms `M1`, `M1+seq`, `M1_traj`, `M2`-`M5`; four primary families (`ElasticNet`, `QuantileRegressor(0.5)`, `HGB-L2`, `HGB-L1`) chosen per arm by nested family selection. `MicroTrace-Attn` is a secondary comparison only (arms `M1_traj`, `M5`).
- **C2**: Within-participant microbial and pathway markers of inflammation using pure-Python REML mixed-effects models (`RQ2a`, within/between decomposition, BH-FDR) adjusted for study site, read depth, and clinical confounders, with leave-one-participant-out, half-sample subsampling, and non-CLR/pseudocount robustness checks. `RQ2b` identifies which bacteria carry inflammation-associated pathways via `HUMAnN3` species-stratified contributions; `RQ2c` is an exploratory GEE.
- **C3**: Participant-grouped out-of-fold cross-conformal intervals (not Barber CV+) with `1/m_p` participant weighting, targeting participant-weighted marginal 90% coverage across unseen participants and usefulness at the clinical cutoffs (50 and 250 µg/g). Variants `U0`, `U2` (locally weighted; dropped if the scale estimate does not rank error), and `U3` width-based abstention that withholds unreliable next-visit forecasts.

Source of truth for the reframe: `docs/MICRO_TRACE_Reframe_Plan.md`; the frozen scientific contract will be `docs/MICRO_TRACE_Protocol_Amendment_1.md` (Phase 1). Decisions: `ADR-016` and tracker rows `D-016`-`D-022`. Everything below the overview predating the reframe is v1 context and is superseded where it conflicts with the plan.

---

## Project Memory System

This project maintains institutional knowledge in `docs/project_notes/` for consistency across sessions and across AI coding tools (Antigravity, Claude Code, Cursor, Gemini CLI, etc.).

### Memory Files

- **[docs/project_notes/bugs.md](docs/project_notes/bugs.md)** — Bug log with dates, root causes, solutions, and prevention notes.
- **[docs/project_notes/decisions.md](docs/project_notes/decisions.md)** — Architectural Decision Records (`ADR-001` to `ADR-016`) with context and trade-offs.
- **[docs/project_notes/key_facts.md](docs/project_notes/key_facts.md)** — Verified HMP2 cohort constants, local/Colab paths, join rules, and split/benchmark definitions.
- **[docs/project_notes/issues.md](docs/project_notes/issues.md)** — Work log tracking v1 `P0`–`P3` (superseded by the reframe) and reframe v2 Phases 0–9 per `docs/MICRO_TRACE_Reframe_Plan.md` §8.

### Companion Tracking & Protocol Files

- **[MICRO_TRACE_Project_Tracker.md](MICRO_TRACE_Project_Tracker.md)** (and `.xlsx`) — Master execution checklist (`P0-01` to `P5-04`), Dataset Audit gates (`G1`–`G8`), Experiment Registry (`C1-E1` to `EXT-E1`), and Decision Log (`D-001` to `D-022`).
- **[MICRO_TRACE_Research_PRD_and_Protocol.md](MICRO_TRACE_Research_PRD_and_Protocol.md)** (and `.docx`) — Full experimental specification (`Version 1.1`).

### Memory-Aware Protocols

**Before proposing architectural changes:**
- Check `docs/project_notes/decisions.md` for existing decisions (`ADR-001`–`ADR-016`).
- Verify the proposed approach doesn't conflict with past choices.
- If it does conflict, acknowledge the existing decision and explain why a change is warranted.

**When encountering errors or bugs:**
- Search `docs/project_notes/bugs.md` for similar issues.
- Apply known solutions if found.
- Document new bugs and solutions when resolved.

**When looking up project configuration or cohort numbers:**
- Check `docs/project_notes/key_facts.md` for verified HMP2 counts, paths, and split parameters.
- Prefer documented facts over assumptions.

**When completing work on phases/tasks:**
- Log completed work in `docs/project_notes/issues.md` and update `MICRO_TRACE_Project_Tracker.xlsx` / `MICRO_TRACE_Project_Tracker.md`.
