"""Cohort facts cited in the manuscript's Methods, written to `reports/c1/cohort_facts_v2.json`.

These counts were first established in the Phase 0 audit and quoted in Protocol Amendment 1 (sections 2.1 and
2.6). This module recomputes them from the cached visit store, the frozen split audit and the species cache so
that every manuscript number traces to an output file (Phase 7 reviewer finding, T-7.5).

Run:  python -m micro_trace.reporting.cohort_facts
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd

from micro_trace.c1.models import load_cached_visit_store
from micro_trace.loading import resolve_project_paths, safe_json_dump

FC_FLOOR_UG_G = 15.0


def compute_cohort_facts(visit_store: pd.DataFrame, split_audit: pd.DataFrame, mgx_sample_ids: pd.Index) -> dict[str, Any]:
    """Participant counts by diagnosis, MGX sample count, and non-test FC event counts (the test FC is not used
    for anything but the excluded-participant count)."""
    for col in ("participant_id", "diagnosis", "fc_value"):
        if col not in visit_store.columns:
            raise KeyError(f"visit store is missing {col!r}")
    store = visit_store.assign(participant_id=visit_store["participant_id"].astype(str))
    dx = store.groupby("participant_id")["diagnosis"].first()
    if dx.isna().any():
        raise ValueError("a participant has no diagnosis")
    test_ids = set(split_audit.loc[split_audit["partition"] == "test", "participant_id"].astype(str))
    non_test = store[~store["participant_id"].isin(test_ids)]
    fc = non_test[non_test["fc_value"].notna()]
    return {
        "participants": int(dx.size),
        "participants_by_diagnosis": {k: int(v) for k, v in dx.value_counts().sort_index().items()},
        "mgx_samples": int(len(mgx_sample_ids)),
        "non_test": {
            "participants": int(non_test["participant_id"].nunique()),
            "participants_with_fc": int(fc["participant_id"].nunique()),
            "fc_events": int(len(fc)),
            "fc_events_le_15_ug_g": int((fc["fc_value"] <= FC_FLOOR_UG_G).sum()),
            "fc_max_ug_g": float(fc["fc_value"].max()),
        },
        "test_participants_excluded": int(len(test_ids)),
    }


def main() -> None:
    paths = resolve_project_paths(None, strict=True)
    store = load_cached_visit_store(paths.processed_c1_dir)
    audit = pd.read_csv(paths.c1_reports_dir / "split_audit_80_20.csv", usecols=["participant_id", "partition"])
    mgx = pd.read_csv(Path(paths.processed_c1_dir) / "species_relab.csv.gz", index_col=0, usecols=[0]).index
    facts = compute_cohort_facts(store, audit, mgx)
    out = Path(paths.c1_reports_dir) / "cohort_facts_v2.json"
    safe_json_dump(facts, out, indent=2)
    print(out, facts)


if __name__ == "__main__":
    main()
