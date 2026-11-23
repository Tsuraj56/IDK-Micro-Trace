"""Build the web simulator bundle and the static site data (development partition only).

Run:  python -m micro_trace.webapp.export

Outputs
  micro_trace/reports/webapp/simulator_bundle.joblib   5 C3 fold bundles + dev feature rows (API)
  micro_trace/reports/webapp/export_audit.json          reproduction check against C3 OOF intervals
  web/public/data/site_data.json                        static data for every 3D scene (+ offline fallback)

The held-out test partition is only ever counted (participants per diagnosis); no test participant id,
value or feature row is written anywhere.
"""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd

from micro_trace.c1.features import C1FeaturePipeline
from micro_trace.loading import safe_json_dumps
from micro_trace.webapp.simulator import (
    ACCEPTANCE_GRID,
    SLIDER_FEATURES,
    driver_contributions,
    fit_fold_bundle,
    safety_gate,
)

ARM = "M_guild_delta"
ALPHA = 0.10
SEED = 42


def project_root() -> Path:
    root = Path(__file__).resolve().parents[3]
    return root.parent if not (root / "micro_trace").exists() else root


def _r(v: float, nd: int = 4) -> float | None:
    v = float(v)
    return round(v, nd) if np.isfinite(v) else None


def main() -> dict[str, Any]:
    root = project_root()
    reports = root / "micro_trace" / "reports"
    processed = root / "micro-trace-data" / "processed" / "c1"
    out_dir = reports / "webapp"
    out_dir.mkdir(parents=True, exist_ok=True)
    web_data = root / "web" / "public" / "data"
    web_data.mkdir(parents=True, exist_ok=True)

    consec = pd.read_csv(reports / "c1" / "c1_cohort_consecutive_0d.csv", low_memory=False)
    dev_df = consec[consec["partition"] == "dev"].copy().reset_index(drop=True)
    test_ids = set(consec.loc[consec["partition"] == "test", "participant_id"])
    assert not (set(dev_df["participant_id"]) & test_ids), "dev/test participant overlap"

    store_df = pd.read_csv(processed / "visit_trajectory_store.csv.gz", low_memory=False)
    omics = {
        "species_relab": pd.read_csv(processed / "species_relab.csv.gz", index_col=0),
        "genus_relab": pd.read_csv(processed / "genus_relab.csv.gz", index_col=0),
        "pathways_unstrat_relab": pd.read_csv(processed / "pathways_unstrat_relab.csv.gz", index_col=0),
    }

    bundles = []
    names: list[str] | None = None
    va_rows = []  # (dev row index, X row) in C3 OOF order
    for fold in sorted(int(f) for f in dev_df["cv_fold"].unique() if int(f) >= 0):
        tr = dev_df[dev_df["cv_fold"] != fold]
        va = dev_df[dev_df["cv_fold"] == fold]
        pipe = C1FeaturePipeline(arm=ARM, prevalence_threshold=0.10)
        pipe.fit(tr.reset_index(drop=True), store_df, omics)
        X_tr, n_tr = pipe.transform(tr.reset_index(drop=True), store_df, omics, standardize=False)
        X_va, _ = pipe.transform(va.reset_index(drop=True), store_df, omics, standardize=False)
        names = names or n_tr
        assert n_tr == names, "feature names differ across folds"
        b = fit_fold_bundle(fold, X_tr, tr["future_log10_fc_plus_1"].astype(float).values,
                            tr["participant_id"].values, alpha=ALPHA, seed=SEED)
        bundles.append(b)
        for k, ridx in enumerate(va.index):
            va_rows.append((int(ridx), X_va[k]))
        print(f"fold {fold}: n_tr={len(tr)} n_va={len(va)} q_u2={b.q_u2:.4f}")

    assert names is not None
    by_fold = {b.fold: b for b in bundles}

    # ---- reproduction check against the published C3 OOF intervals ----
    c3 = pd.read_csv(reports / "c3" / f"c3_oof_intervals_{ARM}.csv")
    preds = []
    for ridx, x in va_rows:
        p = by_fold[int(dev_df.at[ridx, "cv_fold"])].predict(x)
        preds.append((p["y_hat"][0], p["lo"][0], p["hi"][0]))
    preds = np.array(preds)
    audit = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "arm": ARM,
        "n_rows": int(len(preds)),
        "c3_rows": int(len(c3)),
        "max_abs_diff_y_pred": float(np.max(np.abs(preds[:, 0] - c3["y_pred_base"].values))),
        "max_abs_diff_u2_lo": float(np.max(np.abs(preds[:, 1] - c3["u2_lo"].values))),
        "max_abs_diff_u2_hi": float(np.max(np.abs(preds[:, 2] - c3["u2_hi"].values))),
        "local_u2_coverage": float(np.mean((c3["y_true"].values >= preds[:, 1]) & (c3["y_true"].values <= preds[:, 2]))),
        "published_u2_coverage": float(np.mean((c3["y_true"] >= c3["u2_lo"]) & (c3["y_true"] <= c3["u2_hi"]))),
        "note": ("ElasticNet point predictions reproduce C3 exactly. The RandomForest tree-spread term of sigma_hat "
                 "differs from the published Colab run (sklearn/platform tree construction), so U2 bounds differ "
                 "slightly; local OOF coverage is reported alongside the published value."),
        "sklearn_version": __import__("sklearn").__version__,
        "test_partition_status": "untouched_held_out (not loaded)",
    }
    print(safe_json_dumps(audit))

    # ---- dev feature rows for the API ----
    X_dev = np.zeros((len(dev_df), len(names)))
    for ridx, x in va_rows:
        X_dev[ridx] = x
    pair_cols = ["pair_id", "participant_id", "diagnosis", "cv_fold", "index_date", "future_date",
                 "elapsed_days", "index_fc_same_day", "future_fc", "future_log10_fc_plus_1"]
    pairs = dev_df[pair_cols].copy()
    idx = {n: i for i, n in enumerate(names)}
    slider_ranges = {}
    for slider, col in SLIDER_FEATURES.items():
        v = X_dev[:, idx[col]]
        slider_ranges[slider] = {"feature": col, "min": _r(np.percentile(v, 2)), "max": _r(np.percentile(v, 98)),
                                 "median": _r(np.median(v))}

    joblib.dump({"arm": ARM, "alpha": ALPHA, "names": names, "bundles": bundles, "pairs": pairs,
                 "X_dev": X_dev, "slider_ranges": slider_ranges}, out_dir / "simulator_bundle.joblib", compress=3)
    (out_dir / "export_audit.json").write_text(safe_json_dumps(audit), encoding="utf-8")

    # ---- static site data ----
    psum = pd.read_csv(reports / "feasibility" / "participant_summary.csv")
    split = pd.read_csv(reports / "c1" / "split_audit_80_20.csv")
    part_of = dict(zip(split["participant_id"], split["partition"]))
    dev_ids = set(dev_df["participant_id"])
    cohort_threads = []
    test_counts: dict[str, int] = {}
    for _, row in psum.iterrows():
        pid, dx = row["participant_id"], row["diagnosis"]
        part = part_of.get(pid, "none")
        if part == "test":
            test_counts[dx] = test_counts.get(dx, 0) + 1
            cohort_threads.append({"dx": dx, "partition": "test"})  # locked: no id, no values
            continue
        thread: dict[str, Any] = {"dx": dx, "partition": "dev" if pid in dev_ids else "none",
                                  "nStool": int(row["n_stool_collection_events"]),
                                  "nFc": int(row["n_fc_collection_events"])}
        if pid in dev_ids:
            g = dev_df[dev_df["participant_id"] == pid].sort_values("index_date")
            thread["id"] = pid
            thread["logFc"] = [_r(np.log10(v + 1), 3) for v in g["index_fc_same_day"]] + \
                              [_r(g["future_log10_fc_plus_1"].iloc[-1], 3)]
        cohort_threads.append(thread)

    participants = []
    for pid, g in dev_df.groupby("participant_id", sort=True):
        g = g.sort_values("index_date")
        visits = []
        for ridx, r in g.iterrows():
            b = by_fold[int(r["cv_fold"])]
            p = b.predict(X_dev[ridx])
            gate = safety_gate(float(p["width"][0]), b.taus, float(p["y_hat"][0]))
            visits.append({
                "pairIndex": int(ridx), "indexDate": str(r["index_date"]), "futureDate": str(r["future_date"]),
                "elapsedDays": int(r["elapsed_days"]), "indexFc": _r(r["index_fc_same_day"], 2),
                "futureFc": _r(r["future_fc"], 2),
                "features": {s: _r(X_dev[ridx, idx[c]]) for s, c in SLIDER_FEATURES.items()},
                "baseline": {"yHat": _r(p["y_hat"][0]), "lo": _r(p["lo"][0]), "hi": _r(p["hi"][0]),
                             "gate": gate["tier"],
                             "drivers": driver_contributions(b, X_dev[ridx], names, top_k=5)},
            })
        participants.append({"id": pid, "dx": g["diagnosis"].iloc[0], "visits": visits})

    # rej = the highest U3 acceptance target at which this forecast is withheld (0 = always accepted);
    # train-fold taus grow with the target, so a row withheld at 0.7 is also withheld at 0.6 and 0.5
    def _rej(r) -> float:
        withheld = [acc for acc in (0.9, 0.8, 0.7, 0.6, 0.5) if int(r[f"u3_accept_{int(acc * 100)}"]) == 0]
        return max(withheld) if withheld else 0.0

    c3_rows = [{"dx": r["diagnosis"], "y": _r(r["y_true"], 3), "yHat": _r(r["y_pred_base"], 3),
                "u1Lo": _r(r["u1_lo"], 3), "u1Hi": _r(r["u1_hi"], 3), "u2Lo": _r(r["u2_lo"], 3),
                "u2Hi": _r(r["u2_hi"], 3), "acc50": int(r["u3_accept_50"]), "rej": _rej(r), "fc": _r(r["future_fc"], 1)}
               for _, r in c3.iterrows()]
    risk = pd.read_csv(reports / "c3" / f"c3_risk_coverage_{ARM}.csv")
    guilds = pd.read_csv(reports / "c1" / "c1_guild_definitions.csv")
    guild_members = {r["guild_id"]: [m.strip() for m in str(r["matched_features"]).split(";") if m.strip()]
                     for _, r in guilds.iterrows()}

    site = {
        "generated": audit["timestamp"],
        "cohort": {"threads": cohort_threads, "testLockedByDx": test_counts},
        "c3": {"rows": c3_rows,
               "riskCoverage": [{"acceptance": _r(r["observed_acceptance"]), "mae": _r(r["mae"]),
                                 "coverage": _r(r["coverage"])} for _, r in risk.iterrows()]},
        "guilds": guild_members,
        "simulator": {"arm": ARM, "sliderRanges": slider_ranges, "participants": participants},
    }
    (web_data / "site_data.json").write_text(safe_json_dumps(site, indent=None, separators=(",", ":")), encoding="utf-8")
    print(f"wrote {web_data / 'site_data.json'} ({len(participants)} dev participants)")
    return audit


if __name__ == "__main__":
    main()
