"""Build the web simulator bundle and the static site data (IBD development partition only).

Run:  python -m micro_trace.webapp.export

Outputs
  micro_trace/reports/webapp/simulator_bundle.joblib   dev pairs (pseudonymised, relative days) + per-fold q_u0 (API)
  micro_trace/reports/webapp/export_audit.json          reproduction check against the committed C3 U0 intervals
  web/public/data/site_data.json                        static data for every 3D scene (+ offline fallback)

Privacy contract (plan Phase 8): the 56 IBD development participants are pseudonymised P01-P56 by sorted original
id; only relative days (day 0 = the participant's first index visit) are written, never calendar dates or raw ids.
The sealed test partition is represented by 13 count-only stubs ``{dx, partition: "test"}`` taken from the split
audit (participant-level diagnosis and partition only); no test id, outcome, feature or pair value is read.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

import joblib
import numpy as np
import pandas as pd

from micro_trace.c1.run_c1_v2 import load_dev_pairs
from micro_trace.c3.conformal import final_model_from_json
from micro_trace.loading import safe_json_dumps
from micro_trace.webapp.simulator import SLIDER_SCHEMA, predict_final, u0_interval

ALPHA = 0.10
POPULATION = "ibd"
# board models in the order they are described; the front end sorts by error
BOARD_MODELS = ("B0", "Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1__nested", "M2__nested", "M3__nested", "M4__nested")
TEST_DX = ("CD", "UC")


def project_root() -> Path:
    root = Path(__file__).resolve().parents[3]
    return root.parent if not (root / "micro_trace").exists() else root


def _r(v: float, nd: int = 4) -> float | None:
    v = float(v)
    return round(v, nd) if np.isfinite(v) else None


def pseudonymise(participant_ids: Sequence[str]) -> dict[str, str]:
    """P01, P02, ... by sorted original participant id (deterministic)."""
    uniq = sorted({str(p) for p in participant_ids})
    width = max(2, len(str(len(uniq))))
    return {pid: f"P{i + 1:0{width}d}" for i, pid in enumerate(uniq)}


def add_relative_days(df: pd.DataFrame) -> pd.DataFrame:
    """Add integer ``index_day``/``future_day`` (day 0 = the participant's first index visit); verify the gaps."""
    out = df.copy()
    idx = pd.to_datetime(out["index_date"], errors="raise")
    fut = pd.to_datetime(out["future_date"], errors="raise")
    day0 = idx.groupby(out["participant_id"]).transform("min")
    out["index_day"] = (idx - day0).dt.days.astype(int)
    out["future_day"] = (fut - day0).dt.days.astype(int)
    if not ((out["future_day"] - out["index_day"]) == out["elapsed_days"].astype(int)).all():
        raise ValueError("elapsed_days does not equal future_date - index_date for every pair")
    return out


def _read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _slider_schema(pairs: pd.DataFrame) -> dict[str, dict[str, Any]]:
    """Hard validation bounds plus the 2nd-98th percentile display range of the development data."""
    col = {"current_fc": "index_log10_fc", "elapsed_days": "elapsed_days"}
    out = {}
    for key, spec in SLIDER_SCHEMA.items():
        v = pairs[col[key]].to_numpy(dtype=float)
        out[key] = {**spec, "uiMin": _r(np.percentile(v, 2)), "uiMax": _r(np.percentile(v, 98)), "median": _r(np.median(v))}
    return out


def _c1_block(reports: Path, final: dict[str, Any]) -> dict[str, Any]:
    met = pd.read_csv(reports / "c1_v2" / "analysis" / "c1_metrics.csv")
    met = met[(met["source"] == "primary") & (met["population"] == POPULATION)].set_index("model_id")
    missing = [m for m in BOARD_MODELS if m not in met.index]
    if missing:
        raise ValueError(f"c1_metrics.csv lacks board models {missing}")
    models = {m: {"mae": _r(met.at[m, "mae"]), "lo": _r(met.at[m, "mae_ci_low"]), "hi": _r(met.at[m, "mae_ci_high"])}
              for m in BOARD_MODELS}
    con = pd.read_csv(reports / "c1_v2" / "analysis" / "c1_contrasts.csv")
    con = con[(con["set"] == "primary_ibd") & (con["tier"] == "confirmatory") & (~con["weighted_1_over_mp"].astype(bool))]
    if len(con) != 6:
        raise ValueError(f"Expected the six unweighted confirmatory contrasts of Table 2, found {len(con)}")
    contrasts = [{"contrast": r.contrast, "delta": _r(r.delta_mae), "lo": _r(r.ci_low), "hi": _r(r.ci_high),
                  "pHolm": _r(r.p_holm, 3), "win": bool(r.win)} for r in con.itertuples()]
    return {"finalModelId": final["model_id"], "fittedForm": final["fitted_form"], "nPairs": int(met.at["B0", "n_pairs"]),
            "models": models, "contrasts": contrasts}


def _c2_block(reports: Path) -> dict[str, Any]:
    c2 = reports / "c2_v2"
    lme = pd.read_csv(c2 / "c2_lme_all.csv")
    fam = {}
    for f, g in lme.groupby("family"):
        fam[f] = {"tested": int(len(g)), "hits05": int((g["fdr_bh"] < 0.05).sum()), "hits10": int((g["fdr_bh"] < 0.10).sum()),
                  "lowestFdr": _r(g["fdr_bh"].min(), 3)}
    rob = _read_json(c2 / "robustness" / "c2_robustness_summary.json")
    if len(rob["labels"]) != 1:
        raise ValueError("Expected exactly one primary RQ2a hit")
    lab = rob["labels"][0]
    row = lme[lme["feature"] == lab["feature"]].iloc[0]
    all75 = pd.read_csv(c2 / "robustness" / "c2_lme_all75.csv")
    a75 = all75[all75["feature"] == lab["feature"]].iloc[0]
    half = rob["halfsample"]["primary_hits"][0]
    name = str(lab["feature"]).split("s__")[-1].replace("_", " ")
    return {"families": fam, "marker": {
        "name": name, "label": lab["label"], "beta": _r(row["beta_within"], 3), "ciLo": _r(row["ci_low"], 3),
        "ciHi": _r(row["ci_high"], 3), "fdr": _r(row["fdr_bh"], 3),
        "failingChecks": [c for c in str(lab["failing_checks"]).split(";") if c],
        "looSupported": int(lab["loo_n_supported"]), "looDrops": int(lab["loo_n_drops"]), "looMaxFdr": _r(lab["loo_max_fdr"], 3),
        "halfSampleHits": int(half["n_selected"]), "halfSampleSplits": int(rob["halfsample"]["n_halves"]),
        "all75Fdr": _r(a75["fdr_bh"], 3), "all75Beta": _r(a75["beta_within"], 3)}}


def main() -> dict[str, Any]:
    root = project_root()
    reports = root / "micro_trace" / "reports"
    out_dir = reports / "webapp"
    out_dir.mkdir(parents=True, exist_ok=True)
    web_data = root / "web" / "public" / "data"
    web_data.mkdir(parents=True, exist_ok=True)

    final_path = reports / "c1_v2" / "final_model.json"
    final = _read_json(final_path)
    final_model = final_model_from_json(final_path)

    dev = load_dev_pairs(population=POPULATION)        # the only cohort reader: dev rows only, IBD (CD+UC)
    if len(dev) != 286 or dev["participant_id"].nunique() != 56 or set(dev["diagnosis"]) != set(TEST_DX):
        raise ValueError("Expected the 286-pair / 56-participant IBD development cohort")
    dev = add_relative_days(dev)
    pseudo = pseudonymise(dev["participant_id"])

    summary = _read_json(reports / "c3_v2" / "c3_summary.json")
    q_u0 = {int(r["fold"]): float(r["q_u0"]) for r in summary["fold_records"][POPULATION]}
    if sorted(q_u0) != [0, 1, 2, 3, 4]:
        raise ValueError("c3_summary.json must hold five outer folds")

    pairs = pd.DataFrame({
        "participant_id": dev["participant_id"].map(pseudo), "diagnosis": dev["diagnosis"], "cv_fold": dev["cv_fold"].astype(int),
        "index_day": dev["index_day"], "future_day": dev["future_day"], "elapsed_days": dev["elapsed_days"].astype(float),
        "index_fc_same_day": dev["index_fc_same_day"].astype(float), "future_fc": dev["future_fc"].astype(float),
        "index_log10_fc": dev["index_log10_fc_same_day"].astype(float),
        "future_log10_fc_plus_1": dev["future_log10_fc_plus_1"].astype(float),
    })

    # ---- baseline predictions + reproduction check against the committed C3 U0 intervals ----
    base = []
    for row in pairs.index:
        p = predict_final(final_model, pairs, int(row), {})
        lo, hi = u0_interval(p["y_hat"], q_u0[p["fold"]])
        base.append((p["y_hat"], lo, hi))
    base_arr = np.array(base)
    c3 = pd.read_csv(reports / "c3_v2" / "c3_oof_intervals.csv.gz")
    c3 = c3[(c3["system"] == "U0") & (c3["model"] == "final") & (c3["population"] == POPULATION)].set_index("pair_id")
    ref = c3.loc[dev["pair_id"]]
    audit = {
        "timestamp": datetime.now(timezone.utc).isoformat(), "final_model_id": final["model_id"], "population": POPULATION,
        "n_rows": int(len(base_arr)), "c3_rows": int(len(c3)),
        "max_abs_diff_y_hat": float(np.max(np.abs(base_arr[:, 0] - ref["y_hat"].to_numpy()))),
        "max_abs_diff_lower": float(np.max(np.abs(base_arr[:, 1] - ref["lower"].to_numpy()))),
        "max_abs_diff_upper": float(np.max(np.abs(base_arr[:, 2] - ref["upper"].to_numpy()))),
        "local_u0_coverage": float(np.mean((pairs["future_log10_fc_plus_1"].to_numpy() >= base_arr[:, 1])
                                           & (pairs["future_log10_fc_plus_1"].to_numpy() <= base_arr[:, 2]))),
        "test_partition_status": "not loaded (counts and diagnosis only, from the split audit)",
    }
    if max(audit["max_abs_diff_y_hat"], audit["max_abs_diff_lower"], audit["max_abs_diff_upper"]) > 1e-9:
        raise ValueError(f"Simulator does not reproduce the committed C3 U0 intervals: {audit}")
    print(safe_json_dumps(audit))

    schema = _slider_schema(pairs)
    joblib.dump({"final_model_id": final["model_id"], "alpha": ALPHA, "pairs": pairs, "q_u0": q_u0, "slider_schema": schema},
                out_dir / "simulator_bundle.joblib", compress=3)
    (out_dir / "export_audit.json").write_text(safe_json_dumps(audit), encoding="utf-8")

    # ---- static site data ----
    split = pd.read_csv(reports / "c1" / "split_audit_80_20.csv")
    ibd_split = split[split["is_ibd"].astype(bool)]
    test_split = ibd_split[ibd_split["partition"] == "test"]
    if sorted(test_split["diagnosis"]) != ["CD"] * 8 + ["UC"] * 5:
        raise ValueError("Expected 8 CD + 5 UC IBD test participants in the split audit")

    participants, threads = [], []
    for pid, g in pairs.groupby("participant_id", sort=True):
        g = g.sort_values("index_day")
        visits = [{"pairIndex": int(i), "indexDay": int(r.index_day), "futureDay": int(r.future_day),
                   "elapsedDays": int(r.elapsed_days), "indexFc": _r(r.index_fc_same_day, 2), "futureFc": _r(r.future_fc, 2),
                   "features": {"current_fc": _r(r.index_log10_fc), "elapsed_days": _r(r.elapsed_days)},
                   "baseline": {"yHat": _r(base_arr[i, 0]), "lo": _r(base_arr[i, 1]), "hi": _r(base_arr[i, 2])}}
                  for i, r in g.iterrows()]
        participants.append({"id": pid, "dx": g["diagnosis"].iloc[0], "visits": visits})
        threads.append({"dx": g["diagnosis"].iloc[0], "partition": "dev", "id": pid,
                        "logFc": [_r(v, 3) for v in g["index_log10_fc"]] + [_r(g["future_log10_fc_plus_1"].iloc[-1], 3)]})
    for dx in sorted(test_split["diagnosis"]):
        threads.append({"dx": dx, "partition": "test"})    # locked: no id, no values

    metrics = _read_json(reports / "c3_v2" / "c3_metrics.json")[POPULATION]["systems"]["U0|final"]
    calib = _read_json(reports / "c3_v2" / "c3_dev_calibration.json")["primary_ibd"]
    c3_rows = [{"dx": pairs.at[i, "diagnosis"], "y": _r(pairs.at[i, "future_log10_fc_plus_1"], 3), "yHat": _r(base_arr[i, 0], 3),
                "u0Lo": _r(base_arr[i, 1], 3), "u0Hi": _r(base_arr[i, 2], 3), "u2Lo": None, "u2Hi": None, "rej": None,
                "indexFc": _r(pairs.at[i, "index_fc_same_day"], 1)} for i in pairs.index]
    el = pairs["elapsed_days"]
    counts = {
        "devParticipants": int(pairs["participant_id"].nunique()), "devPairs": int(len(pairs)),
        "devCd": int(pairs.groupby("participant_id")["diagnosis"].first().eq("CD").sum()),
        "devUc": int(pairs.groupby("participant_id")["diagnosis"].first().eq("UC").sum()),
        "testParticipants": int(len(test_split)), "testCd": int((test_split["diagnosis"] == "CD").sum()),
        "testUc": int((test_split["diagnosis"] == "UC").sum()),
        "testPairs": int(test_split["n_consecutive_0d_pairs"].sum()), "folds": 5,
        "elapsedMedianDays": _r(el.median(), 1), "elapsedQ1Days": _r(el.quantile(0.25), 1), "elapsedQ3Days": _r(el.quantile(0.75), 1),
    }
    site = {
        "counts": counts,
        "cohort": {"threads": threads},
        "c1": _c1_block(reports, final),
        "c2": _c2_block(reports),
        "c3": {"conformalMode": "U0", "rows": c3_rows, "riskCoverage": [],
               "qU0Pooled": _r(calib["q_u0"]),
               "qU0ByFold": [_r(q_u0[k]) for k in sorted(q_u0)],
               "coverageVisit": _r(metrics["coverage_visit_level"]["value"], 3),
               "coverageVisitCi": [_r(metrics["coverage_visit_level"]["ci_low"], 3), _r(metrics["coverage_visit_level"]["ci_high"], 3)],
               "coverageParticipantWeighted": _r(metrics["coverage_participant_weighted"]["value"], 3),
               "coveragePwCi": [_r(metrics["coverage_participant_weighted"]["ci_low"], 3), _r(metrics["coverage_participant_weighted"]["ci_high"], 3)],
               "spanning50and250Visit": _r(metrics["share_spanning_50_and_250"]["visit"]["value"], 3),
               "medianWidthUgG": int(round(metrics["median_width_ug_per_g"])),
               "spearmanSigma": _r(calib["spearman_gate"]["spearman"], 3), "spearmanThreshold": calib["spearman_gate"]["threshold"]},
        "simulator": {"finalModelId": final["model_id"], "sliderSchema": schema, "participants": participants},
    }
    (web_data / "site_data.json").write_text(safe_json_dumps(site, indent=None, separators=(",", ":"), sort_keys=False),
                                             encoding="utf-8")
    print(f"wrote {web_data / 'site_data.json'} ({len(participants)} dev participants, "
          f"{sum(1 for t in threads if t['partition'] == 'test')} test stubs)")
    return audit


if __name__ == "__main__":
    main()
