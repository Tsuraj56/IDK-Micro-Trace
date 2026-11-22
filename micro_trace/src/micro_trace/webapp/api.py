"""FastAPI backend for the MICRO-TRACE 3D site (development partition only).

Run:  python -m uvicorn micro_trace.webapp.api:app --port 8000
Requires ``python -m micro_trace.webapp.export`` to have produced the simulator bundle.
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import Any

import joblib
import numpy as np
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel, Field

from micro_trace.webapp.simulator import SLIDER_FEATURES, apply_overrides, driver_contributions, safety_gate

ROOT = Path(__file__).resolve().parents[3]
if not (ROOT / "micro_trace").exists():
    ROOT = ROOT.parent
BUNDLE_PATH = ROOT / "micro_trace" / "reports" / "webapp" / "simulator_bundle.joblib"

# Guild-level microbiome readings: plain-English names for the drivers panel.
FEATURE_LABELS = {
    "index_log10_fc": "Current calprotectin",
    "guild_scfa_butyrate_log": "SCFA butyrate guild (19 species)",
    "guild_pathobiont_log": "Pathobiont guild (53 species)",
    "guild_protective_vs_pathobiont_logratio": "Protective-to-pathobiont balance",
    "fguild_scfa_butanoate_log": "Butanoate fermentation pathways (21)",
    "fguild_sulfur_h2s_log": "Sulfur and H2S pathways (6)",
    "fguild_oxidative_stress_log": "Oxidative stress pathways (2)",
    "fguild_mucin_hexuronide_log": "Mucin degradation pathways (8)",
    "fguild_lps_enterobacterial_log": "LPS and enterobacterial pathways (5)",
    "elapsed_days": "Days until next visit",
}

app = FastAPI(title="MICRO-TRACE API", version="0.1.0")
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["GET", "POST"], allow_headers=["*"])


@lru_cache(maxsize=1)
def bundle() -> dict[str, Any]:
    if not BUNDLE_PATH.exists():
        raise RuntimeError(f"Simulator bundle missing: run `python -m micro_trace.webapp.export` ({BUNDLE_PATH})")
    return joblib.load(BUNDLE_PATH)


def _label(name: str) -> str:
    if name in FEATURE_LABELS:
        return FEATURE_LABELS[name]
    for base, lab in FEATURE_LABELS.items():
        if name.startswith(base + "_"):
            return f"{lab}: {name[len(base) + 1:]}"
    return name.replace("_", " ")


def _to_fc(v: float) -> float:
    return float(max(0.0, 10 ** v - 1.0))


class SimulateRequest(BaseModel):
    participant_id: str
    pair_index: int | None = Field(None, description="dev row index; defaults to the participant's latest visit")
    scfa_butyrate: float | None = None
    pathobiont: float | None = None
    butanoate_pathways: float | None = None
    current_fc: float | None = Field(None, description="log10(FC+1) at the index visit")


@app.get("/api/health")
def health() -> dict[str, Any]:
    b = bundle()
    return {"ok": True, "arm": b["arm"], "dev_pairs": int(len(b["pairs"])),
            "dev_participants": int(b["pairs"]["participant_id"].nunique()), "test_partition": "not loaded"}


@app.get("/api/participants")
def participants() -> list[dict[str, Any]]:
    p = bundle()["pairs"]
    g = p.groupby("participant_id").agg(dx=("diagnosis", "first"), n=("pair_id", "size")).reset_index()
    return [{"id": r.participant_id, "dx": r.dx, "nPairs": int(r.n)} for r in g.itertuples()]


@app.get("/api/participants/{pid}")
def participant(pid: str) -> dict[str, Any]:
    b = bundle()
    p = b["pairs"]
    rows = p[p["participant_id"] == pid].sort_values("index_date")
    if rows.empty:
        raise HTTPException(404, "Unknown development participant")
    idx = {n: i for i, n in enumerate(b["names"])}
    return {
        "id": pid, "dx": rows["diagnosis"].iloc[0],
        "visits": [{"pairIndex": int(i), "indexDate": r.index_date, "futureDate": r.future_date,
                    "indexFc": float(r.index_fc_same_day), "futureFc": float(r.future_fc),
                    "features": {s: float(b["X_dev"][i, idx[c]]) for s, c in SLIDER_FEATURES.items()}}
                   for i, r in rows.iterrows()],
    }


@app.get("/api/slider-ranges")
def slider_ranges() -> dict[str, Any]:
    return bundle()["slider_ranges"]


@app.post("/api/simulate")
def simulate(req: SimulateRequest) -> dict[str, Any]:
    b = bundle()
    p = b["pairs"]
    rows = p[p["participant_id"] == req.participant_id].sort_values("index_date")
    if rows.empty:
        raise HTTPException(404, "Unknown development participant")
    ridx = int(req.pair_index) if req.pair_index is not None else int(rows.index[-1])
    if ridx not in rows.index:
        raise HTTPException(400, "pair_index does not belong to this participant")

    names = b["names"]
    fold = int(p.at[ridx, "cv_fold"])
    fb = next(x for x in b["bundles"] if x.fold == fold)  # the fold model that never saw this participant
    overrides = {k: v for k, v in req.model_dump().items() if k in SLIDER_FEATURES and v is not None}
    x = apply_overrides(b["X_dev"][ridx], names, overrides)
    out = fb.predict(x)
    y_hat, lo, hi, width = (float(out[k][0]) for k in ("y_hat", "lo", "hi", "width"))
    gate = safety_gate(width, fb.taus, y_hat)
    drivers = driver_contributions(fb, x, names, top_k=6)
    for d in drivers:
        d["label"] = _label(d["feature"])

    return {
        "participantId": req.participant_id, "pairIndex": ridx, "fold": fold, "arm": b["arm"],
        "c1": {"yHat": y_hat, "fcUgG": _to_fc(y_hat), "indexLog": float(x[names.index("index_log10_fc")]),
               "observedFutureLog": float(p.at[ridx, "future_log10_fc_plus_1"]),
               "elapsedDays": int(p.at[ridx, "elapsed_days"])},
        "c2": {"drivers": drivers},
        "c3": {"lo": lo, "hi": hi, "width": width, "loUgG": _to_fc(lo), "hiUgG": _to_fc(hi),
               "sigma": float(out["sigma"][0]), "qU2": fb.q_u2, "gate": gate},
        "c4": {"status": "placeholder", "phase": "P4 (planned)",
               "note": "Evidence-constrained dietary decision support is not built yet. No recommendation is produced."},
        "caveat": "Associational model: sliders show model sensitivity, not cause and effect. Research demo, not medical advice.",
    }
