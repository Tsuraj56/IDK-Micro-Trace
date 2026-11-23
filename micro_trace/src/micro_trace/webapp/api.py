"""FastAPI backend for the MICRO-TRACE 3D site (IBD development partition only, pseudonymised, relative days).

Run:  python -m uvicorn micro_trace.webapp.api:app --port 8000
Requires ``python -m micro_trace.webapp.export`` to have produced the simulator bundle.
Set ``MICRO_TRACE_CORS_ORIGINS`` (comma-separated) to change the allowed browser origins.
"""

from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path
from typing import Any, Sequence

import joblib
import numpy as np
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel, Field

from micro_trace.c3.conformal import final_model_from_json
from micro_trace.webapp.simulator import (
    DRIVERS_UNAVAILABLE,
    SLIDER_SCHEMA,
    predict_final,
    u0_interval,
    validate_overrides,
)

ROOT = Path(__file__).resolve().parents[3]
if not (ROOT / "micro_trace").exists():
    ROOT = ROOT.parent
BUNDLE_PATH = ROOT / "micro_trace" / "reports" / "webapp" / "simulator_bundle.joblib"
FINAL_MODEL_PATH = ROOT / "micro_trace" / "reports" / "c1_v2" / "final_model.json"

DEFAULT_CORS_ORIGINS = (
    "http://localhost:5173", "http://127.0.0.1:5173", "http://localhost:4173", "http://127.0.0.1:4173",
)
LOG10_50, LOG10_250 = float(np.log10(51.0)), float(np.log10(251.0))


def cors_origins(value: str | None) -> list[str]:
    """Allowed origins from ``MICRO_TRACE_CORS_ORIGINS``; the local dev/preview origins when it is unset or empty."""
    if value is None or not value.strip():
        return list(DEFAULT_CORS_ORIGINS)
    origins = [o.strip() for o in value.split(",") if o.strip()]
    if "*" in origins:
        raise ValueError("MICRO_TRACE_CORS_ORIGINS must list explicit origins; a wildcard is not allowed")
    return origins


@lru_cache(maxsize=1)
def bundle() -> dict[str, Any]:
    if not BUNDLE_PATH.exists():
        raise RuntimeError(f"Simulator bundle missing: run `python -m micro_trace.webapp.export` ({BUNDLE_PATH})")
    return joblib.load(BUNDLE_PATH)


@lru_cache(maxsize=1)
def final_model():
    return final_model_from_json(FINAL_MODEL_PATH)


def _to_fc(v: float) -> float:
    return float(max(0.0, 10 ** v - 1.0))


class SimulateRequest(BaseModel):
    participant_id: str
    pair_index: int | None = Field(None, description="dev row index; defaults to the participant's latest visit")
    overrides: dict[str, float] = Field(default_factory=dict, description="slider_schema key -> value, finite and in bounds")


def make_app(origins: Sequence[str]) -> FastAPI:
    app = FastAPI(title="MICRO-TRACE API", version="0.2.0")
    app.add_middleware(CORSMiddleware, allow_origins=list(origins), allow_methods=["GET", "POST"], allow_headers=["Content-Type"])

    def visits_of(pid: str):
        p = bundle()["pairs"]
        rows = p[p["participant_id"] == pid].sort_values("index_day")
        if rows.empty:
            raise HTTPException(404, "Unknown development participant")
        return p, rows

    @app.get("/api/health")
    def health() -> dict[str, Any]:
        b = bundle()
        return {"ok": True, "model": b["final_model_id"], "interval": "U0", "dev_pairs": int(len(b["pairs"])),
                "dev_participants": int(b["pairs"]["participant_id"].nunique()), "test_partition": "not loaded"}

    @app.get("/api/participants")
    def participants() -> list[dict[str, Any]]:
        g = bundle()["pairs"].groupby("participant_id").agg(dx=("diagnosis", "first"), n=("cv_fold", "size")).reset_index()
        return [{"id": r.participant_id, "dx": r.dx, "nPairs": int(r.n)} for r in g.itertuples()]

    @app.get("/api/participants/{pid}")
    def participant(pid: str) -> dict[str, Any]:
        _, rows = visits_of(pid)
        return {"id": pid, "dx": rows["diagnosis"].iloc[0],
                "visits": [{"pairIndex": int(i), "indexDay": int(r.index_day), "futureDay": int(r.future_day),
                            "elapsedDays": int(r.elapsed_days), "indexFc": float(r.index_fc_same_day),
                            "futureFc": float(r.future_fc),
                            "features": {"current_fc": float(r.index_log10_fc), "elapsed_days": float(r.elapsed_days)}}
                           for i, r in rows.iterrows()]}

    @app.get("/api/slider-schema")
    def slider_schema() -> dict[str, Any]:
        return bundle()["slider_schema"]

    @app.post("/api/simulate")
    def simulate(req: SimulateRequest) -> dict[str, Any]:
        try:
            overrides = validate_overrides(req.overrides, SLIDER_SCHEMA)
        except ValueError as exc:
            raise HTTPException(422, str(exc)) from exc
        b = bundle()
        p, rows = visits_of(req.participant_id)
        ridx = int(req.pair_index) if req.pair_index is not None else int(rows.index[-1])
        if ridx not in rows.index:
            raise HTTPException(400, "pair_index does not belong to this participant")
        out = predict_final(final_model(), p, ridx, overrides)
        lo, hi = u0_interval(out["y_hat"], float(b["q_u0"][out["fold"]]))
        return {
            "participantId": req.participant_id, "pairIndex": ridx, "model": b["final_model_id"],
            "c1": {"yHat": out["y_hat"], "fcUgG": _to_fc(out["y_hat"]), "indexLog": out["index_log10_fc"],
                   "observedFutureLog": float(p.at[ridx, "future_log10_fc_plus_1"]), "elapsedDays": int(round(out["elapsed_days"]))},
            "c2": dict(DRIVERS_UNAVAILABLE),
            "c3": {"mode": "U0", "lo": lo, "hi": hi, "width": hi - lo, "loUgG": _to_fc(lo), "hiUgG": _to_fc(hi),
                   "spans50and250": bool(lo <= LOG10_50 and hi >= LOG10_250)},
            "caveat": "Associational baseline: sliders show model sensitivity, not cause and effect. Research use only, not for clinical decisions.",
        }

    return app


app = make_app(cors_origins(os.environ.get("MICRO_TRACE_CORS_ORIGINS")))
