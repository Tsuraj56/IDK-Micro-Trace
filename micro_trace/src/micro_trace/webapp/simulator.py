"""Live simulator for the frozen final C1 model (Phase 8, plan RD-5).

The final model is ``LAD_AR1_horizon`` (``reports/c1_v2/final_model.json``): next-visit log10(FC+1) from today's
log10(FC+1) and the days to the next visit, nothing else. It is rebuilt through the C3 adapter
(``micro_trace.c3.conformal.final_model_from_json``) so the simulator cannot drift from the evaluated model.
The interval is U0 (the reported C3 method): the point prediction plus/minus the outer-fold ``q_u0`` that was
calibrated on the other folds' participants. U2 and U3 were dropped by the Spearman gate and are not applied.

A dev pair is scored by the model fitted on the four folds that did not contain that participant, so with
unmodified inputs the output reproduces the committed out-of-fold C3 U0 intervals.
"""

from __future__ import annotations

import math
from typing import Any, Mapping

import numpy as np
import pandas as pd

from micro_trace.c3.conformal import BaseModel

# Hard validation bounds (plan Phase 8). ``current_fc`` is log10(FC+1); 4.0 is ~10,000 ug/g.
SLIDER_SCHEMA: dict[str, dict[str, Any]] = {
    "current_fc": {"label": "Today's calprotectin", "unit": "log10(FC+1)", "min": 0.0, "max": 4.0},
    "elapsed_days": {"label": "Days to next visit", "unit": "days", "min": 1.0, "max": 365.0},
}

DRIVERS_UNAVAILABLE = {
    "drivers": None,
    "available": False,
    "reason": "The final model is an autoregressive baseline on two inputs (today's calprotectin and the days to the next visit): it has no microbiome features to rank.",
}


def validate_overrides(overrides: Mapping[str, Any], schema: Mapping[str, Mapping[str, Any]]) -> dict[str, float]:
    """Return finite floats inside the schema bounds; unknown keys, non-numbers, NaN/inf, out-of-bounds raise."""
    clean: dict[str, float] = {}
    for key, value in overrides.items():
        if key not in schema:
            raise ValueError(f"Unknown override {key!r}; allowed: {sorted(schema)}")
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"Override {key!r} must be a number, got {type(value).__name__}")
        v = float(value)
        if not math.isfinite(v):
            raise ValueError(f"Override {key!r} must be finite")
        lo, hi = float(schema[key]["min"]), float(schema[key]["max"])
        if not lo <= v <= hi:
            raise ValueError(f"Override {key!r}={v} is outside [{lo}, {hi}]")
        clean[key] = v
    return clean


def predict_final(final_model: BaseModel, pairs: pd.DataFrame, row: int, overrides: Mapping[str, float]) -> dict[str, float]:
    """Point prediction for dev row ``row`` under the model fitted on the folds that exclude that row's fold.

    ``pairs`` holds ``index_log10_fc``, ``elapsed_days``, ``future_log10_fc_plus_1`` and ``cv_fold`` for every dev
    pair, in the dev-table order used by C3. The (possibly overridden) scoring row is appended to the bound
    arrays; its target is NaN and, because it is never in ``rows_fit``, never read.
    """
    if row not in pairs.index:
        raise KeyError(f"Unknown dev row {row}")
    y_index = float(overrides.get("current_fc", pairs.at[row, "index_log10_fc"]))
    days = float(overrides.get("elapsed_days", pairs.at[row, "elapsed_days"]))
    n = len(pairs)
    pred = final_model.bind(
        np.append(pairs["index_log10_fc"].to_numpy(dtype=float), y_index),
        np.append(pairs["elapsed_days"].to_numpy(dtype=float), days),
        np.append(pairs["future_log10_fc_plus_1"].to_numpy(dtype=float), np.nan),
    )
    fold = int(pairs.at[row, "cv_fold"])
    rows_fit = np.flatnonzero(pairs["cv_fold"].to_numpy() != fold)
    y_hat = float(pred(rows_fit, np.array([n]))[0])
    return {"y_hat": y_hat, "index_log10_fc": y_index, "elapsed_days": days, "fold": fold}


def u0_interval(y_hat: float, q_u0: float) -> tuple[float, float]:
    """U0 homoscedastic interval: y_hat +/- the fold's participant-weighted conformal quantile."""
    if not (math.isfinite(y_hat) and math.isfinite(q_u0) and q_u0 > 0):
        raise ValueError("U0 interval needs a finite prediction and a positive finite q_u0")
    return y_hat - q_u0, y_hat + q_u0
