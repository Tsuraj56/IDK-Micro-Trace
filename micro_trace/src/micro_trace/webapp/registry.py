"""Frozen ML model registry and inference for the MICRO-TRACE backend.

Loads the 5 frozen ``primary_ibd`` models from ``micro_trace/reports/freeze/``
(``Persistence``, ``LAD_AR1``, ``LAD_AR1_horizon``, ``M1``, ``M2``) along with
their frozen Platt flare probability calibrators and ``U0`` conformal
quantiles. Development-trained artifacts only; no test partition data or raw
participant IDs are read.
"""

from __future__ import annotations

import json
import math
import sys
import threading
from functools import lru_cache
from pathlib import Path
from typing import Any, Mapping

import joblib
import numpy as np
import pandas as pd

from micro_trace.c1.run_c1_v2 import platt_apply, raw_probability
from micro_trace.webapp.simulator import u0_interval

ROOT = Path(__file__).resolve().parents[3]
if not (ROOT / "micro_trace").exists():
    ROOT = ROOT.parent

FREEZE_DIR = ROOT / "micro_trace" / "reports" / "freeze"
FREEZE_RECORD_PATH = FREEZE_DIR / "freeze_record.json"
PRIMARY_BLOCK = "primary_ibd"

LOG10_50 = float(np.log10(51.0))
LOG10_250 = float(np.log10(251.0))

CURRENT_FC_BOUNDS = (0.0, 4.0)          # log10(FC + 1); 4.0 ~ 10,000 ug/g
CURRENT_FC_UG_G_BOUNDS = (0.0, 9999.0)  # raw ELISA scale ug/g
ELAPSED_DAYS_BOUNDS = (1.0, 365.0)

CAVEAT = (
    "Associational research model fitted on IBD development data only. "
    "Research use only, not for clinical decisions."
)

_UNPICKLE_LOCK = threading.Lock()
_MISSING = object()


def _load_frozen_joblib(path: Path) -> Any:
    """Load a frozen joblib artifact pickled under ``__main__``."""
    from micro_trace.evaluation.freeze import FittedMember, ProbabilityArtifact, SigmaArtifact

    classes = {
        "FittedMember": FittedMember,
        "ProbabilityArtifact": ProbabilityArtifact,
        "SigmaArtifact": SigmaArtifact,
    }
    with _UNPICKLE_LOCK:
        main_mod = sys.modules["__main__"]
        prev = {name: getattr(main_mod, name, _MISSING) for name in classes}
        try:
            for name, cls in classes.items():
                setattr(main_mod, name, cls)
            return joblib.load(path)
        finally:
            for name, old in prev.items():
                if old is _MISSING:
                    if hasattr(main_mod, name):
                        delattr(main_mod, name)
                else:
                    setattr(main_mod, name, old)


@lru_cache(maxsize=2)
def _load_registry_cached(freeze_dir_str: str) -> dict[str, Any]:
    freeze_dir = Path(freeze_dir_str)
    record_path = freeze_dir / "freeze_record.json"
    if not record_path.is_file():
        raise FileNotFoundError(f"Freeze record not found: {record_path}")
    record = json.loads(record_path.read_text(encoding="utf-8"))
    block = record["blocks"][PRIMARY_BLOCK]

    suite_meta: list[dict[str, Any]] = []
    members: dict[str, Any] = {}
    for entry in block["suite"]:
        mid = entry["model_id"]
        suite_meta.append(entry)
        members[mid] = _load_frozen_joblib(freeze_dir / entry["artifact"]["path"])

    platt: dict[str, Any] = {}
    for mid, p_entry in block["platt"].items():
        platt[mid] = _load_frozen_joblib(freeze_dir / p_entry["artifact"]["path"])

    q_u0 = {
        "LAD_AR1_horizon": float(block["q_u0"]),
        "Persistence": float(block["q_u0_persistence"]),
    }
    return {
        "final_model_id": block["final_model"]["model_id"],
        "suite_meta": suite_meta,
        "members": members,
        "platt": platt,
        "q_u0": q_u0,
        "n_dev_participants": int(block["n_dev_participants"]),
        "n_dev_pairs": int(block["n_dev_pairs"]),
    }


def load_registry(freeze_dir: Path = FREEZE_DIR) -> dict[str, Any]:
    """Return the cached frozen model registry for ``primary_ibd``."""
    return _load_registry_cached(str(freeze_dir.resolve()))


def to_fc_ug_g(log10_val: float) -> float:
    """Convert ``log10(FC + 1)`` back to ``ug/g`` stool scale."""
    return float(max(0.0, 10.0 ** float(log10_val) - 1.0))


def _validate_finite_float(value: Any, name: str, bounds: tuple[float, float] | None = None) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a number, got {type(value).__name__}")
    v = float(value)
    if not math.isfinite(v):
        raise ValueError(f"{name} must be finite")
    if bounds is not None:
        lo, hi = bounds
        if not lo <= v <= hi:
            raise ValueError(f"{name}={v} is outside [{lo}, {hi}]")
    return v


def resolve_current_fc_log10(current_fc: float | None, current_fc_ug_g: float | None) -> float:
    """Validate and normalize index FC input to ``log10(FC + 1)``."""
    if current_fc is not None and current_fc_ug_g is not None:
        raise ValueError("Provide either current_fc (log10(FC+1)) or current_fc_ug_g (ug/g), not both")
    if current_fc is None and current_fc_ug_g is None:
        raise ValueError("One of current_fc or current_fc_ug_g is required")
    if current_fc is not None:
        return _validate_finite_float(current_fc, "current_fc", CURRENT_FC_BOUNDS)
    ug_g = _validate_finite_float(current_fc_ug_g, "current_fc_ug_g", CURRENT_FC_UG_G_BOUNDS)
    return float(np.log10(ug_g + 1.0))


def validate_elapsed_days(elapsed_days: float) -> float:
    """Validate ``elapsed_days`` within ``[1.0, 365.0]``."""
    return _validate_finite_float(elapsed_days, "elapsed_days", ELAPSED_DAYS_BOUNDS)


def list_models(freeze_dir: Path = FREEZE_DIR) -> list[dict[str, Any]]:
    """List all frozen ``primary_ibd`` models and their capabilities."""
    reg = load_registry(freeze_dir)
    final_id = reg["final_model_id"]
    out: list[dict[str, Any]] = []
    for entry in reg["suite_meta"]:
        mid = entry["model_id"]
        out.append({
            "modelId": mid,
            "kind": entry["kind"],
            "family": entry["family"],
            "roles": list(entry["roles"]),
            "isFinal": mid == final_id,
            "nFeatures": entry["n_features"],
            "nTrainingParticipants": entry["n_training_participants"],
            "hasU0Interval": mid in reg["q_u0"],
            "hasPlattProbabilities": mid in reg["platt"],
            "artifactSha256": entry["artifact"]["sha256"],
        })
    return out


def _arm_feature_defaults(member: Any) -> tuple[list[str], np.ndarray]:
    names = list(member.feature_pipeline.feature_names_)
    if isinstance(member.scaler, str) and member.scaler == "passthrough":
        defaults = np.zeros(len(names), dtype=np.float64)
    elif hasattr(member.scaler, "mean_"):
        defaults = np.asarray(member.scaler.mean_, dtype=np.float64).copy()
    else:
        defaults = np.zeros(len(names), dtype=np.float64)
    return names, defaults


def get_model_schema(model_id: str, freeze_dir: Path = FREEZE_DIR) -> dict[str, Any]:
    """Return metadata and input feature schema for ``model_id``."""
    reg = load_registry(freeze_dir)
    if model_id not in reg["members"]:
        raise KeyError(f"Unknown model {model_id!r}")
    entry = next(e for e in reg["suite_meta"] if e["model_id"] == model_id)
    member = reg["members"][model_id]
    features_schema: list[dict[str, Any]] = []
    if member.kind == "arm":
        names, defaults = _arm_feature_defaults(member)
        features_schema = [{"name": n, "defaultValue": float(d)} for n, d in zip(names, defaults)]
    return {
        "modelId": model_id,
        "kind": entry["kind"],
        "family": entry["family"],
        "roles": list(entry["roles"]),
        "isFinal": model_id == reg["final_model_id"],
        "nFeatures": entry["n_features"],
        "hasU0Interval": model_id in reg["q_u0"],
        "hasPlattProbabilities": model_id in reg["platt"],
        "inputs": {
            "current_fc": {"unit": "log10(FC+1)", "min": CURRENT_FC_BOUNDS[0], "max": CURRENT_FC_BOUNDS[1]},
            "current_fc_ug_g": {"unit": "ug/g", "min": CURRENT_FC_UG_G_BOUNDS[0], "max": CURRENT_FC_UG_G_BOUNDS[1]},
            "elapsed_days": {"unit": "days", "min": ELAPSED_DAYS_BOUNDS[0], "max": ELAPSED_DAYS_BOUNDS[1]},
        },
        "features": features_schema,
    }


def _build_interval(reg: dict[str, Any], model_id: str, y_hat: float) -> dict[str, Any]:
    if model_id not in reg["q_u0"]:
        return {
            "mode": "U0",
            "available": False,
            "reason": "U0 conformal quantile was calibrated for LAD_AR1_horizon and Persistence only.",
        }
    lo, hi = u0_interval(y_hat, reg["q_u0"][model_id])
    return {
        "mode": "U0",
        "available": True,
        "lo": lo,
        "hi": hi,
        "width": hi - lo,
        "loUgG": to_fc_ug_g(lo),
        "hiUgG": to_fc_ug_g(hi),
        "spans50and250": bool(lo <= LOG10_50 and hi >= LOG10_250),
    }


def _build_probabilities(reg: dict[str, Any], model_id: str, y_hat: float, y_index: float) -> dict[str, Any]:
    if model_id not in reg["platt"]:
        return {
            "available": False,
            "reason": "Platt flare probability calibrators were frozen for Persistence, LAD_AR1, and LAD_AR1_horizon only.",
        }
    pa = reg["platt"][model_id]
    yhat_arr = np.array([y_hat], dtype=np.float64)

    def _score(target: str, cutoff_val: float) -> dict[str, float]:
        p_raw = float(raw_probability(yhat_arr, np.array([cutoff_val], dtype=np.float64), pa.residuals, pa.weights)[0])
        coef, intercept = pa.platt[target]
        p_cal = float(platt_apply(np.array([p_raw], dtype=np.float64), float(coef), float(intercept))[0])
        return {"raw": p_raw, "calibrated": p_cal}

    return {
        "available": True,
        "fcGe250": _score("fc_ge_250", LOG10_250),
        "rise030": _score("rise_0.30", y_index + 0.30),
    }


def predict_model(
    model_id: str,
    *,
    current_fc: float | None = None,
    current_fc_ug_g: float | None = None,
    elapsed_days: float = 56.0,
    features: Mapping[str, Any] | None = None,
    freeze_dir: Path = FREEZE_DIR,
) -> dict[str, Any]:
    """Run inference for one frozen ``primary_ibd`` model."""
    reg = load_registry(freeze_dir)
    if model_id not in reg["members"]:
        raise KeyError(f"Unknown model {model_id!r}")

    y_index = resolve_current_fc_log10(current_fc, current_fc_ug_g)
    days = validate_elapsed_days(elapsed_days)
    member = reg["members"][model_id]
    feat_map = dict(features) if features else {}

    if member.kind == "baseline":
        if feat_map:
            raise ValueError(
                f"Baseline model {model_id!r} only accepts current_fc/current_fc_ug_g and elapsed_days; "
                f"got unexpected features: {sorted(feat_map)}"
            )
        df = pd.DataFrame({"index_log10_fc_same_day": [y_index], "elapsed_days": [days]})
        y_hat = float(member.predict(df)[0])
        feature_summary: dict[str, Any] | None = None
    elif member.kind == "arm":
        names, x = _arm_feature_defaults(member)
        name_to_idx = {n: i for i, n in enumerate(names)}
        unknown = sorted(set(feat_map) - set(name_to_idx))
        if unknown:
            raise ValueError(f"Unknown feature(s) for {model_id}: {unknown}")
        x[name_to_idx["index_log10_fc"]] = y_index
        x[name_to_idx["elapsed_days"]] = days
        for k, raw_val in feat_map.items():
            x[name_to_idx[k]] = _validate_finite_float(raw_val, f"features[{k!r}]")
        X_in = x.reshape(1, -1)
        if not (isinstance(member.scaler, str) and member.scaler == "passthrough"):
            X_in = member.scaler.transform(X_in)
        y_hat = float(y_index + member.model.predict(X_in)[0])
        supplied = sorted(set(feat_map) | {"index_log10_fc", "elapsed_days"})
        feature_summary = {
            "total": len(names),
            "supplied": supplied,
            "defaultedCount": len(names) - len(supplied),
        }
    else:
        raise ValueError(f"Unsupported model kind {member.kind!r}")

    return {
        "modelId": model_id,
        "kind": member.kind,
        "family": member.family,
        "prediction": {
            "yHat": y_hat,
            "fcUgG": to_fc_ug_g(y_hat),
            "deltaLog10": y_hat - y_index,
            "indexLog10": y_index,
            "indexFcUgG": to_fc_ug_g(y_index),
            "elapsedDays": days,
        },
        "interval": _build_interval(reg, model_id, y_hat),
        "probabilities": _build_probabilities(reg, model_id, y_hat, y_index),
        "features": feature_summary,
        "caveat": CAVEAT,
    }


def compare_models(
    *,
    current_fc: float | None = None,
    current_fc_ug_g: float | None = None,
    elapsed_days: float = 56.0,
    features: Mapping[str, Any] | None = None,
    freeze_dir: Path = FREEZE_DIR,
) -> dict[str, Any]:
    """Run all 5 frozen ``primary_ibd`` models on the same input."""
    reg = load_registry(freeze_dir)
    y_index = resolve_current_fc_log10(current_fc, current_fc_ug_g)
    days = validate_elapsed_days(elapsed_days)
    feat_map = dict(features) if features else {}

    arm_feature_sets: dict[str, set[str]] = {}
    all_arm_features: set[str] = set()
    for entry in reg["suite_meta"]:
        mid = entry["model_id"]
        m = reg["members"][mid]
        if m.kind == "arm":
            names = set(m.feature_pipeline.feature_names_)
            arm_feature_sets[mid] = names
            all_arm_features |= names

    unknown = sorted(set(feat_map) - all_arm_features)
    if unknown:
        raise ValueError(f"Unknown feature(s): {unknown}")
    clean_features = {
        k: _validate_finite_float(v, f"features[{k!r}]")
        for k, v in feat_map.items()
    }

    results: list[dict[str, Any]] = []
    for entry in reg["suite_meta"]:
        mid = entry["model_id"]
        if mid in arm_feature_sets:
            sub = {k: v for k, v in clean_features.items() if k in arm_feature_sets[mid]}
            results.append(predict_model(mid, current_fc=y_index, elapsed_days=days, features=sub, freeze_dir=freeze_dir))
        else:
            results.append(predict_model(mid, current_fc=y_index, elapsed_days=days, features=None, freeze_dir=freeze_dir))

    return {
        "inputs": {
            "indexLog10": y_index,
            "indexFcUgG": to_fc_ug_g(y_index),
            "elapsedDays": days,
        },
        "models": results,
        "caveat": CAVEAT,
    }
