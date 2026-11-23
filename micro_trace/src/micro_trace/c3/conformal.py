"""Phase P3 (C3) Uncertainty Calibration & Selective Abstention.

Implements:
  - U0: Homoscedastic participant-grouped OOF cross-conformal intervals (1/m_p-weighted quantile)
  - U1: Uncalibrated quantile regression (HistGradientBoosting 0.05 / 0.50 / 0.95), diagnostic only
  - U2: participant-grouped OOF cross-conformal with locally-weighted residuals
        r_i = |y_i - y_hat_i| / sigma_hat(x_i) (1/m_p-weighted quantile; cross-fitted Ridge scale model)
  - U3: Selective Abstention (Accept_i = 1 if width_i <= tau) with train-fold-only
        tau calibration and Risk-Coverage curves
  - Subgroup Calibration Audit across diagnosis, FC range, and forecast horizon
"""

from __future__ import annotations

import json
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet, QuantileRegressor, Ridge
from sklearn.metrics import mean_absolute_error, mean_squared_error
from sklearn.model_selection import GridSearchCV, GroupKFold, KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


def conformal_quantile(scores: np.ndarray, alpha: float = 0.10) -> float:
    """Finite-sample conformal quantile at level ceil((n + 1) * (1 - alpha)) / n."""
    s = np.asarray(scores, dtype=float)
    s = s[np.isfinite(s)]
    n = len(s)
    if n == 0:
        raise ValueError("Cannot compute conformal quantile on empty scores.")
    level = min(1.0, float(np.ceil((n + 1) * (1.0 - alpha)) / n))
    return float(np.quantile(s, level, method="higher"))


def participant_cluster_conformal_quantile(
    scores: np.ndarray,
    participant_ids: np.ndarray,
    alpha: float = 0.10,
) -> float:
    """Cluster-aware conformal quantile: 1/m_p weighted empirical distribution across participants."""
    s = np.asarray(scores, dtype=float)
    pids = np.asarray(participant_ids)
    valid = np.isfinite(s)
    s = s[valid]
    pids = pids[valid]
    if len(s) == 0:
        raise ValueError("Empty scores for cluster conformal quantile.")

    unique_pids, counts = np.unique(pids, return_counts=True)
    pid_to_weight = {pid: 1.0 / (len(unique_pids) * cnt) for pid, cnt in zip(unique_pids, counts)}
    weights = np.array([pid_to_weight[pid] for pid in pids], dtype=float)
    weights = weights / weights.sum()

    order = np.argsort(s)
    s_sorted = s[order]
    w_sorted = weights[order]
    cdf = np.cumsum(w_sorted)
    target = min(1.0, 1.0 - alpha + 1.0 / (len(unique_pids) + 1.0))
    idx = int(np.searchsorted(cdf, target - 1e-12, side="left"))  # float tolerance, as in the left quantile
    idx = min(idx, len(s_sorted) - 1)
    return float(s_sorted[idx])


def compute_interval_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
) -> dict[str, float]:
    """Compute empirical coverage, mean/median width, MAE, and RMSE."""
    y_t = np.asarray(y_true, dtype=float)
    y_p = np.asarray(y_pred, dtype=float)
    lo = np.asarray(lower, dtype=float)
    hi = np.asarray(upper, dtype=float)

    covered = (y_t >= lo) & (y_t <= hi)
    widths = np.maximum(0.0, hi - lo)
    return {
        "n": int(len(y_t)),
        "coverage": float(np.mean(covered)) if len(y_t) > 0 else np.nan,
        "mean_width": float(np.mean(widths)) if len(y_t) > 0 else np.nan,
        "median_width": float(np.median(widths)) if len(y_t) > 0 else np.nan,
        "width_std": float(np.std(widths)) if len(y_t) > 0 else np.nan,
        "mae": float(mean_absolute_error(y_t, y_p)) if len(y_t) > 0 else np.nan,
        "rmse": float(np.sqrt(mean_squared_error(y_t, y_p))) if len(y_t) > 0 else np.nan,
    }


def participant_weighted_left_quantile(
    values: np.ndarray,
    participant_ids: np.ndarray,
    level: float,
) -> float:
    """Left-continuous 1/m_p-weighted empirical quantile (no +1 conformal bump).

    Each participant gets total weight 1/G split equally over that participant's values; returns the
    smallest value whose cumulative weight reaches ``level`` (the largest value if none does).
    """
    v = np.asarray(values, dtype=float)
    pids = np.asarray(participant_ids)
    if len(v) == 0 or not np.all(np.isfinite(v)):
        raise ValueError("Weighted quantile needs a non-empty, finite value array.")
    unique_pids, inverse, counts = np.unique(pids, return_inverse=True, return_counts=True)
    weights = 1.0 / (len(unique_pids) * counts[inverse])
    order = np.argsort(v, kind="stable")
    cdf = np.cumsum(weights[order])
    cdf = cdf / cdf[-1]
    idx = int(np.searchsorted(cdf, level - 1e-12, side="left"))
    return float(v[order][min(idx, len(v) - 1)])


def _inner_cv(groups: np.ndarray):
    """Grouped CV for tuning: GroupKFold(min(3, n_unique)); KFold only when < 2 participants."""
    n_unique = len(np.unique(groups))
    if n_unique >= 2:
        return GroupKFold(n_splits=min(3, n_unique))
    if len(groups) < 2:
        raise ValueError("Need at least 2 training rows to tune a model.")
    return KFold(n_splits=min(3, len(groups)))


def _base_search(seed: int) -> GridSearchCV:
    """Default tabular base model: scaler inside the pipeline so it is refit in every inner split."""
    return GridSearchCV(
        Pipeline([("scaler", StandardScaler()), ("enet", ElasticNet(max_iter=5000, random_state=seed))]),
        param_grid={
            "enet__l1_ratio": [0.1, 0.5, 0.7, 0.9, 0.95, 1.0],
            "enet__alpha": np.logspace(-4, 0, 13),
        },
        scoring="neg_mean_squared_error",
        cv=None,  # set per call from the participant groups
    )


def _scale_search() -> GridSearchCV:
    """Residual-scale model (Amendment 1 section 6.2): standardised Ridge on log1p(|e|)."""
    return GridSearchCV(
        Pipeline([("scaler", StandardScaler()), ("ridge", Ridge())]),
        param_grid={"ridge__alpha": np.logspace(-2, 3, 12)},
        scoring="neg_mean_squared_error",
        cv=None,  # set per call from the participant groups
    )


def _fit_grouped(search: GridSearchCV, X: np.ndarray, y: np.ndarray, groups: np.ndarray) -> GridSearchCV:
    """Fit a cloned GridSearchCV with participant-grouped inner CV."""
    s = clone(search).set_params(cv=_inner_cv(groups))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=ConvergenceWarning)
        s.fit(X, y, groups=groups)
    return s


def _crossfit_partition(groups: np.ndarray, seed: int) -> np.ndarray:
    """Deterministic participant-shuffled 3-fold assignment (second partition, rng seed + 1)."""
    uniq = np.unique(groups)
    if len(uniq) < 2:
        raise ValueError("Cross-fitting needs at least 2 participants.")
    n_folds = min(3, len(uniq))
    shuffled = np.random.default_rng(seed + 1).permutation(uniq)
    pid_fold = {pid: i % n_folds for i, pid in enumerate(shuffled)}
    return np.array([pid_fold[g] for g in groups], dtype=int)


# ------------------------------------------------------------------------------
# Pluggable base point model (Amendment 1 section 6.1)
# ------------------------------------------------------------------------------

# predictor(rows_fit, rows_pred) -> level predictions for rows_pred, fitted on rows_fit ONLY.
BasePredictor = Callable[[np.ndarray, np.ndarray], np.ndarray]
# sigma_features(rows_fit, rows_pred) -> (X_fit, X_pred); any preprocessing is fitted on rows_fit ONLY.
SigmaFeatures = Callable[[np.ndarray, np.ndarray], tuple[np.ndarray, np.ndarray]]

SUPPORTED_FINAL_MODELS = ("LAD_AR1_horizon",)


@dataclass(frozen=True)
class BaseModel:
    """A base point model bound to data later: `bind(y_index, elapsed_days, y_next) -> BasePredictor`."""

    model_id: str
    requires_fit: bool
    bind: Callable[[np.ndarray, np.ndarray, np.ndarray], BasePredictor]


def _lad_horizon_bind(y_index: np.ndarray, elapsed_days: np.ndarray, y_next: np.ndarray) -> BasePredictor:
    yi = np.asarray(y_index, dtype=float)
    h = np.log1p(np.asarray(elapsed_days, dtype=float))
    X = np.column_stack([yi, h, yi * h])
    yn = np.asarray(y_next, dtype=float)

    def predict(rows_fit: np.ndarray, rows_pred: np.ndarray) -> np.ndarray:
        model = QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs")
        model.fit(X[rows_fit], yn[rows_fit])
        return np.asarray(model.predict(X[rows_pred]), dtype=float)

    return predict


def _persistence_bind(y_index: np.ndarray, elapsed_days: np.ndarray, y_next: np.ndarray) -> BasePredictor:
    yi = np.asarray(y_index, dtype=float)

    def predict(rows_fit: np.ndarray, rows_pred: np.ndarray) -> np.ndarray:  # nothing is fitted
        return yi[rows_pred].copy()

    return predict


def persistence_model() -> BaseModel:
    """Reference: y_hat = y_index (no fitting)."""
    return BaseModel("Persistence", False, _persistence_bind)


def final_model_from_json(path: str | Path) -> BaseModel:
    """Base model of the committed final C1 model (`final_model.json`); unsupported ids raise."""
    spec = json.loads(Path(path).read_text(encoding="utf-8"))
    if "model_id" not in spec:
        raise ValueError(f"{path}: no 'model_id' key")
    model_id = spec["model_id"]
    if model_id == "LAD_AR1_horizon":
        return BaseModel(model_id, True, _lad_horizon_bind)
    raise ValueError(f"Unsupported final model_id {model_id!r}; supported: {list(SUPPORTED_FINAL_MODELS)}")


@dataclass(frozen=True)
class FoldFit:
    """Everything fitted on one outer-training fold and scored on the outer-validation rows."""

    oof_tr_pred: np.ndarray  # inner GroupKFold OOF predictions on the training rows
    y_hat_va: np.ndarray
    sigma_tr: np.ndarray  # cross-fitted, floored
    sigma_va: np.ndarray  # floored
    sigma_va_raw: np.ndarray  # expm1(clip(pred)), before the floor
    sigma_floor: float


def fit_fold_base_and_sigma(
    rows_tr: np.ndarray,
    rows_va: np.ndarray,
    y: np.ndarray,
    groups: np.ndarray,
    base_predict: BasePredictor,
    sigma_features: SigmaFeatures,
    seed: int = 42,
) -> FoldFit:
    """Base point model + residual-scale model sigma_hat(x) strictly on the training rows.

    `y` and `groups` are universe-wide arrays indexed by row id; only `y[rows_tr]` is read (never `y[rows_va]`).
    Inner OOF residuals use GroupKFold(3) on the training participants, each inner model refitted by
    `base_predict(rows_inner_fit, rows_inner_cal)`. sigma_tr comes from a participant-shuffled 3-fold
    cross-fitted Ridge (second partition, rng seed + 1) whose features are refitted on each cross-fit
    training subset; sigma_va from the Ridge refit on all training residuals;
    sigma_floor = max(0.05, 5th percentile of the in-sample full-Ridge training predictions).
    """
    rows_tr = np.asarray(rows_tr, dtype=int)
    rows_va = np.asarray(rows_va, dtype=int)
    y = np.asarray(y, dtype=float)
    groups = np.asarray(groups)
    y_tr = y[rows_tr]
    p_tr = groups[rows_tr]
    if not np.all(np.isfinite(y_tr)):
        raise ValueError("Non-finite values in conformal inputs; impute upstream, not here.")
    if set(p_tr.tolist()) & set(groups[rows_va].tolist()):
        raise ValueError("Training and validation rows share participants.")
    n_unique = len(np.unique(p_tr))
    if n_unique < 2:
        raise ValueError("OOF residuals need at least 2 training participants.")

    y_hat_va = np.asarray(base_predict(rows_tr, rows_va), dtype=float)

    oof_tr_pred = np.full(len(rows_tr), np.nan)
    for in_tr, in_cal in GroupKFold(n_splits=min(3, n_unique)).split(np.zeros(len(rows_tr)), groups=p_tr):
        oof_tr_pred[in_cal] = base_predict(rows_tr[in_tr], rows_tr[in_cal])
    if not np.all(np.isfinite(oof_tr_pred)):
        raise ValueError("Inner OOF predictions are incomplete or non-finite")

    log_abs_res = np.log1p(np.abs(y_tr - oof_tr_pred))

    part = _crossfit_partition(p_tr, seed)
    pred_cf = np.full(len(rows_tr), np.nan)
    for k in np.unique(part):
        tr_idx = np.flatnonzero(part != k)
        ho_idx = np.flatnonzero(part == k)
        X_fit, X_ho = sigma_features(rows_tr[tr_idx], rows_tr[ho_idx])
        m_k = _fit_grouped(_scale_search(), X_fit, log_abs_res[tr_idx], p_tr[tr_idx])
        pred_cf[ho_idx] = m_k.predict(X_ho)

    X_fit, X_pred = sigma_features(rows_tr, np.concatenate([rows_tr, rows_va]))
    scale_full = _fit_grouped(_scale_search(), X_fit, log_abs_res, p_tr)
    pred_full = scale_full.predict(X_pred)
    sigma_in = np.expm1(np.clip(pred_full[: len(rows_tr)], 0.0, 10.0))
    sigma_floor = max(0.05, float(np.percentile(sigma_in, 5)))
    sigma_va_raw = np.expm1(np.clip(pred_full[len(rows_tr):], 0.0, 10.0))

    return FoldFit(
        oof_tr_pred=oof_tr_pred,
        y_hat_va=y_hat_va,
        sigma_tr=np.maximum(np.expm1(np.clip(pred_cf, 0.0, 10.0)), sigma_floor),
        sigma_va=np.maximum(sigma_va_raw, sigma_floor),
        sigma_va_raw=sigma_va_raw,
        sigma_floor=sigma_floor,
    )


def _fit_base_point_and_sigma(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    p_tr: np.ndarray,
    X_va: np.ndarray,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Default tabular base (ElasticNet grid search) + residual-scale model on matrices.

    Returns (oof_tr_pred, y_hat_va, sigma_tr, sigma_va); see `fit_fold_base_and_sigma`.
    Every scaler lives inside a Pipeline so it is fit on the inner-training part only.
    """
    X_tr = np.asarray(X_tr, dtype=float)
    X_va = np.asarray(X_va, dtype=float)
    y_tr = np.asarray(y_tr, dtype=float)
    p_tr = np.asarray(p_tr)
    if not (np.all(np.isfinite(X_tr)) and np.all(np.isfinite(X_va)) and np.all(np.isfinite(y_tr))):
        raise ValueError("Non-finite values in conformal inputs; impute upstream, not here.")

    n_tr = len(y_tr)
    X_all = np.vstack([X_tr, X_va])
    y_all = np.concatenate([y_tr, np.full(len(X_va), np.nan)])  # validation targets are never read
    g_all = np.concatenate([p_tr.astype(object), np.full(len(X_va), "__validation__", dtype=object)])
    rows_tr = np.arange(n_tr)
    rows_va = np.arange(n_tr, n_tr + len(X_va))

    def base_predict(rows_fit: np.ndarray, rows_pred: np.ndarray) -> np.ndarray:
        fitted = _fit_grouped(_base_search(seed), X_all[rows_fit], y_all[rows_fit], g_all[rows_fit])
        return fitted.predict(X_all[rows_pred])

    def sigma_features(rows_fit: np.ndarray, rows_pred: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return X_all[rows_fit], X_all[rows_pred]

    ff = fit_fold_base_and_sigma(rows_tr, rows_va, y_all, g_all, base_predict, sigma_features, seed=seed)
    return ff.oof_tr_pred, ff.y_hat_va, ff.sigma_tr, ff.sigma_va


_META_COLS = ("diagnosis", "index_fc_same_day", "future_fc", "elapsed_days", "consent_age", "site_name")


def evaluate_uncertainty_systems_cv(
    fold_data: list[dict[str, Any]],
    alpha: float = 0.10,
    acceptance_grid: tuple[float, ...] = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5),
    seed: int = 42,
) -> dict[str, Any]:
    """Evaluate U0, U1, U2, and U3 across participant-grouped outer folds (OOF cross-conformal).

    Each element of fold_data must contain:
      - fold: int
      - X_tr, y_tr, p_tr
      - X_va, y_va, p_va
      - meta_va: DataFrame with optional columns ['diagnosis', 'index_fc_same_day', 'future_fc', 'elapsed_days', 'consent_age', 'site_name']
    """
    oof_rows = []
    tau_records: dict[float, list[float]] = {acc: [] for acc in acceptance_grid}

    for fd in fold_data:
        fold = int(fd["fold"])
        X_tr = np.asarray(fd["X_tr"], dtype=float)
        y_tr = np.asarray(fd["y_tr"], dtype=float)
        p_tr = np.asarray(fd["p_tr"])
        X_va = np.asarray(fd["X_va"], dtype=float)
        y_va = np.asarray(fd["y_va"], dtype=float)
        p_va = np.asarray(fd["p_va"])
        meta_va = fd.get("meta_va")

        oof_tr_pred, y_hat_va, sigma_tr, sigma_va = _fit_base_point_and_sigma(
            X_tr, y_tr, p_tr, X_va, seed=seed + fold
        )

        # U0: Homoscedastic conformal
        abs_res_tr = np.abs(y_tr - oof_tr_pred)
        q_u0 = participant_cluster_conformal_quantile(abs_res_tr, p_tr, alpha=alpha)
        u0_lo = y_hat_va - q_u0
        u0_hi = y_hat_va + q_u0

        # U1: Quantile Regression (HGB quantile 0.05, 0.50, 0.95)
        q_lo_m = HistGradientBoostingRegressor(
            loss="quantile", quantile=alpha / 2.0, max_depth=4, max_iter=150, random_state=seed + fold
        )
        q_mid_m = HistGradientBoostingRegressor(
            loss="quantile", quantile=0.50, max_depth=4, max_iter=150, random_state=seed + fold
        )
        q_hi_m = HistGradientBoostingRegressor(
            loss="quantile", quantile=1.0 - alpha / 2.0, max_depth=4, max_iter=150, random_state=seed + fold
        )
        q_lo_m.fit(X_tr, y_tr)
        q_mid_m.fit(X_tr, y_tr)
        q_hi_m.fit(X_tr, y_tr)
        u1_lo = q_lo_m.predict(X_va)
        u1_mid = q_mid_m.predict(X_va)
        u1_hi = np.maximum(u1_lo + 1e-4, q_hi_m.predict(X_va))

        # U2: locally weighted participant-grouped OOF cross-conformal
        norm_res_tr = abs_res_tr / sigma_tr
        q_u2 = participant_cluster_conformal_quantile(norm_res_tr, p_tr, alpha=alpha)
        q_u2_unweighted = conformal_quantile(norm_res_tr, alpha=alpha)  # diagnostic only
        u2_half = q_u2 * sigma_va
        u2_lo = y_hat_va - u2_half
        u2_hi = y_hat_va + u2_half

        # U3: Train-fold-only tau calibration for each target acceptance rate
        tr_widths_u2 = 2.0 * q_u2 * sigma_tr
        # inf stays internal so `width <= tau` is safe; converted to None only in the summary below.
        fold_taus = {
            acc: (
                float("inf")
                if acc >= 1.0
                else participant_weighted_left_quantile(tr_widths_u2, p_tr, acc)
            )
            for acc in acceptance_grid
        }
        for acc, tau_val in fold_taus.items():
            tau_records[acc].append(tau_val)

        for i in range(len(y_va)):
            row: dict[str, Any] = {
                "fold": fold,
                "participant_id": p_va[i],
                "y_true": float(y_va[i]),
                "y_pred_base": float(y_hat_va[i]),
                "sigma_hat": float(sigma_va[i]),
                "u0_lo": float(u0_lo[i]),
                "u0_hi": float(u0_hi[i]),
                "u0_width": float(u0_hi[i] - u0_lo[i]),
                "u1_pred": float(u1_mid[i]),
                "u1_lo": float(u1_lo[i]),
                "u1_hi": float(u1_hi[i]),
                "u1_width": float(u1_hi[i] - u1_lo[i]),
                "u2_lo": float(u2_lo[i]),
                "u2_hi": float(u2_hi[i]),
                "u2_width": float(u2_hi[i] - u2_lo[i]),
                "u2_unweighted_lo": float(y_hat_va[i] - q_u2_unweighted * sigma_va[i]),
                "u2_unweighted_hi": float(y_hat_va[i] + q_u2_unweighted * sigma_va[i]),
            }
            for acc in acceptance_grid:
                row[f"u3_accept_{int(round(acc * 100))}"] = int((u2_hi[i] - u2_lo[i]) <= fold_taus[acc])
            if meta_va is not None and i < len(meta_va):
                for col in _META_COLS:
                    if col in meta_va.columns:
                        row[col] = meta_va.iloc[i][col]
            oof_rows.append(row)

    oof_df = pd.DataFrame(oof_rows)

    system_summary = {
        "U0_homoscedastic_conformal": compute_interval_metrics(
            oof_df["y_true"], oof_df["y_pred_base"], oof_df["u0_lo"], oof_df["u0_hi"]
        ),
        "U1_quantile_regression": compute_interval_metrics(
            oof_df["y_true"], oof_df["u1_pred"], oof_df["u1_lo"], oof_df["u1_hi"]
        ),
        "U2_locally_weighted_oof_conformal": compute_interval_metrics(
            oof_df["y_true"], oof_df["y_pred_base"], oof_df["u2_lo"], oof_df["u2_hi"]
        ),
        "U2_unweighted_diagnostic": compute_interval_metrics(
            oof_df["y_true"], oof_df["y_pred_base"], oof_df["u2_unweighted_lo"], oof_df["u2_unweighted_hi"]
        ),
    }

    # U3 Risk-Coverage curve
    risk_cov_rows = []
    for acc in acceptance_grid:
        col = f"u3_accept_{int(round(acc * 100))}"
        accepted = oof_df[oof_df[col] == 1]
        m = compute_interval_metrics(
            accepted["y_true"], accepted["y_pred_base"], accepted["u2_lo"], accepted["u2_hi"]
        )
        m["target_acceptance"] = float(acc)
        m["observed_acceptance"] = float(len(accepted) / len(oof_df)) if len(oof_df) > 0 else 0.0
        finite_taus = [t for t in tau_records[acc] if np.isfinite(t)]
        m["mean_train_tau"] = float(np.mean(finite_taus)) if finite_taus else None
        risk_cov_rows.append(m)

    risk_cov_df = pd.DataFrame(risk_cov_rows)
    # Keep None (not NaN) for all-infinite tau lists: object dtype preserves it.
    risk_cov_df["mean_train_tau"] = risk_cov_df["mean_train_tau"].astype(object).where(
        risk_cov_df["mean_train_tau"].notna(), None
    )
    subgroup_df = compute_subgroup_calibration_audit(oof_df)

    return {
        "oof_df": oof_df,
        "system_summary": system_summary,
        "risk_coverage_df": risk_cov_df,
        "subgroup_audit_df": subgroup_df,
    }


def participant_weighted_mean(values: np.ndarray, participant_ids: np.ndarray) -> float:
    """Exact 1/m_p weighting: mean over participants of each participant's mean value."""
    v = np.asarray(values, dtype=float)
    if len(v) == 0 or not np.all(np.isfinite(v)):
        raise ValueError("Participant-weighted mean needs a non-empty, finite value array.")
    return float(pd.Series(v).groupby(np.asarray(participant_ids)).mean().mean())


def _fc_strata(fc: pd.Series, prefix: str) -> list[tuple[str, pd.Series]]:
    """Strata <50, 50 to <250, >=250 ug/g of an FC column (missing values raise)."""
    v = pd.to_numeric(fc, errors="coerce")
    if v.isna().any():
        raise ValueError(f"Missing FC values for stratum {prefix}")
    return [
        (f"{prefix}=<50", v < 50.0),
        (f"{prefix}=50_to_<250", (v >= 50.0) & (v < 250.0)),
        (f"{prefix}=>=250", v >= 250.0),
    ]


def subgroup_masks(df: pd.DataFrame) -> list[tuple[str, pd.Series]]:
    """Subgroups of the RQ3a audit; each requires its source column, absent columns are skipped.

    `index_fc_stratum` uses the FC observable at prediction time; `retrospective_future_fc_stratum` uses the
    outcome itself and is a retrospective error-regime diagnostic, not a prospective calibration guarantee.
    """
    subgroups: list[tuple[str, pd.Series]] = [("overall", pd.Series(True, index=df.index))]
    if "diagnosis" in df.columns:
        for diag in ["CD", "UC", "nonIBD"]:
            subgroups.append((f"diagnosis={diag}", df["diagnosis"] == diag))
    if "consent_age" in df.columns:
        age = pd.to_numeric(df["consent_age"], errors="coerce")
        subgroups.append(("age_group=<18", age < 18.0))
        subgroups.append(("age_group=>=18", age >= 18.0))
        if age.isna().any():  # own stratum, never imputed (post-freeze fix, ledger I-043)
            subgroups.append(("age_group=missing", age.isna()))
    if "site_name" in df.columns:
        site = df["site_name"]
        for name in sorted(site.dropna().astype(str).unique()):
            subgroups.append((f"site={name}", site.notna() & (site.astype(str) == name)))
        if site.isna().any():  # own stratum, never imputed (post-freeze fix, ledger I-043)
            subgroups.append(("site=missing", site.isna()))
    if "index_fc_same_day" in df.columns:
        subgroups.extend(_fc_strata(df["index_fc_same_day"], "index_fc_stratum"))
    if "future_fc" in df.columns:
        subgroups.extend(_fc_strata(df["future_fc"], "retrospective_future_fc_stratum"))
    if "elapsed_days" in df.columns:
        dt = pd.to_numeric(df["elapsed_days"], errors="coerce")
        subgroups.append(("horizon=short_le35d", dt <= 35.0))
        subgroups.append(("horizon=mid_36_70d", (dt > 35.0) & (dt <= 70.0)))
        subgroups.append(("horizon=long_gt70d", dt > 70.0))
    return subgroups


def compute_subgroup_calibration_audit(oof_df: pd.DataFrame) -> pd.DataFrame:
    """Audit U0, U1, U2 coverage, width, and MAE across diagnosis, age, site, index-FC stratum,
    retrospective future-FC stratum and horizon.

    Besides the visit-level metrics, `participant_id` (when present) gives the exact 1/m_p-weighted
    coverage, width and MAE (m_p counted inside the subgroup) and the participant count.
    """
    df = oof_df.copy()
    rows = []
    for name, mask in subgroup_masks(df):
        sub = df[mask]
        if len(sub) == 0:
            continue
        for sys_name, pred_col, lo_col, hi_col in [
            ("U0", "y_pred_base", "u0_lo", "u0_hi"),
            ("U1", "u1_pred", "u1_lo", "u1_hi"),
            ("U2", "y_pred_base", "u2_lo", "u2_hi"),
        ]:
            m = compute_interval_metrics(sub["y_true"], sub[pred_col], sub[lo_col], sub[hi_col])
            if "participant_id" in sub.columns:
                pid = sub["participant_id"].to_numpy()
                y_t = sub["y_true"].to_numpy(dtype=float)
                lo, hi = sub[lo_col].to_numpy(dtype=float), sub[hi_col].to_numpy(dtype=float)
                m["n_participants"] = int(len(np.unique(pid)))
                m["coverage_pw"] = participant_weighted_mean(((y_t >= lo) & (y_t <= hi)).astype(float), pid)
                m["mean_width_pw"] = participant_weighted_mean(np.maximum(0.0, hi - lo), pid)
                m["mae_pw"] = participant_weighted_mean(np.abs(y_t - sub[pred_col].to_numpy(dtype=float)), pid)
            m["subgroup"] = name
            m["system"] = sys_name
            rows.append(m)

    return pd.DataFrame(rows)
