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

import warnings
from typing import Any

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet, Ridge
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
    idx = int(np.searchsorted(cdf, target, side="left"))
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


def _fit_base_point_and_sigma(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    p_tr: np.ndarray,
    X_va: np.ndarray,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fit the default tabular base model and residual-scale model sigma_hat(x) strictly on training data.

    Returns (oof_tr_pred, y_hat_va, sigma_tr, sigma_va).
    Every scaler lives inside a Pipeline so it is fit on the inner-training part only.
    sigma_tr comes from a participant-shuffled 3-fold cross-fitted Ridge (second partition, rng seed + 1);
    sigma_va from the Ridge refit on all training residuals; sigma_floor = max(0.05, 5th percentile of the
    in-sample-fitted full-Ridge training predictions), computed on training data only.
    """
    X_tr = np.asarray(X_tr, dtype=float)
    X_va = np.asarray(X_va, dtype=float)
    y_tr = np.asarray(y_tr, dtype=float)
    p_tr = np.asarray(p_tr)
    if not (np.all(np.isfinite(X_tr)) and np.all(np.isfinite(X_va)) and np.all(np.isfinite(y_tr))):
        raise ValueError("Non-finite values in conformal inputs; impute upstream, not here.")

    base = _fit_grouped(_base_search(seed), X_tr, y_tr, p_tr)
    y_hat_va = base.predict(X_va)

    n_unique = len(np.unique(p_tr))
    if n_unique < 2:
        raise ValueError("OOF residuals need at least 2 training participants.")

    # Base inner OOF residuals: GroupKFold(3) partition; each inner model is the same grouped search.
    oof_tr_pred = np.zeros(len(y_tr), dtype=float)
    for in_tr, in_cal in GroupKFold(n_splits=min(3, n_unique)).split(X_tr, y_tr, groups=p_tr):
        m_in = _fit_grouped(_base_search(seed), X_tr[in_tr], y_tr[in_tr], p_tr[in_tr])
        oof_tr_pred[in_cal] = m_in.predict(X_tr[in_cal])

    log_abs_res = np.log1p(np.abs(y_tr - oof_tr_pred))

    # Cross-fitted sigma_hat for the training residuals (second, shuffled participant partition).
    part = _crossfit_partition(p_tr, seed)
    pred_cf = np.zeros(len(y_tr), dtype=float)
    for k in np.unique(part):
        tr_idx = np.flatnonzero(part != k)
        ho_idx = np.flatnonzero(part == k)
        m_k = _fit_grouped(_scale_search(), X_tr[tr_idx], log_abs_res[tr_idx], p_tr[tr_idx])
        pred_cf[ho_idx] = m_k.predict(X_tr[ho_idx])

    scale_full = _fit_grouped(_scale_search(), X_tr, log_abs_res, p_tr)
    sigma_in = np.expm1(np.clip(scale_full.predict(X_tr), 0.0, 10.0))
    sigma_floor = max(0.05, float(np.percentile(sigma_in, 5)))

    sigma_tr = np.maximum(np.expm1(np.clip(pred_cf, 0.0, 10.0)), sigma_floor)
    sigma_va = np.maximum(np.expm1(np.clip(scale_full.predict(X_va), 0.0, 10.0)), sigma_floor)
    return oof_tr_pred, y_hat_va, sigma_tr, sigma_va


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


def compute_subgroup_calibration_audit(oof_df: pd.DataFrame) -> pd.DataFrame:
    """Audit U0, U1, U2 coverage, width, and MAE across diagnosis, FC range, and horizon."""
    df = oof_df.copy()

    subgroups: list[tuple[str, pd.Series]] = [("overall", pd.Series(True, index=df.index))]

    if "diagnosis" in df.columns:
        for diag in ["CD", "UC", "nonIBD"]:
            subgroups.append((f"diagnosis={diag}", df["diagnosis"] == diag))

    if "future_fc" in df.columns:
        fc = pd.to_numeric(df["future_fc"], errors="coerce")
        subgroups.append(("fc_range=remission_le50", fc <= 50.0))
        subgroups.append(("fc_range=mild_50_250", (fc > 50.0) & (fc < 250.0)))
        subgroups.append(("fc_range=flare_ge250", fc >= 250.0))

    if "elapsed_days" in df.columns:
        dt = pd.to_numeric(df["elapsed_days"], errors="coerce")
        subgroups.append(("horizon=short_le35d", dt <= 35.0))
        subgroups.append(("horizon=mid_36_70d", (dt > 35.0) & (dt <= 70.0)))
        subgroups.append(("horizon=long_gt70d", dt > 70.0))

    rows = []
    for name, mask in subgroups:
        sub = df[mask]
        if len(sub) == 0:
            continue
        for sys_name, pred_col, lo_col, hi_col in [
            ("U0", "y_pred_base", "u0_lo", "u0_hi"),
            ("U1", "u1_pred", "u1_lo", "u1_hi"),
            ("U2", "y_pred_base", "u2_lo", "u2_hi"),
        ]:
            m = compute_interval_metrics(sub["y_true"], sub[pred_col], sub[lo_col], sub[hi_col])
            m["subgroup"] = name
            m["system"] = sys_name
            rows.append(m)

    return pd.DataFrame(rows)
