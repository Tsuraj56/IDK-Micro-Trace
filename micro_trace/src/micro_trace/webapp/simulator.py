"""Live C1 + C3 surrogate used by the web simulator.

Mirrors ``micro_trace.c3.conformal._fit_base_point_and_sigma`` line-for-line, but keeps the fitted
objects so a new feature vector can be scored after the fact. One bundle is fitted per dev CV fold
(train = the other 4 folds). A dev participant is always scored by the bundle of the fold that held
them out, so with unmodified features the output reproduces ``c3_oof_intervals_M_guild_delta.csv``.

Point model: ElasticNetCV on arm ``M_guild_delta`` (70 features, C1 "Combo A").
Interval: U2 locally-weighted conformal, half-width = q_u2 * sigma_hat(x).
Gate: U3 selective abstention with the train-fold tau for each acceptance target.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import ElasticNetCV, RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

from micro_trace.c3.conformal import conformal_quantile

ACCEPTANCE_GRID: tuple[float, ...] = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5)

# Slider -> feature column driven by that slider. Coupled columns are updated in ``apply_overrides``.
SLIDER_FEATURES: dict[str, str] = {
    "scfa_butyrate": "guild_scfa_butyrate_log",
    "pathobiont": "guild_pathobiont_log",
    "butanoate_pathways": "fguild_scfa_butanoate_log",
    "current_fc": "index_log10_fc",
}


@dataclass
class FoldBundle:
    fold: int
    scaler: StandardScaler
    base: ElasticNetCV
    rf_full: RandomForestRegressor
    res_reg: RidgeCV
    sigma_floor: float
    q_u2: float
    taus: dict[float, float] = field(default_factory=dict)

    def predict(self, X_raw: np.ndarray) -> dict[str, np.ndarray]:
        X_s = self.scaler.transform(np.atleast_2d(np.asarray(X_raw, dtype=float)))
        y_hat = self.base.predict(X_s)
        tree_preds = np.array([t.predict(X_s) for t in self.rf_full.estimators_])
        rf_std = np.std(tree_preds, axis=0)
        res_hat = np.expm1(np.clip(self.res_reg.predict(X_s), 0.0, 3.0))
        sigma = np.maximum(0.5 * rf_std + 0.5 * res_hat, self.sigma_floor)
        half = self.q_u2 * sigma
        lo, hi = y_hat - half, y_hat + half
        width = hi - lo
        accept = {acc: (width <= tau).astype(int) for acc, tau in self.taus.items()}
        return {"y_hat": y_hat, "sigma": sigma, "lo": lo, "hi": hi, "width": width, "accept": accept}


def fit_fold_bundle(
    fold: int,
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    p_tr: np.ndarray,
    alpha: float = 0.10,
    seed: int = 42,
) -> FoldBundle:
    """Fit one fold exactly as C3 does (seed passed as ``seed + fold`` by the caller convention)."""
    s = seed + fold
    scaler = StandardScaler()
    X_tr_s = scaler.fit_transform(X_tr)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        base = ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9], cv=4, random_state=s, max_iter=3000, tol=1e-3)
        base.fit(X_tr_s, y_tr)

    n_inner = min(4, max(2, len(np.unique(p_tr))))
    gkf = GroupKFold(n_splits=n_inner)
    oof_tr_pred = np.zeros(len(y_tr), dtype=float)
    oof_tr_rf_std = np.zeros(len(y_tr), dtype=float)
    for in_tr, in_cal in gkf.split(X_tr_s, y_tr, groups=p_tr):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m_in = ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9], cv=3, random_state=s, max_iter=2000, tol=1e-3)
            m_in.fit(X_tr_s[in_tr], y_tr[in_tr])
            oof_tr_pred[in_cal] = m_in.predict(X_tr_s[in_cal])
        rf_in = RandomForestRegressor(n_estimators=100, max_depth=8, min_samples_leaf=5, random_state=s, n_jobs=-1)
        rf_in.fit(X_tr_s[in_tr], y_tr[in_tr])
        tree_preds = np.array([t.predict(X_tr_s[in_cal]) for t in rf_in.estimators_])
        oof_tr_rf_std[in_cal] = np.std(tree_preds, axis=0)

    rf_full = RandomForestRegressor(n_estimators=100, max_depth=8, min_samples_leaf=5, random_state=s, n_jobs=-1)
    rf_full.fit(X_tr_s, y_tr)

    abs_res_tr = np.abs(y_tr - oof_tr_pred)
    log_abs_res_tr = np.log1p(abs_res_tr)
    oof_tr_res_hat = np.zeros(len(y_tr), dtype=float)
    for in_tr, in_cal in gkf.split(X_tr_s, y_tr, groups=p_tr):
        res_in = RidgeCV(alphas=np.logspace(-2, 3, 12))
        res_in.fit(X_tr_s[in_tr], log_abs_res_tr[in_tr])
        oof_tr_res_hat[in_cal] = np.expm1(np.clip(res_in.predict(X_tr_s[in_cal]), 0.0, 3.0))
    res_reg = RidgeCV(alphas=np.logspace(-2, 3, 12))
    res_reg.fit(X_tr_s, log_abs_res_tr)

    sigma_tr = 0.5 * oof_tr_rf_std + 0.5 * oof_tr_res_hat
    sigma_floor = max(0.05, float(np.percentile(sigma_tr, 5)))
    sigma_tr = np.maximum(sigma_tr, sigma_floor)

    q_u2 = conformal_quantile(abs_res_tr / sigma_tr, alpha=alpha)
    tr_widths = 2.0 * q_u2 * sigma_tr
    taus = {acc: (float("inf") if acc >= 1.0 else float(np.quantile(tr_widths, acc))) for acc in ACCEPTANCE_GRID}

    return FoldBundle(fold=fold, scaler=scaler, base=base, rf_full=rf_full, res_reg=res_reg,
                      sigma_floor=sigma_floor, q_u2=q_u2, taus=taus)


def apply_overrides(x: np.ndarray, names: list[str], overrides: dict[str, float]) -> np.ndarray:
    """Return a copy of feature vector ``x`` with slider values applied and coupled columns kept consistent.

    For each overridden variable v (shift d = new - old):
      * ``v`` itself is set to the new value;
      * ``v_delta`` (current minus previous visit) shifts by d;
      * ``v_velocity`` shifts by d / days_since_prev_visit when that gap is positive;
      * the protective-vs-pathobiont log-ratio is recomputed from the (possibly changed) guild logs.
    """
    out = np.asarray(x, dtype=float).copy()
    idx = {n: i for i, n in enumerate(names)}
    gap = out[idx["days_since_prev_visit"]] if "days_since_prev_visit" in idx else 0.0

    for slider, value in overrides.items():
        col = SLIDER_FEATURES.get(slider)
        if col is None or col not in idx or value is None:
            continue
        d = float(value) - out[idx[col]]
        out[idx[col]] = float(value)
        if f"{col}_delta" in idx:
            out[idx[f"{col}_delta"]] += d
        if f"{col}_velocity" in idx and gap > 0:
            out[idx[f"{col}_velocity"]] += d / gap

    ratio_col = "guild_protective_vs_pathobiont_logratio"
    if ratio_col in idx and ({"scfa_butyrate", "pathobiont"} & set(overrides)):
        s = max(0.0, 10 ** out[idx["guild_scfa_butyrate_log"]] - 1e-6)
        p = max(0.0, 10 ** out[idx["guild_pathobiont_log"]] - 1e-6)
        new_ratio = float(np.log10((s + 1e-5) / (p + 1e-5)))
        d = new_ratio - out[idx[ratio_col]]
        out[idx[ratio_col]] = new_ratio
        if f"{ratio_col}_delta" in idx:
            out[idx[f"{ratio_col}_delta"]] += d
        if f"{ratio_col}_velocity" in idx and gap > 0:
            out[idx[f"{ratio_col}_velocity"]] += d / gap
    return out


def safety_gate(width: float, taus: dict[float, float], y_hat: float) -> dict[str, Any]:
    """U3 selective-abstention decision on a U2 interval width.

    abstain = width exceeds the 50%-acceptance tau (among the least certain half of training forecasts);
    caution = width above the 80%-acceptance tau;
    accept  = narrow calibrated interval.
    The predicted-flare flag (FC >= 250 ug/g, i.e. log10(FC+1) >= log10(251)) is reported separately.
    """
    tau50 = taus.get(0.5, float("inf"))
    tau80 = taus.get(0.8, float("inf"))
    strictest_accepting = min((acc for acc, t in taus.items() if width <= t), default=1.0)
    if width > tau50:
        tier, label = "abstain", "Abstain: uncertainty too high, refer to clinician"
    elif width > tau80:
        tier, label = "caution", "Accept with caution: wide but calibrated interval"
    else:
        tier, label = "accept", "Accept: narrow calibrated interval"
    return {
        "tier": tier,
        "label": label,
        "strictest_acceptance_passed": float(strictest_accepting),
        "predicted_flare": bool(y_hat >= np.log10(251.0)),
        "tau_50": tau50,
        "tau_80": tau80,
    }


def driver_contributions(bundle: FoldBundle, x_raw: np.ndarray, names: list[str], top_k: int = 6) -> list[dict[str, Any]]:
    """Linear ElasticNet contributions coef_j * z_j (standardized), largest magnitude first."""
    z = bundle.scaler.transform(np.atleast_2d(x_raw))[0]
    contrib = bundle.base.coef_ * z
    order = np.argsort(-np.abs(contrib))
    out = []
    for j in order[:top_k]:
        if abs(contrib[j]) < 1e-9:
            break
        out.append({"feature": names[j], "contribution": float(contrib[j]), "coef": float(bundle.base.coef_[j])})
    return out
