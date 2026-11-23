"""C3 v2 runner (Amendment 1 section 6): participant-grouped OOF cross-conformal intervals, probabilities
and width-based abstention around the frozen final C1 model.

Test-set seal: the only cohort reader is `micro_trace.c1.run_c1_v2.load_dev_pairs` (development rows only);
the C1 probability table is read from committed development outputs. Nothing here is fitted on, or scored
against, test participants, and no individual FC value is printed.

Procedure per outer fold k (the 5 frozen `cv_fold` folds): the base model (final C1 model; `Persistence`
as reference) is fitted on the outer-training rows only; inner GroupKFold(3) OOF residuals on those rows
give the conformal scores; the residual-scale model sigma_hat (Ridge on log1p(|e|) from the `M1` clinical
covariates, features refitted on each fitting subset) is cross-fitted on a second shuffled partition.
Systems: U0 (homoscedastic), U2 (locally weighted), U1 (diagnostic HGB quantile regression), U3 (width
abstention on U2). Dropped U2/U3 (Spearman gate < 0.2) are still computed and labelled `dropped_by_gate`.
"""

from __future__ import annotations

import argparse
import platform
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor

from micro_trace.c1.features import default_guilds_cfg
from micro_trace.c1.run_c1_v2 import (
    N_OUTER_FOLDS,
    C1ArmTransformer,
    ClusterBootstrap,
    _finite,
    _outer_rows,
    _targets,
    load_dev_pairs,
    stratum_ci_allowed,
)
from micro_trace.c3.conformal import (
    BaseModel,
    fit_fold_base_and_sigma,
    final_model_from_json,
    participant_cluster_conformal_quantile,
    participant_weighted_left_quantile,
    persistence_model,
    subgroup_masks,
)
from micro_trace.loading import resolve_project_paths, safe_json_dump

SEED = 42
ALPHA = 0.10
B_BOOT = 2000
ACCEPTANCE_GRID: tuple[float, ...] = (1.0, 0.9, 0.8, 0.7, 0.6, 0.5)
GATE_THRESHOLD = 0.2
CUT_50, CUT_150, CUT_250 = (float(np.log10(c + 1.0)) for c in (50.0, 150.0, 250.0))
CALIBRATION_BINS = 10
POP_BLOCK = {"ibd": "primary_ibd", "all": "sensitivity_all"}
RETRO_PREFIX = "retrospective_future_fc_stratum"
RETRO_LABEL = "retrospective_error_regime_diagnostic"
SYSTEMS: tuple[tuple[str, str], ...] = (("U0", "final"), ("U2", "final"), ("U1", "final"), ("U0", "Persistence"))
META_COLS = ("diagnosis", "consent_age", "site_name", "index_fc_same_day", "future_fc", "elapsed_days")
PROB_MODELS = ("LAD_AR1_horizon", "Persistence")


def acc_col(acc: float) -> str:
    return f"accepted_at_{int(round(acc * 100))}"


# ==============================================================================
# 1. Small pure helpers (unit-tested)
# ==============================================================================

def spearman_gate(sigma: np.ndarray, abs_error: np.ndarray, threshold: float = GATE_THRESHOLD) -> dict[str, Any]:
    """Pooled dev OOF Spearman(sigma_hat, |e|); U2 (and U3) are kept only if it is >= `threshold`."""
    s = np.asarray(sigma, dtype=float)
    e = np.asarray(abs_error, dtype=float)
    if len(s) != len(e) or len(s) < 3 or not (np.isfinite(s).all() and np.isfinite(e).all()):
        raise ValueError("Spearman gate needs equal-length, finite arrays with at least 3 values")
    rho = float(spearmanr(s, e).statistic)
    if not np.isfinite(rho):
        raise ValueError("Spearman gate is undefined (constant input)")
    kept = rho >= threshold
    return {"spearman": rho, "threshold": threshold, "u2_kept": bool(kept), "u3_kept": bool(kept),
            "status": "kept" if kept else "dropped_by_gate"}


def aurc_trapezoid(acceptance: np.ndarray, risk: np.ndarray) -> float:
    """Trapezoidal area under the risk-coverage curve (risk vs observed acceptance, sorted by acceptance)."""
    x = np.asarray(acceptance, dtype=float)
    r = np.asarray(risk, dtype=float)
    if x.shape != r.shape or x.ndim != 1 or len(x) < 2 or not (np.isfinite(x).all() and np.isfinite(r).all()):
        raise ValueError("AURC needs two or more finite (acceptance, risk) points")
    return float(_trapezoid(x, r))


def _trapezoid(x: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Trapezoid area along the last axis after sorting by x (works on (B, n) arrays)."""
    order = np.argsort(x, axis=-1, kind="stable")
    xs = np.take_along_axis(x, order, axis=-1)
    rs = np.take_along_axis(r, order, axis=-1)
    return np.sum((xs[..., 1:] - xs[..., :-1]) * (rs[..., 1:] + rs[..., :-1]) / 2.0, axis=-1)


def u3_thresholds(train_widths: np.ndarray, train_participants: np.ndarray,
                  grid: Sequence[float] = ACCEPTANCE_GRID) -> dict[float, float]:
    """tau per acceptance level: left-continuous 1/m_p-weighted quantile of the training-fold U2 widths
    (no +1 bump). Acceptance 1.0 means "accept everything" (tau = inf) by construction."""
    return {
        acc: (float("inf") if acc >= 1.0 else participant_weighted_left_quantile(train_widths, train_participants, acc))
        for acc in grid
    }


def interval_features(lower: np.ndarray, upper: np.ndarray) -> dict[str, np.ndarray]:
    """Per-interval descriptors; bounds on the log10(FC+1) scale, ug/g = 10^x - 1 with the lower bound floored at 0."""
    lo = np.asarray(lower, dtype=float)
    hi = np.asarray(upper, dtype=float)
    lo_c = np.maximum(lo, 0.0)
    return {
        "width_log": hi - lo,
        "width_ug": np.power(10.0, hi) - np.power(10.0, lo_c),
        "spans_50_250": ((lo <= CUT_50) & (hi >= CUT_250)).astype(float),
        "contains_150": ((lo <= CUT_150) & (hi >= CUT_150)).astype(float),
    }


# ==============================================================================
# 2. Cross-conformal fold loop
# ==============================================================================

@dataclass
class PopResult:
    population: str
    long: pd.DataFrame  # one row per (pair, system, model)
    sigma_raw: pd.Series  # leak-free sigma_hat_oof before any floor, indexed by pair_id
    fold_records: list[dict[str, Any]]


def _sigma_feature_factory(dev: pd.DataFrame, ibd_only: bool):
    """X_sigma = M1 clinical covariates; the feature pipeline is refitted on every fitting subset."""
    guilds = default_guilds_cfg()

    def features(rows_fit: np.ndarray, rows_pred: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        tf = C1ArmTransformer("M1", pd.DataFrame(), {}, dev, ibd_only=ibd_only, guilds_cfg=guilds)
        tf.fit(np.asarray(rows_fit).reshape(-1, 1))
        return tf.transform(np.asarray(rows_fit).reshape(-1, 1)), tf.transform(np.asarray(rows_pred).reshape(-1, 1))

    return features


def _frame(sub: pd.DataFrame, fold: int, system: str, model: str, y_true: np.ndarray, y_hat: np.ndarray,
           lower: np.ndarray, upper: np.ndarray, sigma: np.ndarray, population: str) -> pd.DataFrame:
    return pd.DataFrame({
        "pair_id": sub["pair_id"].to_numpy(), "participant_id": sub["participant_id"].to_numpy(),
        "population": population, "fold": fold, "system": system, "model": model,
        "y_true": y_true, "y_hat": y_hat, "lower": lower, "upper": upper, "sigma_hat": sigma,
        "width": upper - lower, "covered": ((y_true >= lower) & (y_true <= upper)).astype(int),
    })


def run_population(population: str, dev: pd.DataFrame, final_model: BaseModel, seed: int = SEED,
                   alpha: float = ALPHA, grid: Sequence[float] = ACCEPTANCE_GRID) -> PopResult:
    """OOF intervals of U0, U1, U2 (final model) and U0 (Persistence) on the 5 frozen outer folds."""
    y_index, y_next, _ = _targets(dev)
    elapsed = _finite(dev, "elapsed_days")
    groups = dev["participant_id"].to_numpy()
    final_pred = final_model.bind(y_index, elapsed, y_next)
    pers_pred = persistence_model().bind(y_index, elapsed, y_next)
    features = _sigma_feature_factory(dev, ibd_only=population == "ibd")

    frames: list[pd.DataFrame] = []
    sigma_raw: list[pd.Series] = []
    records: list[dict[str, Any]] = []
    for k in range(N_OUTER_FOLDS):
        rows_tr, rows_va = _outer_rows(dev, k)
        sub = dev.iloc[rows_va]
        p_tr = groups[rows_tr]
        y_va = y_next[rows_va]

        ff = fit_fold_base_and_sigma(rows_tr, rows_va, y_next, groups, final_pred, features, seed=seed + k)
        abs_res_tr = np.abs(y_next[rows_tr] - ff.oof_tr_pred)
        q_u0 = participant_cluster_conformal_quantile(abs_res_tr, p_tr, alpha=alpha)
        q_u2 = participant_cluster_conformal_quantile(abs_res_tr / ff.sigma_tr, p_tr, alpha=alpha)
        taus = u3_thresholds(2.0 * q_u2 * ff.sigma_tr, p_tr, grid)

        # U1 (diagnostic): uncalibrated HGB quantile regression on X_sigma, target y_next, outer-training rows only
        X_fit, X_va = features(rows_tr, rows_va)
        q_pred = {}
        for name, q in (("lo", alpha / 2.0), ("mid", 0.5), ("hi", 1.0 - alpha / 2.0)):
            m = HistGradientBoostingRegressor(loss="quantile", quantile=q, max_depth=4, max_iter=150,
                                              random_state=seed + k)
            q_pred[name] = m.fit(X_fit, y_next[rows_tr]).predict(X_va)
        u1_hi = np.maximum(q_pred["lo"] + 1e-4, q_pred["hi"])

        # Persistence reference: no fit; residual e = y - y_index on the training rows
        pers_tr = pers_pred(rows_tr, rows_tr)
        q_pers = participant_cluster_conformal_quantile(np.abs(y_next[rows_tr] - pers_tr), p_tr, alpha=alpha)
        pers_va = pers_pred(rows_tr, rows_va)

        nan = np.full(len(rows_va), np.nan)
        half2 = q_u2 * ff.sigma_va
        parts = [
            _frame(sub, k, "U0", "final", y_va, ff.y_hat_va, ff.y_hat_va - q_u0, ff.y_hat_va + q_u0, nan, population),
            _frame(sub, k, "U2", "final", y_va, ff.y_hat_va, ff.y_hat_va - half2, ff.y_hat_va + half2,
                   ff.sigma_va, population),
            _frame(sub, k, "U1", "final", y_va, q_pred["mid"], q_pred["lo"], u1_hi, nan, population),
            _frame(sub, k, "U0", "Persistence", y_va, pers_va, pers_va - q_pers, pers_va + q_pers, nan, population),
        ]
        width_u2 = 2.0 * half2
        for part in parts:
            for acc in grid:
                part[acc_col(acc)] = (width_u2 <= taus[acc]).astype(int)  # pair-level U3 decision on U2 width
        frames.extend(parts)
        sigma_raw.append(pd.Series(ff.sigma_va_raw, index=sub["pair_id"].to_numpy()))
        records.append({
            "fold": k, "n_train": int(len(rows_tr)), "n_val": int(len(rows_va)), "q_u0": q_u0, "q_u2": q_u2,
            "sigma_floor": ff.sigma_floor, "q_u0_persistence": q_pers,
            "tau": {str(acc): (None if np.isinf(t) else float(t)) for acc, t in taus.items()},
        })
    long = pd.concat(frames, ignore_index=True)
    order = {s: i for i, s in enumerate(["U0|final", "U2|final", "U1|final", "U0|Persistence"])}
    long["_o"] = (long["system"] + "|" + long["model"]).map(order)
    long = long.sort_values(["_o", "fold", "pair_id"], kind="stable").drop(columns="_o").reset_index(drop=True)
    return PopResult(population, long, pd.concat(sigma_raw), records)


def dev_calibration(res: PopResult, alpha: float = ALPHA, grid: Sequence[float] = ACCEPTANCE_GRID) -> dict[str, Any]:
    """Section 6.3 quantities from the pooled outer-development OOF residuals (no test artifacts)."""
    u0 = res.long[(res.long["system"] == "U0") & (res.long["model"] == "final")].sort_values("pair_id")
    e = np.abs(u0["y_true"].to_numpy() - u0["y_hat"].to_numpy())
    pids = u0["participant_id"].to_numpy()
    sig = res.sigma_raw.loc[u0["pair_id"]].to_numpy()
    floor = max(0.05, float(np.percentile(sig, 5)))
    sig_f = np.maximum(sig, floor)
    q_u0 = participant_cluster_conformal_quantile(e, pids, alpha=alpha)
    q_u2 = participant_cluster_conformal_quantile(e / sig_f, pids, alpha=alpha)
    widths = 2.0 * q_u2 * sig_f
    tau = {str(acc): float(participant_weighted_left_quantile(widths, pids, acc)) for acc in grid}
    u2 = res.long[(res.long["system"] == "U2") & (res.long["model"] == "final")].sort_values("pair_id")
    # gate: sigma_hat exactly as used in the U2 intervals (per-fold floor); the pooled-floor variant is informational
    gate = spearman_gate(u2["sigma_hat"].to_numpy(), e)
    gate["spearman_pooled_floor_sigma"] = spearman_gate(sig_f, e)["spearman"]
    return {
        "q_u0": q_u0, "sigma_floor": floor, "q_u2": q_u2,
        "tau_grid": tau,
        "tau_note": "left-continuous 1/m_p-weighted quantiles of 2*q_u2*max(sigma_oof, sigma_floor); level 1.0 is the "
                    "largest dev width (fold-level scoring treats acceptance 1.0 as accept-all)",
        "spearman_gate": gate, "n_pairs": int(len(u0)), "n_participants": int(len(np.unique(pids))),
        "sigma_oof_definition": "each outer fold's inner-trained sigma_hat (before any floor) scored on that fold",
    }


# ==============================================================================
# 3. Participant-cluster bootstrap statistics
# ==============================================================================

class Boot:
    """Participant resampling indices per participant count G (same seed => same draws for the same G)."""

    def __init__(self, B: int = B_BOOT, seed: int = SEED):
        self.B, self.seed = B, seed
        self._cache: dict[int, np.ndarray] = {}

    def draws(self, g: int) -> np.ndarray:
        if g not in self._cache:
            self._cache[g] = ClusterBootstrap(range(g), B=self.B, seed=self.seed).draws
        return self._cache[g]


def _per_participant(pids: np.ndarray, **cols: np.ndarray) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    codes, _ = pd.factorize(np.asarray(pids).astype(str), sort=True)
    out = {"n": np.bincount(codes).astype(float)}
    for name, v in cols.items():
        out[name] = np.bincount(codes, weights=np.asarray(v, dtype=float), minlength=len(out["n"]))
    return codes, out


def _ci(arr: np.ndarray) -> tuple[float | None, float | None]:
    lo, hi = np.nanpercentile(arr, [2.5, 97.5])
    return float(lo), float(hi)


def mean_block(boot: Boot, pids: np.ndarray, values: np.ndarray, allow_ci: bool = True) -> dict[str, Any]:
    """Visit-level and 1/m_p participant-weighted means with participant-cluster bootstrap CIs."""
    _, s = _per_participant(pids, v=values)
    n, sv = s["n"], s["v"]
    pm = sv / n
    out = {"visit": {"value": float(sv.sum() / n.sum()), "ci_low": None, "ci_high": None},
           "participant_weighted": {"value": float(pm.mean()), "ci_low": None, "ci_high": None}}
    if allow_ci and stratum_ci_allowed(len(n)):
        d = boot.draws(len(n))
        out["visit"]["ci_low"], out["visit"]["ci_high"] = _ci(sv[d].sum(axis=1) / n[d].sum(axis=1))
        out["participant_weighted"]["ci_low"], out["participant_weighted"]["ci_high"] = _ci(pm[d].mean(axis=1))
    return out


def participant_coverage_block(boot: Boot, pids: np.ndarray, covered: np.ndarray) -> dict[str, Any]:
    """Per-participant coverage distribution: mean (= participant-weighted), median, IQR, with CIs."""
    _, s = _per_participant(pids, c=covered)
    pm = s["c"] / s["n"]
    q25, q75 = np.percentile(pm, [25, 75])
    d = boot.draws(len(pm))
    mean_lo, mean_hi = _ci(pm[d].mean(axis=1))
    med_lo, med_hi = _ci(np.median(pm[d], axis=1))
    return {
        "n_participants": int(len(pm)), "mean": float(pm.mean()), "mean_ci_low": mean_lo, "mean_ci_high": mean_hi,
        "median": float(np.median(pm)), "median_ci_low": med_lo, "median_ci_high": med_hi,
        "q25": float(q25), "q75": float(q75), "iqr": float(q75 - q25),
        "ci_contains_nominal_0.90": bool(mean_lo <= 1.0 - ALPHA <= mean_hi),
        "share_participants_full_coverage": float(np.mean(pm == 1.0)),
    }


def _system_key(system: str, model: str) -> str:
    return f"{system}|{model}"


def _system_label(system: str, model: str, gate: dict[str, Any]) -> str:
    if model == "Persistence":
        return "reference"
    if system == "U1":
        return "diagnostic_uncalibrated"
    if system == "U2":
        return "kept" if gate["u2_kept"] else "dropped_by_gate"
    return "primary" if not gate["u2_kept"] else "homoscedastic_comparator"


def system_metrics(boot: Boot, df: pd.DataFrame, gate: dict[str, Any], system: str, model: str) -> dict[str, Any]:
    pids = df["participant_id"].to_numpy()
    feats = interval_features(df["lower"].to_numpy(), df["upper"].to_numpy())
    cov = df["covered"].to_numpy(dtype=float)
    cov_block = mean_block(boot, pids, cov)
    pw = cov_block["participant_weighted"]
    return {
        "label": _system_label(system, model, gate),
        "n_pairs": int(len(df)), "n_participants": int(len(np.unique(pids))),
        "coverage_visit_level": cov_block["visit"],
        "coverage_participant_weighted": {**pw, "ci_contains_0.90_descriptive": bool(pw["ci_low"] <= 0.90 <= pw["ci_high"])},
        "participant_coverage_distribution": participant_coverage_block(boot, pids, cov),
        "width_log10": mean_block(boot, pids, feats["width_log"]),
        "width_ug_per_g": mean_block(boot, pids, feats["width_ug"]),
        "share_spanning_50_and_250": mean_block(boot, pids, feats["spans_50_250"]),
        "share_containing_150": mean_block(boot, pids, feats["contains_150"]),
        "median_width_log10": float(np.median(feats["width_log"])),
        "median_width_ug_per_g": float(np.median(feats["width_ug"])),
    }


def _with_meta(long: pd.DataFrame, dev: pd.DataFrame) -> pd.DataFrame:
    meta = dev[["pair_id", *META_COLS]]
    out = long.merge(meta, on="pair_id", how="left", validate="many_to_one")
    if out[list(META_COLS)].isna().any().any():
        raise ValueError("Missing meta values after joining the development pairs")
    return out


def subgroup_audit(boot: Boot, wide: pd.DataFrame, gate: dict[str, Any]) -> pd.DataFrame:
    """Long-format RQ3a audit: exact 1/m_p-weighted coverage with participant-cluster CIs (<10 rule)."""
    rows = []
    for system, model in SYSTEMS:
        df = wide[(wide["system"] == system) & (wide["model"] == model)].reset_index(drop=True)
        for name, mask in subgroup_masks(df):
            sub = df[mask.to_numpy()]
            if len(sub) == 0:
                continue
            pids = sub["participant_id"].to_numpy()
            n_part = len(np.unique(pids))
            cov = mean_block(boot, pids, sub["covered"].to_numpy(dtype=float))
            feats = interval_features(sub["lower"].to_numpy(), sub["upper"].to_numpy())
            err = np.abs(sub["y_true"].to_numpy() - sub["y_hat"].to_numpy())
            rows.append({
                "population": sub["population"].iloc[0], "system": system, "model": model,
                "label": _system_label(system, model, gate), "subgroup": name,
                "note": RETRO_LABEL if name.startswith(RETRO_PREFIX) else "",
                "n_pairs": len(sub), "n_participants": n_part, "ci_reported": stratum_ci_allowed(n_part),
                "coverage_visit": cov["visit"]["value"],
                "coverage_pw": cov["participant_weighted"]["value"],
                "coverage_pw_ci_low": cov["participant_weighted"]["ci_low"],
                "coverage_pw_ci_high": cov["participant_weighted"]["ci_high"],
                "mean_width_log10_pw": mean_block(boot, pids, feats["width_log"], allow_ci=False)["participant_weighted"]["value"],
                "mean_width_ug_pw": mean_block(boot, pids, feats["width_ug"], allow_ci=False)["participant_weighted"]["value"],
                "mae_pw": mean_block(boot, pids, err, allow_ci=False)["participant_weighted"]["value"],
            })
    return pd.DataFrame(rows)


# ==============================================================================
# 4. RQ3c: risk-coverage, AURC, abstention
# ==============================================================================

def _pair_table(wide: pd.DataFrame) -> pd.DataFrame:
    u2 = wide[(wide["system"] == "U2") & (wide["model"] == "final")].set_index("pair_id")
    pers = wide[(wide["system"] == "U0") & (wide["model"] == "Persistence")].set_index("pair_id")["y_hat"]
    t = u2.drop(columns=["system", "model", "lower", "upper", "sigma_hat", "covered"]).copy()
    t["y_hat_persistence"] = pers.loc[t.index]
    t["err_final"] = (t["y_true"] - t["y_hat"]).abs()
    t["err_persistence"] = (t["y_true"] - t["y_hat_persistence"]).abs()
    return t.reset_index()


def _rc_groups(t: pd.DataFrame) -> list[tuple[str, np.ndarray]]:
    groups = [(n, m.to_numpy()) for n, m in subgroup_masks(t) if n == "overall" or n.startswith(("index_fc_stratum", "diagnosis="))]
    return groups


def risk_coverage(boot: Boot, t: pd.DataFrame, gate: dict[str, Any], population: str,
                  grid: Sequence[float] = ACCEPTANCE_GRID) -> tuple[pd.DataFrame, dict[str, Any]]:
    rows = []
    status = "kept" if gate["u3_kept"] else "dropped_by_gate"
    overall_arrays: dict[str, np.ndarray] = {}
    for gname, mask in _rc_groups(t):
        sub = t[mask]
        if len(sub) == 0:
            continue
        pids = sub["participant_id"].to_numpy()
        n_part = len(np.unique(pids))
        allow = stratum_ci_allowed(n_part)
        d = boot.draws(n_part) if allow else None
        for acc in grid:
            a = sub[acc_col(acc)].to_numpy(dtype=float)
            _, s = _per_participant(pids, a=a, ef=a * sub["err_final"].to_numpy(), ep=a * sub["err_persistence"].to_numpy())
            n, na, ef, ep = s["n"], s["a"], s["ef"], s["ep"]
            row = {
                "population": population, "u3_status": status, "group": gname, "target_acceptance": acc,
                "n_pairs": len(sub), "n_participants": n_part, "n_accepted": int(na.sum()),
                "observed_acceptance": float(na.sum() / n.sum()), "observed_acceptance_pw": float(np.mean(na / n)),
                "abstention_rate": float(1.0 - na.sum() / n.sum()), "abstention_rate_pw": float(1.0 - np.mean(na / n)),
                "mae_final": float(ef.sum() / na.sum()) if na.sum() > 0 else None,
                "mae_persistence": float(ep.sum() / na.sum()) if na.sum() > 0 else None,
            }
            for key in ("abstention_rate", "abstention_rate_pw", "mae_final", "mae_persistence"):
                row[f"{key}_ci_low"] = row[f"{key}_ci_high"] = None
            if allow and na.sum() > 0:
                den = na[d].sum(axis=1)
                ok = den > 0
                row["abstention_rate_ci_low"], row["abstention_rate_ci_high"] = _ci(1.0 - na[d].sum(axis=1) / n[d].sum(axis=1))
                row["abstention_rate_pw_ci_low"], row["abstention_rate_pw_ci_high"] = _ci(1.0 - (na / n)[d].mean(axis=1))
                if ok.any():
                    row["mae_final_ci_low"], row["mae_final_ci_high"] = _ci(np.where(ok, ef[d].sum(axis=1) / np.where(ok, den, 1), np.nan))
                    row["mae_persistence_ci_low"], row["mae_persistence_ci_high"] = _ci(np.where(ok, ep[d].sum(axis=1) / np.where(ok, den, 1), np.nan))
            rows.append(row)
            if gname == "overall":
                overall_arrays[str(acc)] = np.stack([n, na, ef, ep])
    rc = pd.DataFrame(rows)

    # AURC over the observed-acceptance points of the overall curve, with participant-cluster bootstrap CI
    accs = [str(a) for a in grid]
    n = overall_arrays[accs[0]][0]
    d = boot.draws(len(n))
    xs = np.stack([overall_arrays[a][1] for a in accs])  # (n_acc, G) accepted counts
    x_pt = xs.sum(axis=1) / n.sum()
    x_bt = xs[:, d].sum(axis=2) / n[d].sum(axis=1)  # (n_acc, B)
    out: dict[str, Any] = {"status": status, "acceptance_range_observed": [float(x_pt.min()), float(x_pt.max())],
                           "grid": list(grid), "observed_acceptance": x_pt.tolist()}
    for label, idx in (("final", 2), ("persistence", 3)):
        sums = np.stack([overall_arrays[a][idx] for a in accs])
        r_pt = sums.sum(axis=1) / xs.sum(axis=1)
        r_bt = sums[:, d].sum(axis=2) / xs[:, d].sum(axis=2)
        out[f"mae_at_acceptance_{label}"] = {str(g): float(v) for g, v in zip(grid, r_pt)}
        out[f"aurc_{label}"] = {"value": aurc_trapezoid(x_pt, r_pt), "ci": list(_ci(_trapezoid(x_bt.T, r_bt.T)))}
        out[f"_bt_{label}"] = _trapezoid(x_bt.T, r_bt.T)
    diff = out.pop("_bt_persistence") - out.pop("_bt_final")
    out["aurc_persistence_minus_final"] = {"value": out["aurc_persistence"]["value"] - out["aurc_final"]["value"],
                                           "ci": list(_ci(diff))}
    width = out["acceptance_range_observed"][1] - out["acceptance_range_observed"][0]
    out["aurc_final_mean_risk_over_range"] = out["aurc_final"]["value"] / width
    out["aurc_note"] = "trapezoid of pooled OOF MAE (log10(FC+1)) over observed acceptance points; x-range as listed"
    return rc, out


# ==============================================================================
# 5. RQ3b: Brier and calibration curve from the C1 probability table
# ==============================================================================

def calibration_curve(p: np.ndarray, y: np.ndarray, pair_id: np.ndarray, bins: int = CALIBRATION_BINS) -> list[dict[str, Any]]:
    """Equal-count bins of the predicted probability (ties broken by pair_id, deterministic)."""
    order = np.lexsort((np.asarray(pair_id).astype(str), np.asarray(p, dtype=float)))
    out = []
    for i, idx in enumerate(np.array_split(order, bins)):
        if len(idx) == 0:
            continue
        out.append({"bin": i, "n": int(len(idx)), "mean_predicted": float(np.mean(p[idx])),
                    "observed_rate": float(np.mean(y[idx])), "min_predicted": float(np.min(p[idx])),
                    "max_predicted": float(np.max(p[idx]))})
    return out


def rq3b(boot: Boot, prob: pd.DataFrame, dev: pd.DataFrame, population: str) -> dict[str, Any]:
    sel = prob[(prob["population"] == population) & (prob["target"] == "fc_ge_250")]
    out: dict[str, Any] = {}
    for model in PROB_MODELS:
        m = sel[sel["model_id"] == model].sort_values("pair_id")
        if len(m) != len(dev) or set(m["pair_id"]) != set(dev["pair_id"]):
            raise ValueError(f"C1 probability table for {model}/{population} does not match the development pairs")
        block = {}
        for name, mask in (("overall", np.ones(len(m), dtype=bool)), ("index_fc_lt_250", m["index_fc_lt_250"].to_numpy(dtype=bool))):
            s = m[mask]
            p = s["p_calibrated"].to_numpy(dtype=float)
            y = s["y_binary"].to_numpy(dtype=float)
            if not (np.isfinite(p).all() and np.isfinite(y).all()):
                raise ValueError("Non-finite probabilities or labels")
            pids = s["participant_id"].to_numpy()
            n_part, n_ev = len(np.unique(pids)), int(y.sum())
            br = mean_block(boot, pids, (p - y) ** 2, allow_ci=stratum_ci_allowed(n_part, n_ev))
            block[name] = {
                "n_pairs": int(len(s)), "n_participants": n_part, "n_events": n_ev, "ci_reported": stratum_ci_allowed(n_part, n_ev),
                "brier": br["visit"], "brier_participant_weighted": br["participant_weighted"],
                "brier_constant_prevalence": float(np.mean((y.mean() - y) ** 2)),
                "calibration_curve_10_equal_count_bins": calibration_curve(p, y, s["pair_id"].to_numpy()),
            }
        out[model] = block
    return out


# ==============================================================================
# 6. Orchestration, output and CLI
# ==============================================================================

def _environment() -> dict[str, str]:
    return {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__,
            "scipy": scipy.__version__, "scikit-learn": sklearn.__version__, "platform": platform.platform()}


def run_c3_v2(cfg_path: str | Path | None = None, populations: Sequence[str] = ("ibd", "all"),
              out_dir: str | Path | None = None, final_model_path: str | Path | None = None,
              prob_path: str | Path | None = None) -> dict[str, Any]:
    paths = resolve_project_paths(cfg_path, strict=True)
    mt = paths.repo_root / "micro_trace"
    out = Path(out_dir) if out_dir is not None else mt / "reports" / "c3_v2"
    out.mkdir(parents=True, exist_ok=True)
    final_model = final_model_from_json(final_model_path or mt / "reports" / "c1_v2" / "final_model.json")
    prob = pd.read_csv(prob_path or mt / "reports" / "c1_v2" / "primary" / "c1_probability_oof.csv.gz")
    t0 = time.perf_counter()
    boot = Boot()
    longs, audits, rcs = [], [], []
    metrics: dict[str, Any] = {}
    calib: dict[str, Any] = {}
    rq3b_out: dict[str, Any] = {}
    gates: dict[str, Any] = {}
    fold_records: dict[str, Any] = {}
    for pop in populations:
        if pop not in POP_BLOCK:
            raise ValueError(f"population must be one of {sorted(POP_BLOCK)}, got {pop!r}")
        dev = load_dev_pairs(cfg_path, pop)
        res = run_population(pop, dev, final_model)
        cal = dev_calibration(res)
        gate = cal["spearman_gate"]
        wide = _with_meta(res.long, dev)
        pairs = _pair_table(wide)
        rc, aurc = risk_coverage(boot, pairs, gate, pop)
        metrics[pop] = {
            "n_pairs": int(len(dev)), "n_participants": int(dev["participant_id"].nunique()),
            "spearman_gate": gate, "u2_status": "kept" if gate["u2_kept"] else "dropped_by_gate",
            "u3_status": "kept" if gate["u3_kept"] else "dropped_by_gate",
            "reported_method": "U2 (with U0 comparator)" if gate["u2_kept"] else "U0",
            "systems": {_system_key(s, m): system_metrics(boot, wide[(wide["system"] == s) & (wide["model"] == m)], gate, s, m)
                        for s, m in SYSTEMS},
            "rq3c": aurc,
        }
        calib[POP_BLOCK[pop]] = cal
        rq3b_out[pop] = rq3b(boot, prob, dev, pop)
        gates[pop] = gate
        fold_records[pop] = res.fold_records
        audits.append(subgroup_audit(boot, wide, gate))
        rcs.append(rc)
        longs.append(res.long)

    long = pd.concat(longs, ignore_index=True)
    long["label"] = [_system_label(s, m, gates[p]) for s, m, p in zip(long["system"], long["model"], long["population"])]
    cols = ["pair_id", "participant_id", "population", "fold", "system", "model", "label", "y_true", "y_hat", "lower",
            "upper", "sigma_hat", "width", "covered"] + [acc_col(a) for a in ACCEPTANCE_GRID]
    comp = {"method": "gzip", "mtime": 0}
    long[cols].to_csv(out / "c3_oof_intervals.csv.gz", index=False, float_format="%.12g", compression=comp)
    pd.concat(audits, ignore_index=True).to_csv(out / "c3_subgroup_audit.csv", index=False, float_format="%.12g")
    pd.concat(rcs, ignore_index=True).to_csv(out / "c3_risk_coverage.csv", index=False, float_format="%.12g")
    safe_json_dump(metrics, out / "c3_metrics.json", indent=2)
    safe_json_dump(rq3b_out, out / "c3_rq3b.json", indent=2)
    safe_json_dump(calib, out / "c3_dev_calibration.json", indent=2)
    summary = {
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "seed": SEED, "alpha": ALPHA, "bootstrap_B": B_BOOT, "acceptance_grid": list(ACCEPTANCE_GRID),
        "populations": list(populations), "final_model_id": final_model.model_id, "reference_model": "Persistence",
        "gate": gates, "fold_records": fold_records, "environment": _environment(),
        "procedure": "participant-grouped OOF cross-conformal prediction (not Barber CV+)",
        "n_oof_rows": int(len(long)),
        "files": ["c3_oof_intervals.csv.gz", "c3_metrics.json", "c3_subgroup_audit.csv", "c3_risk_coverage.csv",
                  "c3_rq3b.json", "c3_dev_calibration.json", "c3_summary.json"],
    }
    safe_json_dump(summary, out / "c3_summary.json", indent=2)
    summary["wall_seconds"] = round(time.perf_counter() - t0, 1)
    return summary


def main(argv: Sequence[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="C3 v2 cross-conformal runner (Amendment 1 section 6)")
    ap.add_argument("--populations", nargs="+", default=["ibd", "all"], choices=sorted(POP_BLOCK))
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--cfg", default=None)
    a = ap.parse_args(argv)
    s = run_c3_v2(a.cfg, a.populations, a.out_dir)
    print(f"done: {s['n_oof_rows']} interval rows in {s['wall_seconds']} s")


if __name__ == "__main__":
    main()
