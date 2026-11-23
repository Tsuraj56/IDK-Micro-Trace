"""C1 v2 development analyses computed only from the stored OOF tables (Amendment 1 sections 3.1, 4.1,
4.6-4.11, 9.2, 11.2 P-1, P-3, P-4, P-5(b),(d)); T-3.3 and final-model selection T-3.4.

Nothing here refits a model. Inputs are the committed dev OOF / probability tables of
`micro_trace/reports/c1_v2/` plus, for covariates, `load_dev_pairs` (development rows only). The two other
readers (baseline Montreal location, visit store for P-5(b)) keep only development IBD participants
immediately after reading and never touch outcomes of other participants.

Inference: participant-cluster percentile bootstrap, B = 2,000, seed 42. ONE resample index set is drawn per
participant universe (`BootCache`) and reused by every model and every paired contrast of that universe, so
paired comparisons share resamples.
"""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

from micro_trace.c1.models import load_cached_visit_store
from micro_trace.c1.run_c1_v2 import (
    ARMS,
    BASELINES,
    LOG10_251,
    PLATT_CLIP,
    RISE_THRESHOLDS,
    SEED,
    TIE_BAND,
    ClusterBootstrap,
    class_agreement,
    holm_adjust,
    load_dev_pairs,
    select_final_model,
    stratum_ci_allowed,
)
from micro_trace.loading import REPO_ROOT, resolve_project_paths, safe_json_dump

B_DEFAULT = 2000
REF_THRESHOLD = 0.20
DC_THRESHOLDS = np.round(np.arange(0.10, 0.50 + 1e-9, 0.01), 2)
G_COUNTS = {"ibd": (56, 13), "all": (75, 18)}  # (G_dev, G_test) for the MDE (Amendment 9.2)
Z_MDE = float(stats.norm.ppf(0.975) + stats.norm.ppf(0.80))
EXPECTED_P4 = {"changed": 57, "unchanged": 229}
NESTED_FAMILY = "nested"

OOF_REQUIRED = ["pair_id", "participant_id", "population", "fold", "model_id", "arm", "family", "selection",
                "y_index", "y_true", "prediction", "delta_true", "delta_pred"]
PROB_REQUIRED = ["pair_id", "participant_id", "population", "fold", "model_id", "target", "p_raw",
                 "p_calibrated", "y_binary", "index_fc_lt_250"]

MICRO_FAMILY = [  # (label, reference, candidate); Delta MAE = MAE_ref - MAE_cand
    ("M2 vs M1", "M1__nested", "M2__nested"),
    ("M3 vs M1", "M1__nested", "M3__nested"),
    ("M4 vs M1", "M1__nested", "M4__nested"),
    ("M5 vs M1_traj", "M1_traj__nested", "M5__nested"),
]
CLINICAL_FAMILY = [
    ("M1 vs LAD_AR1", "LAD_AR1", "M1__nested"),
    ("M1 vs LAD_AR1_horizon", "LAD_AR1_horizon", "M1__nested"),
]
CONFIRMATORY = {"microbiome": MICRO_FAMILY, "clinical": CLINICAL_FAMILY}

PROB_MODELS = ("Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1__nested")
RQ1B_STRATA = ("overall", "index_fc_lt_250")
CLASS_NAMES = ("Fall", "Stable", "Rise")  # classes 0, 1, 2


# ==============================================================================
# 1. Resampling infrastructure (one shared resample set per participant universe)
# ==============================================================================

class BootCache:
    """Seeded `ClusterBootstrap` objects keyed by participant universe; the same universe always gets the
    same resample draws, so every model / contrast evaluated on it is paired."""

    def __init__(self, B: int = B_DEFAULT, seed: int = SEED):
        self.B = int(B)
        self.seed = int(seed)
        self._cache: dict[tuple[str, ...], ClusterBootstrap] = {}

    def get(self, participants: Sequence) -> ClusterBootstrap:
        key = tuple(sorted({str(p) for p in participants}))
        if key not in self._cache:
            self._cache[key] = ClusterBootstrap(key, B=self.B, seed=self.seed)
        return self._cache[key]


def percentile_ci(values: np.ndarray) -> tuple[float, float, int]:
    """95% percentile CI over the finite entries; returns (low, high, n_finite)."""
    v = np.asarray(values, dtype=np.float64)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return float("nan"), float("nan"), 0
    lo, hi = np.percentile(v, [2.5, 97.5])
    return float(lo), float(hi), int(len(v))


class Resampler:
    """Participant-cluster resampling of the rows of one frame (rows are indexed 0..n-1)."""

    def __init__(self, participant_id: Sequence, cache: BootCache):
        pid = np.asarray(participant_id).astype(str)
        if len(pid) == 0:
            raise ValueError("Resampler needs at least one row")
        self.boot = cache.get(pid)
        self.participants = self.boot.participants
        position = {p: i for i, p in enumerate(self.participants)}
        self.codes = np.fromiter((position[p] for p in pid), dtype=np.int64, count=len(pid))
        self.G = len(self.participants)
        self.n_rows = len(pid)
        self.counts = np.bincount(self.codes, minlength=self.G).astype(np.float64)
        self.draws = self.boot.draws
        self._rows = [np.flatnonzero(self.codes == g) for g in range(self.G)]
        self._row_idx: list[np.ndarray] | None = None

    def psum(self, values: np.ndarray) -> np.ndarray:
        """Per-participant sums (sorted participant order) of a 1-D row vector."""
        return np.bincount(self.codes, weights=np.asarray(values, dtype=np.float64), minlength=self.G)

    def mean_point_boot(self, values: np.ndarray, weighted: bool = False) -> tuple[float, np.ndarray]:
        """(point, bootstrap vector) of the pooled mean of `values`, or of the 1/m_p-weighted mean
        (= mean of participant means)."""
        ps = self.psum(values)
        if weighted:
            pm = ps / self.counts
            return float(pm.mean()), pm[self.draws].mean(axis=1)
        return float(ps.sum() / self.counts.sum()), ps[self.draws].sum(axis=1) / self.counts[self.draws].sum(axis=1)

    def row_indices(self) -> list[np.ndarray]:
        """Row index arrays of the B resamples (lazy; row-level metrics such as AUROC need them)."""
        if self._row_idx is None:
            self._row_idx = [np.concatenate([self._rows[g] for g in d]) for d in self.draws]
        return self._row_idx

    def boot_row_metric(self, fn, *arrays: np.ndarray) -> np.ndarray:
        out = np.full(len(self.draws), np.nan)
        for b, ix in enumerate(self.row_indices()):
            out[b] = fn(*(a[ix] for a in arrays))
        return out


# ==============================================================================
# 2. OOF container
# ==============================================================================

class OOFSet:
    """OOF predictions of one population, every model on the identical, pair_id-sorted pair set."""

    def __init__(self, frame: pd.DataFrame, label: str):
        missing = [c for c in OOF_REQUIRED if c not in frame.columns]
        if missing:
            raise ValueError(f"OOF table is missing required columns {missing}")
        if len(frame) == 0:
            raise ValueError("Empty OOF table")
        self.label = label
        self.models: dict[str, pd.DataFrame] = {}
        ref: pd.DataFrame | None = None
        for mid, grp in frame.groupby("model_id", sort=True):
            g = grp.sort_values("pair_id").reset_index(drop=True)
            if g["pair_id"].duplicated().any():
                raise ValueError(f"Duplicate pair_id inside model {mid}")
            if ref is None:
                ref = g
            else:
                if len(g) != len(ref) or (g["pair_id"].to_numpy() != ref["pair_id"].to_numpy()).any():
                    raise ValueError(f"Model {mid} does not cover the same pairs as the other models")
                if not np.allclose(g["y_true"].to_numpy(), ref["y_true"].to_numpy(), rtol=0, atol=1e-12):
                    raise ValueError(f"Model {mid} has different y_true than the other models")
                if (g["participant_id"].astype(str).to_numpy() != ref["participant_id"].astype(str).to_numpy()).any():
                    raise ValueError(f"Model {mid} has different participants than the other models")
            self.models[str(mid)] = g
        assert ref is not None
        self.ref = ref
        self.pair_ids = ref["pair_id"].to_numpy()
        self.participant_id = ref["participant_id"].astype(str).to_numpy()
        self.y_true = ref["y_true"].to_numpy(dtype=np.float64)
        self.y_index = ref["y_index"].to_numpy(dtype=np.float64)

    def require(self, model_ids: Sequence[str]) -> None:
        missing = [m for m in model_ids if m not in self.models]
        if missing:
            raise ValueError(f"[{self.label}] required models missing from the OOF table: {missing}")

    def abs_err(self, model_id: str) -> np.ndarray:
        g = self.models[model_id]
        return np.abs(g["y_true"].to_numpy(dtype=np.float64) - g["prediction"].to_numpy(dtype=np.float64))

    def restrict(self, keep_pair_ids: set[str], label: str) -> "OOFSet":
        """Same OOF predictions, only the listed pairs (no refit)."""
        mask = np.isin(self.pair_ids, np.asarray(sorted(keep_pair_ids), dtype=object))
        if int(mask.sum()) != len(keep_pair_ids):
            raise ValueError("restrict(): some requested pair_ids are not in the OOF set")
        frames = []
        for g in self.models.values():
            frames.append(g.loc[mask])
        return OOFSet(pd.concat(frames, ignore_index=True), label)

    def resampler(self, cache: BootCache) -> Resampler:
        return Resampler(self.participant_id, cache)


def read_oof(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"OOF table not found: {path}")
    df = pd.read_csv(path)
    missing = [c for c in OOF_REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required columns {missing}")
    df["participant_id"] = df["participant_id"].astype(str)
    return df


def read_prob(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(f"Probability table not found: {path}")
    df = pd.read_csv(path)
    missing = [c for c in PROB_REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: missing required columns {missing}")
    df["participant_id"] = df["participant_id"].astype(str)
    return df


# ==============================================================================
# 3. Per-model metrics (4.9)
# ==============================================================================

def logistic_calibration(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """(slope, intercept) of the unpenalised logistic regression of binary `y` on `x`
    (`LogisticRegression(C=np.inf)`); NaN when `y` has one class or `x` is constant (undefined)."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y).astype(int)
    if len(np.unique(y)) < 2 or np.ptp(x) == 0.0:
        return float("nan"), float("nan")
    m = LogisticRegression(C=np.inf, solver="lbfgs", max_iter=2000).fit(x.reshape(-1, 1), y)
    return float(m.coef_[0, 0]), float(m.intercept_[0])


def ols_calibration(y_true: np.ndarray, y_pred: np.ndarray) -> tuple[float, float]:
    """(slope b, intercept a) of y_true ~ a + b * y_pred; NaN for a constant prediction."""
    x = np.asarray(y_pred, dtype=np.float64)
    if np.ptp(x) == 0.0:
        return float("nan"), float("nan")
    b, a = np.polyfit(x, np.asarray(y_true, dtype=np.float64), 1)
    return float(b), float(a)


def model_metrics(oof: OOFSet, model_id: str, rs: Resampler) -> dict[str, Any]:
    g = oof.models[model_id]
    yt = g["y_true"].to_numpy(dtype=np.float64)
    yp = g["prediction"].to_numpy(dtype=np.float64)
    err = np.abs(yt - yp)
    mae, mae_boot = rs.mean_point_boot(err)
    maew, maew_boot = rs.mean_point_boot(err, weighted=True)
    lo, hi, _ = percentile_ci(mae_boot)
    wlo, whi, _ = percentile_ci(maew_boot)
    sse = float(np.sum((yt - yp) ** 2))
    sst = float(np.sum((yt - yt.mean()) ** 2))
    fc_t = 10.0 ** yt - 1.0
    fc_p = 10.0 ** yp - 1.0
    slope, icpt = logistic_calibration(yp, yt >= LOG10_251)
    ols_b, ols_a = ols_calibration(yt, yp)
    fold_mae = pd.Series(err).groupby(g["fold"].to_numpy()).mean()
    return {
        "model_id": model_id, "arm": str(g["arm"].iloc[0]), "family": str(g["family"].iloc[0]),
        "selection": str(g["selection"].iloc[0]),
        "n_pairs": int(len(g)), "n_participants": int(rs.G),
        "mae": mae, "mae_ci_low": lo, "mae_ci_high": hi,
        "mae_w": maew, "mae_w_ci_low": wlo, "mae_w_ci_high": whi,
        "rmse": float(np.sqrt(np.mean((yt - yp) ** 2))), "r2": 1.0 - sse / sst,
        "median_ae_ugg": float(np.median(np.abs(fc_t - fc_p))),
        "agree_3class": class_agreement(yt, yp, (50.0, 250.0))["accuracy"],
        "agree_4class": class_agreement(yt, yp, (50.0, 150.0, 250.0))["accuracy"],
        "logit_cal_slope": slope, "logit_cal_intercept": icpt,
        "ols_cal_slope": ols_b, "ols_cal_intercept": ols_a,
        "mae_fold_mean": float(fold_mae.mean()), "n_folds": int(len(fold_mae)),
    }


def metrics_table(oof: OOFSet, rs: Resampler, source: str, population: str) -> pd.DataFrame:
    rows = []
    for mid in sorted(oof.models):
        row = model_metrics(oof, mid, rs)
        row.update({"source": source, "population": population})
        rows.append(row)
    cols = ["source", "population"] + [c for c in rows[0] if c not in ("source", "population")]
    return pd.DataFrame(rows)[cols]


# ==============================================================================
# 4. Paired contrasts (4.9)
# ==============================================================================

def paired_contrast(oof: OOFSet, ref_id: str, cand_id: str, rs: Resampler, weighted: bool = False) -> dict[str, Any]:
    """Delta MAE = MAE_ref - MAE_cand on the resamples of `rs`; two-sided bootstrap p
    `min(1, 2 min(P*(d<=0), P*(d>=0)))`. `boot_values` is the (B,) bootstrap distribution."""
    d = oof.abs_err(ref_id) - oof.abs_err(cand_id)
    point, boot = rs.mean_point_boot(d, weighted=weighted)
    lo, hi, _ = percentile_ci(boot)
    p = min(1.0, 2.0 * min(float(np.mean(boot <= 0)), float(np.mean(boot >= 0))))
    return {"delta_mae": point, "ci_low": lo, "ci_high": hi, "p": float(p), "boot_values": boot}


def contrast_rows(oof: OOFSet, rs: Resampler, set_name: str, population: str,
                  families: dict[str, list[tuple[str, str, str]]], tier: str,
                  holm: bool) -> tuple[list[dict[str, Any]], dict[tuple[str, bool], np.ndarray]]:
    rows: list[dict[str, Any]] = []
    boots: dict[tuple[str, bool], np.ndarray] = {}
    for fam, specs in families.items():
        for weighted in (False, True):
            block = []
            for label, ref_id, cand_id in specs:
                oof.require([ref_id, cand_id])
                res = paired_contrast(oof, ref_id, cand_id, rs, weighted)
                boots[(label, weighted)] = res.pop("boot_values")
                block.append({"set": set_name, "population": population, "tier": tier, "claim_family": fam,
                              "contrast": label, "reference": ref_id, "candidate": cand_id,
                              "weighted_1_over_mp": weighted, "n_pairs": len(oof.pair_ids),
                              "n_participants": rs.G, **res})
            if holm:
                adj = holm_adjust([r["p"] for r in block])
                for r, a in zip(block, adj):
                    r["p_holm"] = a
                    r["win"] = bool(r["delta_mae"] > 0 and a < 0.05)
            else:
                for r in block:
                    r["p_holm"] = float("nan")
                    r["win"] = None
            rows.extend(block)
    return rows, boots


def secondary_specs(final_id: str | None, arms_present: Sequence[str]) -> tuple[dict[str, list[tuple[str, str, str]]], list[str]]:
    """Unadjusted secondary contrasts (4.9) and notes about omitted ones."""
    notes: list[str] = []
    fixed = [("M1+seq vs M1", "M1__nested", "M1+seq__nested"), ("M5 vs M4", "M4__nested", "M5__nested")]
    final = []
    if final_id is not None:
        for ref in ("LAD_AR1", "LAD_AR1_horizon"):
            if final_id == ref:
                notes.append(f"final model {final_id} equals reference {ref}: contrast omitted")
            else:
                final.append((f"final({final_id}) vs {ref}", ref, final_id))
    vs_base = []
    for base in ("Persistence", "B0"):
        for arm in arms_present:
            vs_base.append((f"{arm} vs {base}", base, f"{arm}__nested"))
    return {"secondary_pre_specified": fixed + final, "secondary_vs_Persistence_B0": vs_base}, notes


def mde_rows(contrast_boots: dict[tuple[str, bool], np.ndarray], contrast_df: pd.DataFrame, population: str,
             set_name: str) -> list[dict[str, Any]]:
    g_dev, g_test = G_COUNTS[population]
    rows = []
    conf = contrast_df[(contrast_df["tier"] == "confirmatory") & (~contrast_df["weighted_1_over_mp"])]
    for _, r in conf.iterrows():
        sd = float(np.std(contrast_boots[(r["contrast"], False)], ddof=1))
        rows.append({"set": set_name, "population": population, "claim_family": r["claim_family"],
                     "contrast": r["contrast"], "delta_mae_dev": r["delta_mae"], "sd_bootstrap_delta_mae": sd,
                     "z_sum": Z_MDE, "g_dev": g_dev, "g_test": g_test,
                     "mde_test": Z_MDE * sd * float(np.sqrt(g_dev / g_test))})
    return rows


# ==============================================================================
# 5. P-4 medication-change restriction
# ==============================================================================

def medication_change_split(dev: pd.DataFrame, expect: dict[str, int] | None = None) -> tuple[set[str], set[str], dict[str, int]]:
    """(changed pair_ids, unchanged pair_ids, breakdown). Asserts the P-4 counts (57 / 229 for IBD)."""
    need = ["pair_id", "medication_changed_between_index_and_future", "antibiotics", "future_antibiotics",
            "immunosuppressants", "future_immunosuppressants"]
    missing = [c for c in need if c not in dev.columns]
    if missing:
        raise ValueError(f"Development pairs lack required medication columns {missing}")
    flag = dev["medication_changed_between_index_and_future"].astype(bool)
    ab = dev["antibiotics"].to_numpy() != dev["future_antibiotics"].to_numpy()
    im = dev["immunosuppressants"].to_numpy() != dev["future_immunosuppressants"].to_numpy()
    if not (flag.to_numpy() == (ab | im)).all():
        raise ValueError("medication_changed_between_index_and_future disagrees with the Antibiotics / "
                         "Immunosuppressants change flags")
    changed = set(dev.loc[flag, "pair_id"])
    unchanged = set(dev.loc[~flag, "pair_id"])
    breakdown = {"changed": len(changed), "unchanged": len(unchanged), "antibiotics_changed": int(ab.sum()),
                 "immunosuppressants_changed": int(im.sum()), "both_changed": int((ab & im).sum())}
    expect = EXPECTED_P4 if expect is None else expect
    if len(changed) != expect["changed"] or len(unchanged) != expect["unchanged"]:
        raise ValueError(f"P-4 counts differ from the frozen {expect}: got {breakdown}")
    return changed, unchanged, breakdown


# ==============================================================================
# 6. Final-model selection (4.10)
# ==============================================================================

def candidate_list(oof: OOFSet, n_features: dict[str, float]) -> list[dict[str, Any]]:
    cands = []
    for name in BASELINES:
        oof.require([name])
        cands.append({"name": name, "oof_mae": float(oof.abs_err(name).mean()), "n_features": None})
    for arm in ARMS:
        oof.require([f"{arm}__nested"])
        cands.append({"name": arm, "oof_mae": float(oof.abs_err(f"{arm}__nested").mean()),
                      "n_features": n_features.get(arm)})
    return cands


def mean_n_features(run_log: dict[str, Any], population: str) -> dict[str, float]:
    per: dict[str, list[float]] = {}
    for rec in run_log["records"]:
        if rec.get("population") == population and "n_features" in rec and "chosen_family" in rec:
            per.setdefault(rec["arm"], []).append(float(rec["n_features"]))
    return {a: float(np.mean(v)) for a, v in per.items()}


def model_id_of(name: str) -> str:
    return name if name in BASELINES else f"{name}__nested"


def final_model_record(oof: OOFSet, rs: Resampler, run_log: dict[str, Any], population: str) -> dict[str, Any]:
    cands = candidate_list(oof, mean_n_features(run_log, population))
    sel = select_final_model(cands, TIE_BAND)
    name = sel["selected"]
    mid = model_id_of(name)
    mae, boot = rs.mean_point_boot(oof.abs_err(mid))
    lo, hi, _ = percentile_ci(boot)
    best_name = min(cands, key=lambda c: (c["oof_mae"], c["name"]))["name"]
    rec: dict[str, Any] = {
        "model_id": mid, "selection_name": name, "oof_mae": mae, "bootstrap_ci_95": [lo, hi],
        "selected_by_tiebreak": bool(name != best_name), "lowest_mae_candidate": best_name,
        "min_oof_mae": sel["min_oof_mae"], "tie_band": TIE_BAND,
        "candidates_within_band": [{"name": n, "oof_mae": next(c["oof_mae"] for c in cands if c["name"] == n)}
                                   for n in sel["band"]],
        "all_candidate_oof_mae": {c["name"]: c["oof_mae"] for c in cands},
        "selection_population": population,
    }
    if name in ARMS:
        folds = sorted((r for r in run_log["records"]
                        if r.get("population") == population and r.get("arm") == name and "chosen_family" in r),
                       key=lambda r: r["outer_fold"])
        rec.update({
            "arm": name, "family": NESTED_FAMILY,
            "target_mode": "delta = log10(FC+1)_next - log10(FC+1)_index; prediction = y_index + delta_hat",
            "per_fold_family_choice": [{"outer_fold": r["outer_fold"], "chosen_family": r["chosen_family"],
                                        "middle_mae": r["middle_mae"], "n_features": r["n_features"]}
                                       for r in folds],
            "hyperparameters": [{"outer_fold": r["outer_fold"], "family": r["chosen_family"],
                                 "best_params": r["best_params"][r["chosen_family"]]} for r in folds],
        })
    else:
        forms = {
            "B0": "y_next_hat = mean(y_next in the training fold)",
            "Persistence": "y_next_hat = y_index",
            "LAD_AR1": "y_next_hat = a + b*y_index, median (LAD) regression",
            "OLS_AR1": "y_next_hat = a + b*y_index, OLS",
            "LAD_AR1_horizon": "y_next_hat = a + b1*y_index + b2*log1p(days) + b3*y_index*log1p(days), LAD",
            "OLS_AR1_horizon": "y_next_hat = a + b1*y_index + b2*log1p(days) + b3*y_index*log1p(days), OLS",
        }
        rec.update({"arm": "baseline", "family": name, "target_mode": "next-visit log10(FC+1) level",
                    "fitted_form": forms[name], "hyperparameters": None})
    return rec


# ==============================================================================
# 7. RQ1b: binary FC >= 250 and new flares
# ==============================================================================

def auroc_np(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y).astype(bool)
    npos = int(y.sum())
    nneg = len(y) - npos
    if npos == 0 or nneg == 0:
        return float("nan")
    ranks = stats.rankdata(s)
    return float((ranks[y].sum() - npos * (npos + 1) / 2.0) / (npos * nneg))


def auprc_np(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y).astype(int)
    if y.sum() == 0 or y.sum() == len(y):
        return float("nan")
    return float(average_precision_score(y, s))


def net_benefit(y: np.ndarray, p: np.ndarray, thresholds: Sequence[float]) -> np.ndarray:
    """Decision-curve net benefit TP/n - FP/n * t/(1-t) of 'treat if p >= t'."""
    y = np.asarray(y).astype(bool)
    n = len(y)
    out = []
    for t in thresholds:
        pos = np.asarray(p) >= t
        tp = float(np.sum(pos & y))
        fp = float(np.sum(pos & ~y))
        out.append(tp / n - fp / n * (t / (1.0 - t)))
    return np.asarray(out)


def treat_all_net_benefit(y: np.ndarray, thresholds: Sequence[float]) -> np.ndarray:
    prev = float(np.mean(np.asarray(y).astype(bool)))
    t = np.asarray(thresholds, dtype=np.float64)
    return prev - (1.0 - prev) * t / (1.0 - t)


def _ci_dict(prefix: str, point: float, boot: np.ndarray | None) -> dict[str, float]:
    if boot is None:
        return {prefix: point, f"{prefix}_ci_low": float("nan"), f"{prefix}_ci_high": float("nan")}
    lo, hi, _ = percentile_ci(boot)
    return {prefix: point, f"{prefix}_ci_low": lo, f"{prefix}_ci_high": hi}


def binary_metrics(y: np.ndarray, p: np.ndarray, rs: Resampler, n_participants: int) -> dict[str, Any]:
    """RQ1b metrics for one model on one stratum under the `<10` rule (4.1, 4.7)."""
    y = np.asarray(y).astype(int)
    p = np.asarray(p, dtype=np.float64)
    events = int(y.sum())
    nonevents = int(len(y) - events)
    flagged = p >= REF_THRESHOLD
    out: dict[str, Any] = {
        "n_pairs": int(len(y)), "n_participants": int(n_participants), "events": events, "nonevents": nonevents,
        "prevalence": events / len(y),
        "sensitivity_at_0.20": float(np.sum(flagged & (y == 1)) / events) if events else float("nan"),
        "specificity_at_0.20": float(np.sum(~flagged & (y == 0)) / nonevents) if nonevents else float("nan"),
        "n_flagged_at_0.20": int(flagged.sum()),
    }
    ci_ok = stratum_ci_allowed(n_participants, events)
    stable = events >= 10 and nonevents >= 10
    out["ci_allowed"] = bool(ci_ok)
    out["point_metrics_reported"] = bool(stable)
    keys = ("auroc", "auprc", "brier", "cal_slope", "cal_intercept", "net_benefit_at_0.20")
    if not stable:
        for k in keys:
            out[k] = float("nan")
            if k in ("auroc", "auprc", "brier"):
                out[f"{k}_ci_low"] = float("nan")
                out[f"{k}_ci_high"] = float("nan")
        return out
    logit = np.log(np.clip(p, PLATT_CLIP, 1 - PLATT_CLIP) / (1 - np.clip(p, PLATT_CLIP, 1 - PLATT_CLIP)))
    slope, icpt = logistic_calibration(logit, y)
    brier = float(np.mean((p - y) ** 2))
    boots: dict[str, np.ndarray | None] = {"auroc": None, "auprc": None, "brier": None}
    if ci_ok:
        boots["auroc"] = rs.boot_row_metric(auroc_np, y, p)
        boots["auprc"] = rs.boot_row_metric(auprc_np, y, p)
        boots["brier"] = rs.mean_point_boot((p - y) ** 2)[1]
    out.update(_ci_dict("auroc", auroc_np(y, p), boots["auroc"]))
    out.update(_ci_dict("auprc", auprc_np(y, p), boots["auprc"]))
    out.update(_ci_dict("brier", brier, boots["brier"]))
    out.update({"cal_slope": slope, "cal_intercept": icpt,
                "net_benefit_at_0.20": float(net_benefit(y, p, [REF_THRESHOLD])[0])})
    return out


def prob_frame(prob: pd.DataFrame, oof: OOFSet, population: str, target: str, model_id: str) -> pd.DataFrame:
    """Probability rows of one model/target aligned to the pair_id order of `oof`."""
    sub = prob[(prob["population"] == population) & (prob["model_id"] == model_id) & (prob["target"] == target)]
    sub = sub.sort_values("pair_id").reset_index(drop=True)
    if len(sub) != len(oof.pair_ids) or (sub["pair_id"].to_numpy() != oof.pair_ids).any():
        raise ValueError(f"Probability rows of {model_id}/{target} ({population}) do not match the OOF pairs")
    if not np.isfinite(sub["p_calibrated"].to_numpy(dtype=np.float64)).all():
        raise ValueError(f"Non-finite p_calibrated for {model_id}/{target}")
    return sub


def check_index_flag(prob_sub: pd.DataFrame, oof: OOFSet) -> None:
    flag = prob_sub["index_fc_lt_250"].astype(bool).to_numpy()
    if not (flag == (oof.y_index < LOG10_251)).all():
        raise ValueError("index_fc_lt_250 in the probability table disagrees with y_index < log10(251)")


def rq1b(prob: pd.DataFrame, oof: OOFSet, population: str, cache: BootCache) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    result: dict[str, Any] = {}
    dc_rows: list[dict[str, Any]] = []
    frames = {m: prob_frame(prob, oof, population, "fc_ge_250", m) for m in PROB_MODELS}
    for f in frames.values():
        check_index_flag(f, oof)
    for stratum in RQ1B_STRATA:
        mask = np.ones(len(oof.pair_ids), bool) if stratum == "overall" else (oof.y_index < LOG10_251)
        pid = oof.participant_id[mask]
        rs = Resampler(pid, cache)
        entry: dict[str, Any] = {"n_pairs": int(mask.sum()), "n_participants": int(rs.G), "models": {}}
        y0 = frames[PROB_MODELS[0]]["y_binary"].to_numpy()[mask]
        entry["events"] = int(y0.sum())
        for m, f in frames.items():
            y = f["y_binary"].to_numpy()[mask]
            if not (y == y0).all():
                raise ValueError("y_binary differs between models")
            p = f["p_calibrated"].to_numpy(dtype=np.float64)[mask]
            entry["models"][m] = binary_metrics(y, p, rs, rs.G)
            if entry["events"] >= 10 and (len(y) - entry["events"]) >= 10:
                nb = net_benefit(y, p, DC_THRESHOLDS)
                dc_rows += [{"population": population, "stratum": stratum, "model": m, "threshold": float(t),
                             "net_benefit": float(v)} for t, v in zip(DC_THRESHOLDS, nb)]
        if entry["events"] >= 10 and (entry["n_pairs"] - entry["events"]) >= 10:
            ta = treat_all_net_benefit(y0, DC_THRESHOLDS)
            for t, v in zip(DC_THRESHOLDS, ta):
                dc_rows.append({"population": population, "stratum": stratum, "model": "treat_all",
                                "threshold": float(t), "net_benefit": float(v)})
                dc_rows.append({"population": population, "stratum": stratum, "model": "treat_none",
                                "threshold": float(t), "net_benefit": 0.0})
        result[stratum] = entry
    return result, dc_rows


# ==============================================================================
# 8. RQ1c strata (P-3)
# ==============================================================================

ILEAL = {"L1", "L1+L4"}
COLONIC = {"L2", "L3", "L2+L4", "L3+L4"}


def age_group(age: float) -> str:
    """Age at consent: <18 vs >=18 (Amendment 3.1 RQ1c)."""
    return "age_lt_18" if age < 18 else "age_ge_18"


def horizon_group(days: float) -> str:
    if days <= 35:
        return "h_le_35"
    if days <= 70:
        return "h_36_70"
    return "h_gt_70"


def montreal_group(value: Any) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "missing"
    if value in ILEAL:
        return "ileal_only"
    if value in COLONIC:
        return "colonic_involving"
    raise ValueError(f"Unexpected baseline_montreal_location value: {value!r}")


def load_montreal(dev_ids: set[str], cfg_path: str | Path | None = None) -> pd.Series:
    """participant_id -> baseline_montreal_location (NaN when absent), development participants only.
    Reads just the two needed metadata columns and drops every other participant immediately."""
    import yaml

    paths = resolve_project_paths(cfg_path, strict=True)
    schema = yaml.safe_load(paths.schema_mapping_path.read_text(encoding="utf-8"))
    pid_col = schema["identifiers"]["participant_id"]
    meta_fp = paths.raw_data_dir / schema["metadata_table"]
    if not meta_fp.is_file():
        raise FileNotFoundError(f"Metadata table not found: {meta_fp}")
    raw = pd.read_csv(meta_fp, usecols=[pid_col, "baseline_montreal_location"], low_memory=False)
    raw[pid_col] = raw[pid_col].astype(str)
    raw = raw.loc[raw[pid_col].isin(dev_ids)]
    per = raw.groupby(pid_col)["baseline_montreal_location"].agg(lambda s: sorted(set(s.dropna().astype(str))))
    if (per.map(len) > 1).any():
        raise ValueError("baseline_montreal_location is not time-invariant within a participant")
    out = per.map(lambda lst: lst[0] if lst else np.nan)
    return out.reindex(sorted(dev_ids))


def strata_assignments(dev: pd.DataFrame, montreal: pd.Series) -> dict[str, pd.Series]:
    """stratum variable -> Series (indexed by pair_id) with a label per pair (NaN = pair not in the variable)."""
    d = dev.set_index("pair_id")
    mont = d["participant_id"].map(montreal)
    mg = mont.map(montreal_group)
    mg = mg.where(d["diagnosis"] == "CD")  # Montreal location is defined for CD only (P-3)
    return {
        "diagnosis": d["diagnosis"],
        "age_group": d["consent_age"].map(age_group),
        "site": d["site_name"],
        "horizon": d["elapsed_days"].map(horizon_group),
        "cd_montreal": mg,
    }


def rq1c(oof: OOFSet, dev: pd.DataFrame, montreal: pd.Series, cache: BootCache) -> pd.DataFrame:
    models = [f"{a}__nested" for a in ARMS] + ["Persistence", "LAD_AR1", "LAD_AR1_horizon"]
    oof.require(models)
    assign = strata_assignments(dev, montreal)
    rows = []
    for var, labels in assign.items():
        lab = labels.reindex(oof.pair_ids)
        if var != "cd_montreal" and lab.isna().any():
            raise ValueError(f"Stratum variable {var} has missing assignments")
        for level in sorted(lab.dropna().unique()):
            mask = (lab == level).to_numpy()
            rs = Resampler(oof.participant_id[mask], cache)
            for m in models:
                err = oof.abs_err(m)[mask]
                mae, boot = rs.mean_point_boot(err)
                allowed = stratum_ci_allowed(rs.G)
                lo, hi, _ = percentile_ci(boot) if allowed else (float("nan"), float("nan"), 0)
                maew, _ = rs.mean_point_boot(err, weighted=True)
                rows.append({"variable": var, "stratum": level, "model_id": m, "n_pairs": int(mask.sum()),
                             "n_participants": int(rs.G), "mae": mae, "mae_ci_low": lo, "mae_ci_high": hi,
                             "mae_w": maew, "ci_allowed": bool(allowed)})
    return pd.DataFrame(rows)


def cd_montreal_missing_note(dev: pd.DataFrame, montreal: pd.Series) -> dict[str, int]:
    first = dev.drop_duplicates("participant_id").set_index("participant_id")
    groups = first.index.map(lambda p: montreal_group(montreal.get(p, np.nan)))
    cd = first["diagnosis"] == "CD"
    s = pd.Series(np.asarray(groups), index=first.index)
    return {"cd_" + k: int(v) for k, v in s[cd].value_counts().sort_index().items()} | {
        "uc_participants_not_applicable": int((first["diagnosis"] == "UC").sum())}


# ==============================================================================
# 9. RQ1d: direction / change classes (4.8)
# ==============================================================================

def classify_delta(delta: np.ndarray, threshold: float) -> np.ndarray:
    """0 = Fall (<= -t), 1 = Stable, 2 = Rise (>= +t)."""
    d = np.asarray(delta, dtype=np.float64)
    return np.where(d >= threshold, 2, np.where(d <= -threshold, 0, 1))


def class_metrics_from_conf(conf: np.ndarray) -> dict[str, np.ndarray]:
    """Vectorised over leading axes: conf[..., true, pred] counts of the three classes.
    balanced accuracy = mean recall over classes present in the truth; macro-F1 over all three classes with
    F1 = 2TP/(2TP+FP+FN) (0 when the denominator is 0); rise sensitivity / PPV (NaN when undefined)."""
    c = np.asarray(conf, dtype=np.float64)
    tp = np.einsum("...kk->...k", c)
    support = c.sum(axis=-1)
    predicted = c.sum(axis=-2)
    with np.errstate(divide="ignore", invalid="ignore"):
        recall = np.where(support > 0, tp / support, np.nan)
        precision = np.where(predicted > 0, tp / predicted, np.nan)
        denom = support + predicted
        f1 = np.where(denom > 0, 2.0 * tp / denom, 0.0)
    return {"balanced_accuracy": np.nanmean(recall, axis=-1), "macro_f1": f1.mean(axis=-1),
            "rise_sensitivity": recall[..., 2], "rise_ppv": precision[..., 2]}


def per_participant_confusion(rs: Resampler, true_cls: np.ndarray, pred_cls: np.ndarray) -> np.ndarray:
    """(G, 3, 3) per-participant confusion counts."""
    flat = rs.codes * 9 + np.asarray(true_cls) * 3 + np.asarray(pred_cls)
    return np.bincount(flat, minlength=rs.G * 9).reshape(rs.G, 3, 3).astype(np.float64)


def hard_class_block(rs: Resampler, true_cls: np.ndarray, pred_cls: np.ndarray, ci_allowed: bool) -> dict[str, float]:
    pc = per_participant_confusion(rs, true_cls, pred_cls)
    point = class_metrics_from_conf(pc.sum(axis=0))
    out: dict[str, float] = {}
    boot = class_metrics_from_conf(pc[rs.draws].sum(axis=1)) if ci_allowed else None
    for k, v in point.items():
        out[k] = float(v)
        if boot is None:
            out[f"{k}_ci_low"] = out[f"{k}_ci_high"] = float("nan")
        else:
            lo, hi, _ = percentile_ci(boot[k])
            out[f"{k}_ci_low"], out[f"{k}_ci_high"] = lo, hi
    return out


def rq1d(oof: OOFSet, prob: pd.DataFrame, population: str, cache: BootCache) -> pd.DataFrame:
    models = [f"{a}__nested" for a in ARMS] + ["LAD_AR1", "LAD_AR1_horizon", "Persistence"]
    oof.require(models)
    if not np.allclose(oof.models["Persistence"]["delta_pred"].to_numpy(), 0.0, atol=1e-12):
        raise ValueError("Persistence delta_pred must be 0 ('always stable')")
    rows = []
    for stratum in RQ1B_STRATA:
        mask = np.ones(len(oof.pair_ids), bool) if stratum == "overall" else (oof.y_index < LOG10_251)
        rs = Resampler(oof.participant_id[mask], cache)
        for tname, thr in RISE_THRESHOLDS.items():
            dt = oof.models["Persistence"]["delta_true"].to_numpy(dtype=np.float64)[mask]
            true_cls = classify_delta(dt, thr)
            n_rise = int((true_cls == 2).sum())
            ci_ok = stratum_ci_allowed(rs.G, n_rise)
            for m in models:
                g = oof.models[m]
                dp = g["delta_pred"].to_numpy(dtype=np.float64)[mask]
                pred_cls = classify_delta(dp, thr)
                row = {"population": population, "stratum": stratum, "threshold": thr, "model_id": m,
                       "n_pairs": int(mask.sum()), "n_participants": int(rs.G), "n_true_rise": n_rise,
                       "n_pred_rise": int((pred_cls == 2).sum()), "ci_allowed": bool(ci_ok)}
                row.update(hard_class_block(rs, true_cls, pred_cls, ci_ok))
                if m == "Persistence":
                    row["directional_accuracy"] = float("nan")  # not applicable: persistence predicts no sign
                else:
                    row["directional_accuracy"] = float(np.mean(np.sign(dp) == np.sign(dt)))
                if m in PROB_MODELS:
                    pf = prob_frame(prob, oof, population, tname, m)
                    y = pf["y_binary"].to_numpy()[mask]
                    p = pf["p_calibrated"].to_numpy(dtype=np.float64)[mask]
                    if not (y == (true_cls == 2)).all():
                        raise ValueError(f"y_binary of {m}/{tname} disagrees with delta_true >= {thr}")
                    brier = float(np.mean((p - y) ** 2))
                    auc = auroc_np(y, p)
                    if ci_ok:
                        blo, bhi, _ = percentile_ci(rs.mean_point_boot((p - y) ** 2)[1])
                        alo, ahi, _ = percentile_ci(rs.boot_row_metric(auroc_np, y, p))
                    else:
                        blo = bhi = alo = ahi = float("nan")
                    row.update({"p_rise_brier": brier, "p_rise_brier_ci_low": blo, "p_rise_brier_ci_high": bhi,
                                "p_rise_auroc": auc, "p_rise_auroc_ci_low": alo, "p_rise_auroc_ci_high": ahi})
                rows.append(row)
    return pd.DataFrame(rows)


# ==============================================================================
# 10. Informative FC testing (P-5(b))
# ==============================================================================

def load_dev_visit_store(dev_ids: set[str], cfg_path: str | Path | None = None) -> pd.DataFrame:
    """Cached causal visit store restricted at once to the development IBD participants."""
    paths = resolve_project_paths(cfg_path, strict=True)
    store = load_cached_visit_store(paths.processed_c1_dir)
    store["participant_id"] = store["participant_id"].astype(str)
    store = store.loc[store["participant_id"].isin(dev_ids)].reset_index(drop=True)
    if set(store["participant_id"]) != dev_ids:
        raise ValueError("Visit store does not cover every development participant")
    return store


def informative_testing(store: pd.DataFrame) -> dict[str, Any]:
    """Descriptive P-5(b): participant mean log10(FC+1) vs share of their MGX visits with FC, FC-testing rate
    per 30 days of follow-up, and share tested in the first vs second half of follow-up."""
    need = ["participant_id", "has_mgx_sample", "fc_log10", "fc_value", "event_date"]
    missing = [c for c in need if c not in store.columns]
    if missing:
        raise ValueError(f"Visit store lacks columns {missing}")
    s = store.copy()
    s["event_date"] = pd.to_datetime(s["event_date"])
    s["has_fc"] = s["fc_value"].notna()
    if not (s.loc[s["has_fc"], "fc_log10"].notna().all()):
        raise ValueError("fc_log10 missing where fc_value is present")
    rows = []
    half_rows = []
    for pid, g in s.groupby("participant_id", sort=True):
        mgx = g.loc[g["has_mgx_sample"].astype(bool)]
        first, last = g["event_date"].min(), g["event_date"].max()
        span = float((last - first).days)
        n_tests = int(g["has_fc"].sum())
        rows.append({"participant_id": pid, "n_visits": len(g), "n_mgx_visits": len(mgx),
                     "n_mgx_with_fc": int(mgx["has_fc"].sum()), "n_fc_tests": n_tests, "follow_up_days": span,
                     "mean_log10_fc": float(g.loc[g["has_fc"], "fc_log10"].mean()) if n_tests else np.nan})
        if len(mgx) and span > 0:
            mid = first + (last - first) / 2
            early, late = mgx.loc[mgx["event_date"] <= mid], mgx.loc[mgx["event_date"] > mid]
            if len(early) and len(late):
                half_rows.append({"early": float(early["has_fc"].mean()), "late": float(late["has_fc"].mean())})
    p = pd.DataFrame(rows)
    p["share_mgx_with_fc"] = p["n_mgx_with_fc"] / p["n_mgx_visits"].where(p["n_mgx_visits"] > 0)
    p["tests_per_30d"] = p["n_fc_tests"] / p["follow_up_days"].where(p["follow_up_days"] > 0) * 30.0
    ok = p.dropna(subset=["mean_log10_fc", "share_mgx_with_fc"])
    ok_rate = p.dropna(subset=["mean_log10_fc", "tests_per_30d"])
    rho_s, p_s = stats.spearmanr(ok["mean_log10_fc"], ok["share_mgx_with_fc"])
    rho_r, p_r = stats.spearmanr(ok_rate["mean_log10_fc"], ok_rate["tests_per_30d"])
    out: dict[str, Any] = {
        "population": "ibd development (CD+UC)", "n_participants": int(len(p)),
        "n_participants_excluded_no_fc_or_no_mgx": int(len(p) - len(ok)),
        "n_mgx_visits": int(p["n_mgx_visits"].sum()), "n_mgx_visits_with_fc": int(p["n_mgx_with_fc"].sum()),
        "overall_share_mgx_with_fc": float(p["n_mgx_with_fc"].sum() / p["n_mgx_visits"].sum()),
        "spearman_mean_log10fc_vs_share": {"rho": float(rho_s), "p": float(p_s), "n": int(len(ok))},
        "spearman_mean_log10fc_vs_tests_per_30d": {"rho": float(rho_r), "p": float(p_r), "n": int(len(ok_rate))},
        "share_tested_by_follow_up_half": None,
        "reference_A1_F13": {"rho": 0.31, "p": 0.002, "note": "quoted from Amendment 3.1, different participant set"},
        "definition": ("mean_log10_fc = participant mean of log10(FC+1) over their FC-measured visits; share = FC-measured "
                       "visits among visits with an MGX sample; tests_per_30d = FC-measured visits per 30 days of "
                       "follow-up (first to last visit); halves split at the midpoint of the participant's follow-up."),
    }
    if half_rows:
        h = pd.DataFrame(half_rows)
        w = stats.wilcoxon(h["early"], h["late"]) if (h["early"] != h["late"]).any() else None
        out["share_tested_by_follow_up_half"] = {
            "n_participants": int(len(h)), "mean_share_first_half": float(h["early"].mean()),
            "mean_share_second_half": float(h["late"].mean()),
            "wilcoxon_p": None if w is None else float(w.pvalue)}
    return out


# ==============================================================================
# 11. Orchestration
# ==============================================================================

def environment() -> dict[str, str]:
    return {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__,
            "scikit_learn": sklearn.__version__, "scipy": scipy.__version__, "platform": platform.platform()}


def _write_csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, lineterminator="\n")


def run_analysis(cfg_path: str | Path | None = None, reports_root: str | Path | None = None,
                 out_dir: str | Path | None = None, final_model_path: str | Path | None = None,
                 B: int = B_DEFAULT) -> dict[str, Any]:
    t0 = time.perf_counter()
    root = Path(reports_root) if reports_root else REPO_ROOT / "micro_trace" / "reports" / "c1_v2"
    out = Path(out_dir) if out_dir else root / "analysis"
    fm_path = Path(final_model_path) if final_model_path else root / "final_model.json"
    out.mkdir(parents=True, exist_ok=True)

    prim = read_oof(root / "primary" / "c1_oof_predictions.csv.gz")
    lloq = read_oof(root / "sens_lloq" / "c1_oof_predictions.csv.gz")
    prob = read_prob(root / "primary" / "c1_probability_oof.csv.gz")
    run_log = json.loads((root / "primary" / "c1_v2_run_log.json").read_text(encoding="utf-8"))
    cache = BootCache(B, SEED)

    ibd = OOFSet(prim[prim["population"] == "ibd"], "primary_ibd")
    allp = OOFSet(prim[prim["population"] == "all"], "all")
    lq = OOFSet(lloq[lloq["population"] == "ibd"], "lloq_ibd")
    dev = load_dev_pairs(cfg_path, "ibd")
    if set(dev["pair_id"]) != set(ibd.pair_ids):
        raise ValueError("OOF IBD pairs differ from the development IBD pairs")
    rs_ibd, rs_all, rs_lq = ibd.resampler(cache), allp.resampler(cache), lq.resampler(cache)
    if (ibd.participant_id.size, rs_ibd.G, allp.participant_id.size, rs_all.G) != (286, 56, 371, 75):
        raise ValueError("Unexpected development sizes")

    # 1. metrics
    metrics = pd.concat([metrics_table(ibd, rs_ibd, "primary", "ibd"), metrics_table(allp, rs_all, "primary", "all"),
                         metrics_table(lq, rs_lq, "sens_lloq_floor_15.6", "ibd")], ignore_index=True)
    _write_csv(metrics, out / "c1_metrics.csv")

    # 8. final model (needed for the secondary contrasts)
    final_ibd = final_model_record(ibd, rs_ibd, run_log, "ibd")
    final_all = final_model_record(allp, rs_all, run_log, "all")
    final_ibd["descriptive_pick_on_all_population"] = {
        "model_id": final_all["model_id"], "oof_mae": final_all["oof_mae"],
        "selected_by_tiebreak": final_all["selected_by_tiebreak"],
        "candidates_within_band": final_all["candidates_within_band"]}
    safe_json_dump(final_ibd, fm_path)

    # 2. contrasts
    changed, unchanged, p4_breakdown = medication_change_split(dev)
    p4 = ibd.restrict(unchanged, "p4_229")
    rs_p4 = p4.resampler(cache)
    arms_present = [a for a in ARMS if f"{a}__nested" in ibd.models]
    rows: list[dict[str, Any]] = []
    boots_store: dict[str, dict[tuple[str, bool], np.ndarray]] = {}
    notes: list[str] = []
    for set_name, population, oof, rs in (("primary_ibd", "ibd", ibd, rs_ibd), ("all", "all", allp, rs_all),
                                          ("lloq", "ibd", lq, rs_lq), ("p4_229", "ibd", p4, rs_p4)):
        r, b = contrast_rows(oof, rs, set_name, population, CONFIRMATORY, "confirmatory", holm=True)
        rows += r
        boots_store[set_name] = b
        if set_name in ("primary_ibd", "all"):
            fid = final_ibd["model_id"]
            sec, n = secondary_specs(fid, arms_present)
            notes += [f"[{set_name}] {x}" for x in n]
            r2, _ = contrast_rows(oof, rs, set_name, population, sec, "secondary", holm=False)
            rows += r2
    contrasts = pd.DataFrame(rows)
    _write_csv(contrasts, out / "c1_contrasts.csv")

    # 3. MDE
    mde = []
    for set_name, population in (("primary_ibd", "ibd"), ("all", "all")):
        mde += mde_rows(boots_store[set_name], contrasts[contrasts["set"] == set_name], population, set_name)
    _write_csv(pd.DataFrame(mde), out / "c1_mde.csv")

    # 4. RQ1b
    rq1b_json: dict[str, Any] = {}
    dc_all: list[dict[str, Any]] = []
    for population, oof in (("ibd", ibd), ("all", allp)):
        res, dc = rq1b(prob, oof, population, cache)
        rq1b_json[population] = res
        dc_all += dc
    safe_json_dump(rq1b_json, out / "c1_rq1b.json")
    _write_csv(pd.DataFrame(dc_all), out / "c1_decision_curves.csv")

    # 5. RQ1c
    montreal = load_montreal(set(dev["participant_id"]), cfg_path)
    strata = rq1c(ibd, dev, montreal, cache)
    _write_csv(strata, out / "c1_rq1c_strata.csv")

    # 6. RQ1d
    d_tbl = pd.concat([rq1d(ibd, prob, "ibd", cache), rq1d(allp, prob, "all", cache)], ignore_index=True)
    _write_csv(d_tbl, out / "c1_rq1d.csv")

    # 7. informative testing
    info = informative_testing(load_dev_visit_store(set(dev["participant_id"]), cfg_path))
    safe_json_dump(info, out / "c1_informative_testing.json")

    summary = {
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "seed": SEED, "B": B, "environment": environment(),
        "populations": {"ibd": {"pairs": 286, "participants": 56}, "all": {"pairs": 371, "participants": 75}},
        "p4_breakdown": p4_breakdown, "final_model": {k: final_ibd[k] for k in
                                                       ("model_id", "oof_mae", "bootstrap_ci_95", "selected_by_tiebreak")},
        "final_model_on_all_descriptive": final_ibd["descriptive_pick_on_all_population"],
        "confirmatory_wins": {s: contrasts[(contrasts["set"] == s) & (contrasts["tier"] == "confirmatory")
                                           & (~contrasts["weighted_1_over_mp"])].set_index("contrast")["win"].to_dict()
                              for s in ("primary_ibd", "all", "lloq", "p4_229")},
        "cd_montreal_participants": cd_montreal_missing_note(dev, montreal),
        "notes": notes,
        "outputs": sorted(["c1_metrics.csv", "c1_contrasts.csv", "c1_mde.csv", "c1_rq1b.json",
                           "c1_decision_curves.csv", "c1_rq1c_strata.csv", "c1_rq1d.csv",
                           "c1_informative_testing.json", "c1_analysis_summary.json"]),
    }
    safe_json_dump(summary, out / "c1_analysis_summary.json")
    summary["wall_seconds"] = round(time.perf_counter() - t0, 2)
    return summary


def main(argv: Sequence[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="C1 v2 development analyses from the stored OOF tables")
    ap.add_argument("--cfg", default=None)
    ap.add_argument("--reports-root", default=None, help="folder holding primary/ and sens_lloq/")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--final-model-path", default=None)
    ap.add_argument("--B", type=int, default=B_DEFAULT)
    a = ap.parse_args(argv)
    s = run_analysis(a.cfg, a.reports_root, a.out_dir, a.final_model_path, a.B)
    print(f"done in {s['wall_seconds']} s; final model {s['final_model']['model_id']}")


if __name__ == "__main__":
    main()
