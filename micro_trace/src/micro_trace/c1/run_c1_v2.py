"""C1 v2 runner core (Amendment 1 section 4): baselines, four primary families, nested family
selection, pooled OOF output, participant-cluster bootstrap and Holm utilities.

Secondary RF / MicroTrace-Attn and the Platt residual-probability pipeline are NOT here (T-3.1b).

Test-set seal: `load_dev_pairs` is the ONLY function that reads the cohort tables. It keeps the
development rows immediately and asserts that no test participant remains.

Feature-cache note: `C1ArmTransformer` keeps an explicit in-process cache keyed by the sorted
training row index set (fit) and by (fit key, requested row set) (transform). A cache hit returns
exactly what a refit would produce (the feature pipeline is deterministic and fitted on those rows
only); the cache only avoids refitting the identical transformer for every grid point of a split.
"""

from __future__ import annotations

import argparse
import hashlib
import logging
import time
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet, LinearRegression, QuantileRegressor
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from micro_trace.c1.features import (
    C1FeaturePipeline,
    default_guilds_cfg,
    load_and_align_omics_tables,
)
from micro_trace.c1.models import load_cached_visit_store
from micro_trace.loading import resolve_project_paths, safe_json_dump

logger = logging.getLogger("micro_trace.c1.run_c1_v2")

SEED = 42
N_OUTER_FOLDS = 5
INNER_SPLITS = 3
TIE_BAND = 0.002

ARMS: tuple[str, ...] = ("M1", "M1+seq", "M1_traj", "M2", "M3", "M4", "M5")
BASELINES: tuple[str, ...] = (
    "B0", "Persistence", "LAD_AR1", "OLS_AR1", "LAD_AR1_horizon", "OLS_AR1_horizon",
)
# Simpler -> more complex (Amendment 4.4)
FAMILIES: tuple[str, ...] = ("ElasticNet", "QuantileRegressor(0.5)", "HGB-L2", "HGB-L1")
# Amendment 4.10 arm order; M2 and M3 share a rank (tie -> fewer features)
COMPLEXITY_RANK: dict[str, int] = {
    "B0": 0, "Persistence": 1, "LAD_AR1": 2, "OLS_AR1": 3, "LAD_AR1_horizon": 4,
    "OLS_AR1_horizon": 5, "M1": 6, "M1+seq": 7, "M1_traj": 8, "M2": 9, "M3": 9, "M4": 10, "M5": 11,
}
EN_L1_RATIOS = [0.1, 0.5, 0.7, 0.9, 0.95, 1.0]
ALPHA_GRID = np.logspace(-4, 0, 13)

EXPECTED_DEV = {
    "ibd": {"pairs": 286, "participants": 56,
            "fold_participants": [12, 11, 11, 11, 11], "fold_pairs": [50, 50, 67, 57, 62]},
    "all": {"pairs": 371, "participants": 75,
            "fold_participants": [15, 15, 15, 15, 15], "fold_pairs": None},
}

OOF_COLUMNS = [
    "pair_id", "participant_id", "population", "fold", "model_id", "arm", "family", "selection",
    "y_index", "y_true", "prediction", "delta_true", "delta_pred",
]


# ==============================================================================
# 1. Data loading (the only reader of the cohort tables)
# ==============================================================================

def _validate_dev_frame(dev: pd.DataFrame, test_ids: set[str], population: str) -> None:
    """Counts, fold structure and test-participant exclusion for an already-filtered dev frame."""
    leaked = sorted(set(dev["participant_id"].astype(str)) & test_ids)
    if leaked:
        raise AssertionError(f"Test participants present in the development frame: {leaked}")
    exp = EXPECTED_DEV[population]
    if len(dev) != exp["pairs"] or dev["participant_id"].nunique() != exp["participants"]:
        raise AssertionError(
            f"{population}: expected {exp['pairs']} pairs / {exp['participants']} participants, "
            f"got {len(dev)} / {dev['participant_id'].nunique()}"
        )
    if dev["cv_fold"].isna().any():
        raise AssertionError("cv_fold has missing values in the development frame")
    folds = sorted(dev["cv_fold"].astype(int).unique().tolist())
    if folds != list(range(N_OUTER_FOLDS)):
        raise AssertionError(f"Expected outer folds 0..4, got {folds}")
    n_part = [int(dev.loc[dev["cv_fold"] == k, "participant_id"].nunique()) for k in folds]
    if n_part != exp["fold_participants"]:
        raise AssertionError(f"{population}: fold participant counts {n_part} != {exp['fold_participants']}")
    if exp["fold_pairs"] is not None:
        n_pairs = [int((dev["cv_fold"] == k).sum()) for k in folds]
        if n_pairs != exp["fold_pairs"]:
            raise AssertionError(f"{population}: fold pair counts {n_pairs} != {exp['fold_pairs']}")
    if dev["pair_id"].duplicated().any():
        raise AssertionError("pair_id is not unique")


def load_dev_pairs(cfg_path: str | Path | None = None, population: str = "ibd") -> pd.DataFrame:
    """Development consecutive pairs for `population` ("ibd" = CD+UC, "all" = incl. nonIBD).

    The ONLY reader of the cohort. Non-development rows are dropped immediately after reading and
    never inspected; the frozen split audit is used only to assert no test participant remains.
    """
    if population not in EXPECTED_DEV:
        raise ValueError(f"population must be one of {sorted(EXPECTED_DEV)}, got {population!r}")
    paths = resolve_project_paths(cfg_path, strict=True)
    raw = pd.read_csv(paths.c1_reports_dir / "c1_cohort_consecutive_0d.csv")
    dev = raw.loc[raw["partition"] == "dev"].copy()
    del raw
    audit = pd.read_csv(paths.c1_reports_dir / "split_audit_80_20.csv", usecols=["participant_id", "partition"])
    test_ids = set(audit.loc[audit["partition"] == "test", "participant_id"].astype(str))
    del audit
    if population == "ibd":
        dev = dev.loc[dev["diagnosis"].isin(["CD", "UC"])]
    dev = dev.reset_index(drop=True)
    dev["participant_id"] = dev["participant_id"].astype(str)
    _validate_dev_frame(dev, test_ids, population)
    dev["cv_fold"] = dev["cv_fold"].astype(int)
    _targets(dev)
    return dev


def _targets(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(y_index, y_next, delta); missing or non-finite values raise."""
    for col in ("index_log10_fc_same_day", "future_log10_fc_plus_1"):
        if col not in df.columns:
            raise ValueError(f"Missing required column '{col}'")
    y_index = pd.to_numeric(df["index_log10_fc_same_day"], errors="coerce").to_numpy(dtype=np.float64)
    y_next = pd.to_numeric(df["future_log10_fc_plus_1"], errors="coerce").to_numpy(dtype=np.float64)
    if not (np.isfinite(y_index).all() and np.isfinite(y_next).all()):
        raise ValueError("Missing or non-finite index/next log10(FC+1) values")
    return y_index, y_next, y_next - y_index


# ==============================================================================
# 2. Baselines
# ==============================================================================

def _finite(df: pd.DataFrame, col: str) -> np.ndarray:
    if col not in df.columns:
        raise ValueError(f"Missing required column '{col}'")
    v = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=np.float64)
    if not np.isfinite(v).all():
        raise ValueError(f"Column '{col}' has missing or non-finite values")
    return v


def _horizon_design(y_index: np.ndarray, elapsed_days: np.ndarray) -> np.ndarray:
    h = np.log1p(np.asarray(elapsed_days, dtype=np.float64))
    return np.column_stack([y_index, h, y_index * h])


def fit_predict_baseline(
    name: str, train: pd.DataFrame, valid: pd.DataFrame,
) -> np.ndarray:
    """Fit `name` on `train` rows only and return y_hat_next for `valid` rows (Amendment 4.2)."""
    ti, tn, _ = _targets(train)
    vi, _, _ = _targets(valid)
    if name == "B0":
        return np.full(len(valid), float(np.mean(tn)))
    if name == "Persistence":
        return vi.copy()
    specs = {"LAD_AR1": ("LAD", False), "OLS_AR1": ("OLS", False),
             "LAD_AR1_horizon": ("LAD", True), "OLS_AR1_horizon": ("OLS", True)}
    if name not in specs:
        raise ValueError(f"Unknown baseline: {name}")
    kind, horizon = specs[name]
    if not horizon:
        Xt, Xv = ti.reshape(-1, 1), vi.reshape(-1, 1)
    else:
        Xt = _horizon_design(ti, _finite(train, "elapsed_days"))
        Xv = _horizon_design(vi, _finite(valid, "elapsed_days"))
    model = (
        QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs") if kind == "LAD" else LinearRegression()
    )
    model.fit(Xt, tn)
    return np.asarray(model.predict(Xv), dtype=np.float64)


# ==============================================================================
# 3. Splits and index-based feature transformers
# ==============================================================================

def grouped_splits(
    groups: np.ndarray, n_splits: int = INNER_SPLITS, level: str = "inner",
    log: list | None = None, context: dict | None = None,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Participant-grouped GroupKFold splits (positions into `groups`); n_splits = min(n, n_unique)."""
    groups = np.asarray(groups)
    n_unique = len(np.unique(groups))
    if n_unique < 2:
        raise ValueError("Grouped splitting needs at least 2 participants")
    k = min(n_splits, n_unique)
    splits = [(tr, va) for tr, va in GroupKFold(n_splits=k).split(np.zeros(len(groups)), groups=groups)]
    if log is not None:
        for tr, va in splits:
            log.append({
                "level": level, **(context or {}),
                "train_participants": frozenset(groups[tr].tolist()),
                "val_participants": frozenset(groups[va].tolist()),
            })
    return splits


def _rows_key(rows: np.ndarray) -> str:
    return hashlib.sha1(np.ascontiguousarray(np.sort(rows).astype(np.int64)).tobytes()).hexdigest()


class _IndexTransformer(TransformerMixin, BaseEstimator):
    """Base: input X is a column of row indices into a lookup table; subclasses build features."""

    def __sklearn_clone__(self):  # share (not copy) the large lookup data and the cache
        return type(self)(**self.get_params(deep=False))

    @staticmethod
    def _rows(X: Any) -> np.ndarray:
        rows = np.asarray(X)
        if rows.ndim != 2 or rows.shape[1] != 1:
            raise ValueError("Index transformer expects an (n, 1) array of row indices")
        return rows[:, 0].astype(np.int64)

    def get_feature_names_out(self, input_features=None):
        return np.asarray(self.feature_names_out_, dtype=object)


class C1ArmTransformer(_IndexTransformer):
    """Fits a fresh `C1FeaturePipeline` on the given training rows only; returns unscaled features."""

    def __init__(self, arm, visit_store_df, omics_dict, pairs_lookup, ibd_only=True, guilds_cfg=None,
                 pipeline_cls=C1FeaturePipeline, cache=None):
        self.arm = arm
        self.visit_store_df = visit_store_df
        self.omics_dict = omics_dict
        self.pairs_lookup = pairs_lookup
        self.ibd_only = ibd_only
        self.guilds_cfg = guilds_cfg
        self.pipeline_cls = pipeline_cls
        self.cache = cache

    def fit(self, X, y=None):
        rows = self._rows(X)
        key = (self.arm, bool(self.ibd_only), _rows_key(rows))
        hit = None if self.cache is None else self.cache.get(("fit",) + key)
        if hit is None:
            pipe = self.pipeline_cls(arm=self.arm, ibd_only=self.ibd_only, guilds_cfg=self.guilds_cfg)
            pipe.fit(self.pairs_lookup.iloc[rows], self.visit_store_df, self.omics_dict)
            hit = pipe
            if self.cache is not None:
                self.cache[("fit",) + key] = pipe
        self.pipe_ = hit
        self.fit_key_ = key
        self.feature_names_out_ = list(getattr(hit, "feature_names_", []))
        return self

    def transform(self, X):
        rows = self._rows(X)
        tkey = ("tf",) + self.fit_key_ + (hashlib.sha1(rows.tobytes()).hexdigest(),)
        hit = None if self.cache is None else self.cache.get(tkey)
        if hit is None:
            hit, names = self.pipe_.transform(self.pairs_lookup.iloc[rows], self.visit_store_df, self.omics_dict,
                                              standardize=False)
            hit = np.asarray(hit, dtype=np.float64)
            self.feature_names_out_ = list(names)
            if self.cache is not None:
                self.cache[tkey] = hit
        return hit


class MatrixArmTransformer(_IndexTransformer):
    """Test/synthetic transformer: features are columns of the lookup table (no fitting)."""

    def __init__(self, pairs_lookup, columns, fit_log=None):
        self.pairs_lookup = pairs_lookup
        self.columns = columns
        self.fit_log = fit_log

    def fit(self, X, y=None):
        rows = self._rows(X)
        if self.fit_log is not None:
            self.fit_log.append(frozenset(self.pairs_lookup["participant_id"].iloc[rows].tolist()))
        self.feature_names_out_ = list(self.columns)
        return self

    def transform(self, X):
        return self.pairs_lookup.iloc[self._rows(X)][list(self.columns)].to_numpy(dtype=np.float64)


# ==============================================================================
# 4. Primary families
# ==============================================================================

def build_family_search(
    family: str, transformer: BaseEstimator, inner_splits: list, outer_fold: int,
) -> BaseEstimator:
    """Unfitted estimator for `family` (GridSearchCV for ElasticNet / QuantileRegressor, a Pipeline for HGB)."""
    feats = ("features", transformer)
    if family == "ElasticNet":
        pipe = Pipeline([feats, ("scaler", StandardScaler()), ("model", ElasticNet(max_iter=5000))])
        return GridSearchCV(
            pipe, {"model__l1_ratio": EN_L1_RATIOS, "model__alpha": ALPHA_GRID},
            scoring="neg_mean_squared_error", cv=inner_splits, refit=True, n_jobs=1, error_score="raise",
        )
    if family == "QuantileRegressor(0.5)":
        pipe = Pipeline([feats, ("scaler", StandardScaler()),
                         ("model", QuantileRegressor(quantile=0.5, solver="highs"))])
        return GridSearchCV(
            pipe, {"model__alpha": ALPHA_GRID},
            scoring="neg_mean_absolute_error", cv=inner_splits, refit=True, n_jobs=1, error_score="raise",
        )
    if family in ("HGB-L2", "HGB-L1"):
        loss = "squared_error" if family == "HGB-L2" else "absolute_error"
        model = HistGradientBoostingRegressor(
            loss=loss, max_iter=120, max_depth=5, learning_rate=0.05, min_samples_leaf=20,
            l2_regularization=1.0, random_state=SEED + outer_fold,
        )
        return Pipeline([feats, ("scaler", "passthrough"), ("model", model)])
    raise ValueError(f"Unknown family: {family}")


def _best_params(fitted: BaseEstimator) -> dict[str, float]:
    if isinstance(fitted, GridSearchCV):
        return {k.split("__", 1)[1]: float(v) for k, v in fitted.best_params_.items()}
    return {}


def fit_predict_family(
    family: str, rows_fit: np.ndarray, rows_pred: np.ndarray, groups: np.ndarray, delta: np.ndarray,
    make_transformer: Callable[[], BaseEstimator], outer_fold: int,
    split_log: list | None = None, log_context: dict | None = None,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Fit the family (with its inner grouped search) on `rows_fit`; predict delta for `rows_pred`."""
    inner = grouped_splits(groups[rows_fit], INNER_SPLITS, "inner", split_log, log_context)
    est = build_family_search(family, make_transformer(), inner, outer_fold)
    with warnings.catch_warnings():
        # ElasticNet at the smallest alphas may not reach tol in 5000 iterations; expected in the grid.
        warnings.simplefilter("ignore", ConvergenceWarning)
        est.fit(rows_fit.reshape(-1, 1), delta[rows_fit])
        pred = est.predict(rows_pred.reshape(-1, 1))
    fitted_pipe = est.best_estimator_ if isinstance(est, GridSearchCV) else est
    info = {
        "best_params": _best_params(est),
        "n_features": len(fitted_pipe.named_steps["features"].feature_names_out_),
    }
    return np.asarray(pred, dtype=np.float64), info


def choose_family(middle_maes: dict[str, float], tol: float = TIE_BAND) -> str:
    """Lowest middle-OOF MAE; ties within `min + tol` go to the simpler family (FAMILIES order)."""
    if set(middle_maes) != set(FAMILIES):
        raise ValueError(f"middle_maes must cover exactly {FAMILIES}")
    best = min(middle_maes.values())
    for fam in FAMILIES:
        if middle_maes[fam] <= best + tol:
            return fam
    raise RuntimeError("unreachable")  # the minimiser always satisfies the band


# ==============================================================================
# 5. Nested family selection
# ==============================================================================

def run_outer_fold(
    arm: str, dev_pairs: pd.DataFrame, outer_fold: int, make_transformer: Callable[[], BaseEstimator],
    families: Sequence[str] = FAMILIES, split_log: list | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """One outer fold of arm `arm`: middle-CV family choice, refit, outer prediction, fixed-family preds.

    Returns (OOF rows for the nested procedure and for every fixed family, record).
    """
    if tuple(families) != FAMILIES:
        raise ValueError("Nested selection requires all four primary families")
    t0 = time.perf_counter()
    y_index, y_next, delta = _targets(dev_pairs)
    groups = dev_pairs["participant_id"].to_numpy()
    fold_of = dev_pairs["cv_fold"].to_numpy()
    rows_train = np.flatnonzero(fold_of != outer_fold)
    rows_val = np.flatnonzero(fold_of == outer_fold)
    if len(rows_val) == 0:
        raise ValueError(f"Outer fold {outer_fold} has no rows")
    ctx = {"arm": arm, "outer_fold": outer_fold}

    # Middle CV: per-family pooled OOF MAE on the outer-training rows
    mid = grouped_splits(groups[rows_train], INNER_SPLITS, "middle", split_log, ctx)
    mid_err: dict[str, list[np.ndarray]] = {f: [] for f in FAMILIES}
    for m, (tr, va) in enumerate(mid):
        for fam in FAMILIES:
            pred, _ = fit_predict_family(
                fam, rows_train[tr], rows_train[va], groups, delta, make_transformer, outer_fold,
                split_log, {**ctx, "middle": m},
            )
            mid_err[fam].append(np.abs(delta[rows_train[va]] - pred))
    middle_maes = {f: float(np.mean(np.concatenate(mid_err[f]))) for f in FAMILIES}
    chosen = choose_family(middle_maes)

    # Fixed-family fits on the whole outer-training fold; the nested prediction IS the chosen family's
    fixed_pred: dict[str, np.ndarray] = {}
    infos: dict[str, dict[str, Any]] = {}
    for fam in FAMILIES:
        fixed_pred[fam], infos[fam] = fit_predict_family(
            fam, rows_train, rows_val, groups, delta, make_transformer, outer_fold, split_log, {**ctx, "refit": fam},
        )

    def table(model_id: str, family: Any, selection: str, dpred: np.ndarray) -> pd.DataFrame:
        sub = dev_pairs.iloc[rows_val]
        return pd.DataFrame({
            "pair_id": sub["pair_id"].to_numpy(), "participant_id": sub["participant_id"].to_numpy(),
            "population": np.nan, "fold": outer_fold, "model_id": model_id, "arm": arm,
            "family": family, "selection": selection, "y_index": y_index[rows_val],
            "y_true": y_next[rows_val], "prediction": y_index[rows_val] + dpred,
            "delta_true": delta[rows_val], "delta_pred": dpred,
        })

    parts = [table(f"{arm}__nested", chosen, "nested", fixed_pred[chosen])]
    parts += [table(f"{arm}__{fam}", fam, "fixed", fixed_pred[fam]) for fam in FAMILIES]
    record = {
        "arm": arm, "outer_fold": outer_fold, "chosen_family": chosen, "middle_mae": middle_maes,
        "best_params": {f: infos[f]["best_params"] for f in FAMILIES},
        "n_features": infos[FAMILIES[0]]["n_features"],
        "n_train_pairs": int(len(rows_train)), "n_val_pairs": int(len(rows_val)),
        "wall_seconds": round(time.perf_counter() - t0, 2),
    }
    return pd.concat(parts, ignore_index=True), record


def run_nested_arm(
    arm: str, dev_pairs: pd.DataFrame, make_transformer: Callable[[], BaseEstimator],
    outer_folds: Sequence[int] | None = None, split_log: list | None = None,
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Nested family selection for `arm` over the frozen outer folds (all, or the listed subset)."""
    folds = sorted(dev_pairs["cv_fold"].unique().tolist()) if outer_folds is None else list(outer_folds)
    tables, records = [], []
    for k in folds:
        t, r = run_outer_fold(arm, dev_pairs, int(k), make_transformer, split_log=split_log)
        tables.append(t)
        records.append(r)
    return pd.concat(tables, ignore_index=True), records


def baseline_oof(dev_pairs: pd.DataFrame, outer_folds: Sequence[int] | None = None) -> pd.DataFrame:
    """OOF rows for all six baselines (fit on outer-training rows, predict the outer fold)."""
    y_index, y_next, delta = _targets(dev_pairs)
    folds = sorted(dev_pairs["cv_fold"].unique().tolist()) if outer_folds is None else list(outer_folds)
    parts = []
    for k in folds:
        tr = dev_pairs.loc[dev_pairs["cv_fold"] != k]
        va_pos = np.flatnonzero((dev_pairs["cv_fold"] == k).to_numpy())
        va = dev_pairs.iloc[va_pos]
        for name in BASELINES:
            yhat = fit_predict_baseline(name, tr, va)
            parts.append(pd.DataFrame({
                "pair_id": va["pair_id"].to_numpy(), "participant_id": va["participant_id"].to_numpy(),
                "population": np.nan, "fold": int(k), "model_id": name, "arm": "baseline", "family": name,
                "selection": "baseline", "y_index": y_index[va_pos], "y_true": y_next[va_pos],
                "prediction": yhat, "delta_true": delta[va_pos], "delta_pred": yhat - y_index[va_pos],
            }))
    return pd.concat(parts, ignore_index=True)


# ==============================================================================
# 6. Metrics
# ==============================================================================

def _fc(y: np.ndarray) -> np.ndarray:
    return 10.0 ** np.asarray(y, dtype=np.float64) - 1.0


def pooled_mae(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    return float(np.mean(np.abs(np.asarray(y_true, dtype=np.float64) - np.asarray(y_pred, dtype=np.float64))))


def weighted_mae(participant_id: Sequence, y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Pooled MAE with weights 1/m_p (m_p = evaluated pairs of the participant), normalised to sum 1."""
    pid = pd.Series(np.asarray(participant_id).astype(str))
    m = pid.map(pid.value_counts()).to_numpy(dtype=np.float64)
    w = 1.0 / m
    err = np.abs(np.asarray(y_true, dtype=np.float64) - np.asarray(y_pred, dtype=np.float64))
    return float(np.sum(w * err) / np.sum(w))


def class_agreement(y_true: np.ndarray, y_pred: np.ndarray, edges_ugg: Sequence[float]) -> dict[str, Any]:
    """Agreement of FC classes (ug/g edges; class i = [edge_{i-1}, edge_i)); returns accuracy + confusion."""
    e = np.asarray(edges_ugg, dtype=np.float64)
    ct = np.searchsorted(e, _fc(y_true), side="right")
    cp = np.searchsorted(e, _fc(y_pred), side="right")
    k = len(e) + 1
    conf = np.zeros((k, k), dtype=int)
    np.add.at(conf, (ct, cp), 1)
    return {"accuracy": float(np.mean(ct == cp)), "confusion_true_by_pred": conf.tolist()}


def oof_metrics(oof: pd.DataFrame) -> dict[str, Any]:
    """Reported C1 metrics for ONE model's OOF rows (Amendment 4.9)."""
    yt = oof["y_true"].to_numpy(dtype=np.float64)
    yp = oof["prediction"].to_numpy(dtype=np.float64)
    sse = float(np.sum((yt - yp) ** 2))
    sst = float(np.sum((yt - yt.mean()) ** 2))
    return {
        "n_pairs": int(len(oof)), "n_participants": int(oof["participant_id"].nunique()),
        "mae": pooled_mae(yt, yp),
        "mae_weighted_1_over_mp": weighted_mae(oof["participant_id"].to_numpy(), yt, yp),
        "rmse": float(np.sqrt(np.mean((yt - yp) ** 2))),
        "r2": 1.0 - sse / sst,
        "median_ae_ugg": float(np.median(np.abs(_fc(yt) - _fc(yp)))),
        "agreement_3class": class_agreement(yt, yp, (50.0, 250.0)),
        "agreement_4class_descriptive": class_agreement(yt, yp, (50.0, 150.0, 250.0)),
    }


# ==============================================================================
# 7. Inference: participant-cluster bootstrap, Holm, <10 rule
# ==============================================================================

class ClusterBootstrap:
    """Participant resample indices drawn once (seeded) and reused for every paired contrast."""

    def __init__(self, participants: Sequence, B: int = 2000, seed: int = SEED):
        self.participants = sorted({str(p) for p in participants})
        self.B = int(B)
        g = len(self.participants)
        self.draws = np.random.default_rng(seed).integers(0, g, size=(self.B, g))

    def _per_participant(self, oof_ref: pd.DataFrame, oof_cand: pd.DataFrame):
        a = oof_ref.sort_values("pair_id").reset_index(drop=True)
        b = oof_cand.sort_values("pair_id").reset_index(drop=True)
        if not (a["pair_id"].to_numpy() == b["pair_id"].to_numpy()).all():
            raise ValueError("Paired contrast needs identical pair sets")
        if not np.allclose(a["y_true"].to_numpy(), b["y_true"].to_numpy(), rtol=0, atol=1e-12):
            raise ValueError("Paired contrast needs identical y_true")
        if (a["participant_id"].astype(str).to_numpy() != b["participant_id"].astype(str).to_numpy()).any():
            raise ValueError("Paired contrast needs identical participants per pair")
        pid = a["participant_id"].astype(str)
        if sorted(pid.unique()) != self.participants:
            raise ValueError("OOF participants differ from the bootstrap participant universe")
        ea = (a["y_true"] - a["prediction"]).abs()
        eb = (b["y_true"] - b["prediction"]).abs()
        grp = pd.DataFrame({"p": pid, "ea": ea, "eb": eb}).groupby("p", sort=True)
        n = grp.size().to_numpy(dtype=np.float64)
        return grp["ea"].sum().to_numpy(), grp["eb"].sum().to_numpy(), n

    def contrast(self, oof_ref: pd.DataFrame, oof_cand: pd.DataFrame, weighted: bool = False) -> dict[str, float]:
        """Delta MAE = MAE_ref - MAE_cand (positive favours the candidate)."""
        sa, sb, n = self._per_participant(oof_ref, oof_cand)
        if weighted:  # 1/m_p weights: each participant contributes its own mean error, weight 1
            sa, sb, n = sa / n, sb / n, np.ones_like(n)
        point = (sa.sum() - sb.sum()) / n.sum()
        d = self.draws
        boot = (sa[d].sum(axis=1) - sb[d].sum(axis=1)) / n[d].sum(axis=1)
        lo, hi = np.percentile(boot, [2.5, 97.5])
        p = min(1.0, 2.0 * min(float(np.mean(boot <= 0)), float(np.mean(boot >= 0))))
        return {"delta_mae": float(point), "ci_low": float(lo), "ci_high": float(hi), "p": float(p),
                "B": self.B, "n_participants": len(self.participants)}


def participant_cluster_bootstrap(
    oof_ref: pd.DataFrame, oof_cand: pd.DataFrame, B: int = 2000, seed: int = SEED,
    weighted: bool = False, boot: ClusterBootstrap | None = None,
) -> dict[str, float]:
    """Paired participant-cluster bootstrap of Delta MAE = MAE_ref - MAE_cand (Amendment 4.9)."""
    boot = boot or ClusterBootstrap(oof_ref["participant_id"], B=B, seed=seed)
    return boot.contrast(oof_ref, oof_cand, weighted=weighted)


def holm_adjust(pvals: Sequence[float]) -> list[float]:
    """Holm step-down adjusted p-values, returned in the input order."""
    p = np.asarray(pvals, dtype=np.float64)
    m = len(p)
    order = np.argsort(p, kind="stable")
    adj = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p[idx]))
        adj[idx] = running
    return adj.tolist()


def stratum_ci_allowed(n_participants: int, n_events: int | None = None) -> bool:
    """`<10` stratum rule: no bootstrap CI when participants < 10 or events < 10."""
    if n_participants < 10:
        return False
    return not (n_events is not None and n_events < 10)


# ==============================================================================
# 8. Final-model selection rule (Amendment 4.10)
# ==============================================================================

def select_final_model(candidates: Sequence[dict[str, Any]], tol: float = TIE_BAND) -> dict[str, Any]:
    """candidates: dicts with `name`, `oof_mae` and (for M2/M3 ties) `n_features`."""
    names = [c["name"] for c in candidates]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate candidate names")
    unknown = sorted(set(names) - set(COMPLEXITY_RANK))
    if unknown:
        raise ValueError(f"Ineligible or unknown candidates: {unknown}")
    best = min(c["oof_mae"] for c in candidates)
    band = [c for c in candidates if c["oof_mae"] <= best + tol]
    top_rank = min(COMPLEXITY_RANK[c["name"]] for c in band)
    tied = [c for c in band if COMPLEXITY_RANK[c["name"]] == top_rank]
    if len(tied) > 1:
        if any(c.get("n_features") is None for c in tied):
            raise ValueError("M2/M3 tie within the band needs n_features for both candidates")
        tied = sorted(tied, key=lambda c: (c["n_features"], c["name"]))
    chosen = tied[0]
    return {"selected": chosen["name"], "min_oof_mae": float(best), "band": sorted(c["name"] for c in band)}


# ==============================================================================
# 9. Orchestration and CLI
# ==============================================================================

@dataclass
class FeatureContext:
    visit_store_df: pd.DataFrame
    omics_dict: dict[str, pd.DataFrame]
    guilds_cfg: dict[str, Any]


def load_feature_context(cfg_path: str | Path | None, dev_pairs: pd.DataFrame) -> FeatureContext:
    """Cached omics tables and the visit store restricted to the development participants."""
    paths = resolve_project_paths(cfg_path, strict=True)
    store = load_cached_visit_store(paths.processed_c1_dir)
    store["participant_id"] = store["participant_id"].astype(str)
    store = store.loc[store["participant_id"].isin(set(dev_pairs["participant_id"]))].reset_index(drop=True)
    omics = load_and_align_omics_tables(paths.config_path, cache_dir=paths.processed_c1_dir)
    return FeatureContext(store, omics, default_guilds_cfg())


def _task(arm: str, population: str, fold: int, dev_pairs: pd.DataFrame, ctx: FeatureContext):
    cache: dict = {}
    ibd_only = population == "ibd"

    def make() -> BaseEstimator:
        return C1ArmTransformer(arm, ctx.visit_store_df, ctx.omics_dict, dev_pairs, ibd_only=ibd_only,
                                guilds_cfg=ctx.guilds_cfg, cache=cache)

    table, record = run_outer_fold(arm, dev_pairs, fold, make)
    table["population"] = population
    record["population"] = population
    return table, record


def run_c1_v2(
    cfg_path: str | Path | None = None, populations: Sequence[str] = ("ibd", "all"),
    arms: Sequence[str] = ARMS, max_outer_folds: int | None = None, n_jobs: int = 1,
    out_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Run baselines + nested arms; write the pooled OOF table and the run log."""
    bad = sorted(set(arms) - set(ARMS))
    if bad:
        raise ValueError(f"Unknown arms: {bad}")
    paths = resolve_project_paths(cfg_path, strict=True)
    out = Path(out_dir) if out_dir is not None else paths.repo_root / "micro_trace" / "reports" / "c1_v2"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    tables: list[pd.DataFrame] = []
    records: list[dict[str, Any]] = []
    for pop in populations:
        dev = load_dev_pairs(cfg_path, pop)
        folds = list(range(N_OUTER_FOLDS if max_outer_folds is None else max_outer_folds))
        base = baseline_oof(dev, folds)
        base["population"] = pop
        tables.append(base)
        ctx = load_feature_context(cfg_path, dev)
        jobs = [(arm, pop, k) for arm in arms for k in folds]
        results = Parallel(n_jobs=n_jobs)(delayed(_task)(a, pop, k, dev, ctx) for a, pop, k in jobs)
        for table, record in results:
            tables.append(table)
            records.append(record)
    oof = pd.concat(tables, ignore_index=True)[OOF_COLUMNS]
    oof = oof.sort_values(["population", "model_id", "fold", "pair_id"], kind="stable").reset_index(drop=True)
    records.sort(key=lambda r: (r["population"], r["arm"], r["outer_fold"]))
    oof.to_csv(out / "c1_oof_predictions.csv.gz", index=False, float_format="%.12g",
               compression={"method": "gzip", "mtime": 0})
    metrics = {
        f"{pop}|{mid}": oof_metrics(g)
        for (pop, mid), g in oof.groupby(["population", "model_id"], sort=True)
    }
    log = {
        "seed": SEED, "populations": list(populations), "arms": list(arms), "max_outer_folds": max_outer_folds,
        "n_jobs": n_jobs, "tie_band": TIE_BAND, "records": records, "metrics_pooled_oof": metrics,
        "n_oof_rows": int(len(oof)), "wall_seconds": round(time.perf_counter() - t0, 2),
    }
    safe_json_dump(log, out / "c1_v2_run_log.json", indent=2)
    return log


def main(argv: Sequence[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="C1 v2 runner core (Amendment 1 section 4)")
    ap.add_argument("--populations", nargs="+", default=["ibd", "all"], choices=["ibd", "all"])
    ap.add_argument("--arms", nargs="+", default=list(ARMS))
    ap.add_argument("--max-outer-folds", type=int, default=None)
    ap.add_argument("--n-jobs", type=int, default=1)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--cfg", default=None)
    a = ap.parse_args(argv)
    log = run_c1_v2(a.cfg, a.populations, a.arms, a.max_outer_folds, a.n_jobs, a.out_dir)
    print(f"done: {log['n_oof_rows']} OOF rows in {log['wall_seconds']} s")


if __name__ == "__main__":
    main()
