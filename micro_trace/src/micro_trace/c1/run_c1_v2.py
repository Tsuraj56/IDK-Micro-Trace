"""C1 v2 runner core (Amendment 1 section 4): baselines, four primary families, nested family
selection, pooled OOF output, participant-cluster bootstrap and Holm utilities.

Also here (T-3.1b): descriptive secondary comparisons (RandomForest, MicroTrace-Attn on M1_traj / M5;
never eligible for final-model selection) and the unified residual-to-probability pipeline with Platt
calibration (Amendment 4.5, 4.6). torch is imported only inside the MicroTrace-Attn code path.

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
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet, LinearRegression, LogisticRegression, QuantileRegressor
from sklearn.model_selection import GridSearchCV, GroupKFold, GroupShuffleSplit
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from micro_trace.c1.features import (
    C1FeaturePipeline,
    compute_causal_variable_trajectory,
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
ATTN_ARMS: tuple[str, ...] = ("M1_traj", "M5")
SECONDARY_MODELS: tuple[str, ...] = ("rf", "attn")
LOG10_251 = float(np.log10(251.0))  # FC >= 250 ug/g  <=>  y_next = log10(FC+1) >= log10(251)
RISE_THRESHOLDS: dict[str, float] = {"rise_0.30": 0.30, "rise_0.18": 0.18, "rise_0.48": 0.48}
PROB_TARGETS: tuple[str, ...] = ("fc_ge_250",) + tuple(RISE_THRESHOLDS)
PROB_COLUMNS = [
    "pair_id", "participant_id", "population", "fold", "model_id", "target", "p_raw", "p_calibrated",
    "y_binary", "index_fc_lt_250",
]
PLATT_CLIP = 1e-6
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


def _check_fc_floor(fc_floor: float) -> float:
    floor = float(fc_floor)
    if not np.isfinite(floor) or floor <= 0.0:
        raise ValueError(f"fc_floor must be a finite positive ug/g value, got {fc_floor!r}")
    return floor


def apply_fc_floor_to_pairs(df: pd.DataFrame, fc_floor: float | None) -> pd.DataFrame:
    """P-1 (Amendment 1 s.11.2): index and next-visit FC (ug/g) below `fc_floor` are set to it before log10(FC+1).

    Returns a copy; `None` returns the input unchanged. Missing or non-finite FC raises. Call only on
    development rows.
    """
    if fc_floor is None:
        return df
    floor = _check_fc_floor(fc_floor)
    out = df.copy()
    for raw_col, log_col in (("index_fc_same_day", "index_log10_fc_same_day"),
                             ("future_fc", "future_log10_fc_plus_1")):
        vals = _finite(out, raw_col)
        floored = np.maximum(vals, floor)
        out[raw_col] = floored
        changed = vals < floor  # rows already at or above the floor keep their original log value
        out.loc[changed, log_col] = np.log10(floored[changed] + 1.0)
    return out


def apply_fc_floor_to_store(store: pd.DataFrame, fc_floor: float | None) -> pd.DataFrame:
    """P-1 for the visit store: floor `fc_value`, recompute `fc_log10` and every causal `fc_log10_*`
    trajectory column from the floored history. NaN (no FC at a visit) stays NaN. Returns a copy."""
    if fc_floor is None:
        return store
    floor = _check_fc_floor(fc_floor)
    for col in ("fc_value", "fc_log10", "event_date", "participant_id", "collection_event_id"):
        if col not in store.columns:
            raise ValueError(f"Visit store is missing required column '{col}'")
    out = store.copy()
    fc = pd.to_numeric(out["fc_value"], errors="raise").to_numpy(dtype=np.float64)
    if np.isinf(fc).any():
        raise ValueError("Visit store fc_value contains infinite values")
    seen = np.isfinite(fc)
    out["fc_value"] = np.where(seen, np.maximum(fc, floor), np.nan)
    out["fc_log10"] = np.where(seen, np.log10(np.where(seen, np.maximum(fc, floor), 1.0) + 1.0), np.nan)
    dates = pd.to_datetime(out["event_date"])
    sort_key = out["collection_event_id"].astype(str)
    for _, grp in out.assign(_d=dates, _k=sort_key).groupby("participant_id", sort=False):
        grp = grp.sort_values(["_d", "_k"], kind="stable")
        states = compute_causal_variable_trajectory(grp["_d"], grp["fc_log10"].to_numpy(dtype=np.float64), False)
        for key, arr in states.items():
            col = f"fc_log10_{key}"
            if col not in out.columns:
                raise ValueError(f"Visit store is missing trajectory column '{col}'")
            out.loc[grp.index, col] = arr
    return out


def load_dev_pairs(cfg_path: str | Path | None = None, population: str = "ibd",
                   fc_floor: float | None = None) -> pd.DataFrame:
    """Development consecutive pairs for `population` ("ibd" = CD+UC, "all" = incl. nonIBD).

    The ONLY reader of the cohort. Non-development rows are dropped immediately after reading and
    never inspected; the frozen split audit is used only to assert no test participant remains.
    `fc_floor` (P-1 sensitivity, ug/g) is applied only to the development rows; `None` = FC as reported.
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
    dev = apply_fc_floor_to_pairs(dev, fc_floor)  # only after restriction to development participants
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
    secondary = sorted(n for n in names if n.endswith(("__RandomForest", "__MicroTraceAttn")))
    if secondary:
        raise ValueError(f"Secondary models are never eligible for final-model selection: {secondary}")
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
# 8b. Secondary comparisons (Amendment 4.5; descriptive only, never final-model candidates)
# ==============================================================================

def _oof_table(dev_pairs: pd.DataFrame, rows_val: np.ndarray, outer_fold: int, model_id: str, arm: str,
               family: str, dpred: np.ndarray) -> pd.DataFrame:
    y_index, y_next, delta = _targets(dev_pairs)
    sub = dev_pairs.iloc[rows_val]
    return pd.DataFrame({
        "pair_id": sub["pair_id"].to_numpy(), "participant_id": sub["participant_id"].to_numpy(),
        "population": np.nan, "fold": outer_fold, "model_id": model_id, "arm": arm, "family": family,
        "selection": "secondary", "y_index": y_index[rows_val], "y_true": y_next[rows_val],
        "prediction": y_index[rows_val] + dpred, "delta_true": delta[rows_val], "delta_pred": dpred,
    })


def _outer_rows(dev_pairs: pd.DataFrame, outer_fold: int) -> tuple[np.ndarray, np.ndarray]:
    fold_of = dev_pairs["cv_fold"].to_numpy()
    rows_train = np.flatnonzero(fold_of != outer_fold)
    rows_val = np.flatnonzero(fold_of == outer_fold)
    if len(rows_val) == 0:
        raise ValueError(f"Outer fold {outer_fold} has no rows")
    return rows_train, rows_val


def run_rf_fold(
    arm: str, dev_pairs: pd.DataFrame, outer_fold: int, make_transformer: Callable[[], BaseEstimator],
) -> pd.DataFrame:
    """Descriptive RandomForest on delta (Amendment 4.5): features fitted on the outer-training fold."""
    _, _, delta = _targets(dev_pairs)
    rows_train, rows_val = _outer_rows(dev_pairs, outer_fold)
    tf = make_transformer()
    xt = tf.fit(rows_train.reshape(-1, 1)).transform(rows_train.reshape(-1, 1))
    xv = tf.transform(rows_val.reshape(-1, 1))
    rf = RandomForestRegressor(n_estimators=150, max_depth=8, min_samples_leaf=3, random_state=SEED + outer_fold)
    rf.fit(xt, delta[rows_train])
    dpred = np.asarray(rf.predict(xv), dtype=np.float64)
    return _oof_table(dev_pairs, rows_val, outer_fold, f"{arm}__RandomForest", arm, "RandomForest", dpred)


def attn_inner_split(groups_train: np.ndarray, outer_fold: int) -> tuple[np.ndarray, np.ndarray]:
    """Participant-grouped 80/20 inner-train / inner-val split (positions), seeded 42 + outer fold."""
    groups_train = np.asarray(groups_train)
    gss = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=SEED + outer_fold)
    tr, va = next(gss.split(np.zeros(len(groups_train)), groups=groups_train))
    if set(groups_train[tr].tolist()) & set(groups_train[va].tolist()):
        raise AssertionError("Attn inner-train and inner-val share participants")
    return tr, va


def run_attn_fold(
    arm: str, dev_pairs: pd.DataFrame, outer_fold: int, ctx: "FeatureContext", ibd_only: bool = True,
    split_log: list | None = None, pipeline_cls: Any = None, fit_fn: Callable[..., Any] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Descriptive MicroTrace-Attn (M1_traj, M5 only): inner 80/20 epoch selection, refit, outer prediction."""
    if arm not in ATTN_ARMS:
        raise ValueError(f"MicroTrace-Attn is evaluated only on {ATTN_ARMS}; got {arm!r}")
    if pipeline_cls is None:
        pipeline_cls = C1FeaturePipeline
    if fit_fn is None:
        from micro_trace.c1.neural import fit_attn_inner_select_then_refit as fit_fn  # torch only here
    t0 = time.perf_counter()
    _, _, delta = _targets(dev_pairs)
    groups = dev_pairs["participant_id"].to_numpy()
    rows_train, rows_val = _outer_rows(dev_pairs, outer_fold)
    tr, va = attn_inner_split(groups[rows_train], outer_fold)
    rows_it, rows_iv = rows_train[tr], rows_train[va]
    if split_log is not None:
        split_log.append({
            "level": "attn_inner", "arm": arm, "outer_fold": outer_fold,
            "train_participants": frozenset(groups[rows_it].tolist()),
            "val_participants": frozenset(groups[rows_iv].tolist()),
        })

    def seqs(fit_rows: np.ndarray, score_rows: Sequence[np.ndarray]) -> list[dict[str, np.ndarray]]:
        pipe = pipeline_cls(arm=arm, ibd_only=ibd_only, guilds_cfg=ctx.guilds_cfg)
        pipe.fit(dev_pairs.iloc[fit_rows], ctx.visit_store_df, ctx.omics_dict)
        return [pipe.build_causal_sequences(dev_pairs.iloc[rr], ctx.visit_store_df, ctx.omics_dict)
                for rr in score_rows]

    seq_it, seq_iv = seqs(rows_it, [rows_it, rows_iv])  # pipeline fitted on inner-train only
    seq_full, seq_val = seqs(rows_train, [rows_train, rows_val])  # pipeline fitted on the outer-training fold
    trainer, best_epoch = fit_fn(
        seq_it, delta[rows_it], seq_iv, delta[rows_iv], seq_full, delta[rows_train],
        random_state=SEED + outer_fold,
    )
    dpred = np.asarray(trainer.predict(seq_val), dtype=np.float64).reshape(-1)
    if dpred.shape != (len(rows_val),) or not np.isfinite(dpred).all():
        raise ValueError("Attn produced a non-finite or mis-shaped prediction")
    table = _oof_table(dev_pairs, rows_val, outer_fold, f"{arm}__MicroTraceAttn", arm, "MicroTraceAttn", dpred)
    record = {
        "arm": arm, "outer_fold": outer_fold, "model": "MicroTraceAttn", "best_epoch": int(best_epoch),
        "n_inner_train": int(len(rows_it)), "n_inner_val": int(len(rows_iv)),
        "n_train_pairs": int(len(rows_train)), "n_val_pairs": int(len(rows_val)),
        "wall_seconds": round(time.perf_counter() - t0, 2),
    }
    return table, record


# ==============================================================================
# 8c. Residual-to-probability pipeline with Platt calibration (Amendment 4.6)
# ==============================================================================

def raw_probability(yhat: np.ndarray, cutoff: np.ndarray, residuals: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """p_raw_i = sum_j w_j * 1(yhat_i + e_j >= cutoff_i) with w normalised to sum 1."""
    yhat, cutoff = np.asarray(yhat, dtype=np.float64), np.asarray(cutoff, dtype=np.float64)
    e, w = np.asarray(residuals, dtype=np.float64), np.asarray(weights, dtype=np.float64)
    if e.size == 0 or e.shape != w.shape or not (w > 0).all():
        raise ValueError("Residual pool must be non-empty with positive weights of the same length")
    hit = (yhat[:, None] + e[None, :]) >= cutoff[:, None]
    return hit @ (w / w.sum())


def inner_pool(
    resid: np.ndarray, participant: np.ndarray, inner_fold: np.ndarray, exclude_fold: int | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Residual pool and 1/m_p weights; m_p = participant's pair count in the whole training pool.

    When scoring inner fold k, `exclude_fold=k` drops that fold's own residuals (Amendment 4.6).
    """
    pid = pd.Series(np.asarray(participant).astype(str))
    w = 1.0 / pid.map(pid.value_counts()).to_numpy(dtype=np.float64)
    keep = np.ones(len(resid), dtype=bool) if exclude_fold is None else np.asarray(inner_fold) != exclude_fold
    return np.asarray(resid, dtype=np.float64)[keep], w[keep]


def _logit_clipped(p: np.ndarray) -> np.ndarray:
    p = np.clip(np.asarray(p, dtype=np.float64), PLATT_CLIP, 1.0 - PLATT_CLIP)
    return np.log(p / (1.0 - p))


def platt_fit(p_raw: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Unpenalised logistic regression on logit(clip(p_raw)); returns (coef, intercept).

    scikit-learn 1.8+ deprecates `penalty=None`; `C=np.inf` is its documented equivalent.
    """
    y = np.asarray(y).astype(int)
    if len(np.unique(y)) < 2:
        raise ValueError("Platt calibration needs both classes in the pooled inner-OOF labels")
    lr = LogisticRegression(C=np.inf, solver="lbfgs", max_iter=1000)
    lr.fit(_logit_clipped(p_raw).reshape(-1, 1), y)
    return float(lr.coef_[0, 0]), float(lr.intercept_[0])


def platt_apply(p_raw: np.ndarray, coef: float, intercept: float) -> np.ndarray:
    z = intercept + coef * _logit_clipped(p_raw)
    return 1.0 / (1.0 + np.exp(-z))


def _binary_targets(y_index: np.ndarray, y_next: np.ndarray) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """target -> (level-scale cutoff per row, binary label)."""
    delta = y_next - y_index
    out = {"fc_ge_250": (np.full(len(y_next), LOG10_251), (y_next >= LOG10_251).astype(int))}
    for name, c in RISE_THRESHOLDS.items():
        out[name] = (y_index + c, (delta >= c).astype(int))
    return out


def _spec_predictor(
    spec: str, dev_pairs: pd.DataFrame, make_transformer: Callable[[], BaseEstimator] | None, outer_fold: int,
    split_log: list | None,
) -> tuple[Callable[[np.ndarray, np.ndarray], np.ndarray], str]:
    """(predictor(rows_fit, rows_pred) -> level predictions, model_id) for a baseline name or an arm."""
    y_index, _, delta = _targets(dev_pairs)
    groups = dev_pairs["participant_id"].to_numpy()
    if spec in BASELINES:
        def pred_base(rows_fit: np.ndarray, rows_pred: np.ndarray) -> np.ndarray:
            return fit_predict_baseline(spec, dev_pairs.iloc[rows_fit], dev_pairs.iloc[rows_pred])
        return pred_base, spec
    if make_transformer is None:
        raise ValueError(f"Model spec {spec!r} is not a baseline; a feature transformer factory is required")

    def pred_nested(rows_fit: np.ndarray, rows_pred: np.ndarray) -> np.ndarray:
        # the arm's nested family procedure on `rows_fit`: middle CV -> choose -> refit -> predict
        mid = grouped_splits(groups[rows_fit], INNER_SPLITS, "middle", split_log, {"arm": spec, "prob": True})
        errs: dict[str, list[np.ndarray]] = {f: [] for f in FAMILIES}
        for tr, va in mid:
            for fam in FAMILIES:
                p, _ = fit_predict_family(fam, rows_fit[tr], rows_fit[va], groups, delta, make_transformer, outer_fold)
                errs[fam].append(np.abs(delta[rows_fit[va]] - p))
        chosen = choose_family({f: float(np.mean(np.concatenate(errs[f]))) for f in FAMILIES})
        dp, _ = fit_predict_family(chosen, rows_fit, rows_pred, groups, delta, make_transformer, outer_fold)
        return y_index[rows_pred] + dp
    return pred_nested, f"{spec}__nested"


def probability_oof(
    model_spec: str, dev_pairs: pd.DataFrame, make_transformer: Callable[[], BaseEstimator] | None = None,
    outer_folds: Sequence[int] | None = None, predictor: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None,
    split_log: list | None = None,
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Platt-calibrated residual-CDF probabilities for `model_spec` on the outer folds (Amendment 4.6).

    `model_spec`: a baseline name (Persistence, LAD_AR1, ...) or an arm name (nested family procedure).
    `predictor(rows_fit, rows_pred) -> level predictions` overrides the spec (generic hook, e.g. a final model).
    Inside each outer training fold, inner GroupKFold(3) OOF residuals e = y - yhat form the pool; each inner
    fold is scored with the other folds' residuals; one Platt model per target is fitted on the pooled
    inner-OOF (p_raw, y) pairs; the outer fold is scored from the model refitted on the whole training fold.
    """
    y_index, y_next, _ = _targets(dev_pairs)
    groups = dev_pairs["participant_id"].to_numpy()
    folds = sorted(dev_pairs["cv_fold"].unique().tolist()) if outer_folds is None else [int(k) for k in outer_folds]
    parts: list[pd.DataFrame] = []
    records: list[dict[str, Any]] = []
    model_id = model_spec
    for k in folds:
        t0 = time.perf_counter()
        if predictor is None:
            pred_fn, model_id = _spec_predictor(model_spec, dev_pairs, make_transformer, k, split_log)
        else:
            pred_fn = predictor
        rows_train, rows_val = _outer_rows(dev_pairs, k)
        inner = grouped_splits(groups[rows_train], INNER_SPLITS, "inner", split_log, {"outer_fold": k, "prob": True})
        n_tr = len(rows_train)
        yhat_inner = np.full(n_tr, np.nan)
        inner_fold = np.full(n_tr, -1, dtype=int)
        for j, (tr, va) in enumerate(inner):
            yhat_inner[va] = pred_fn(rows_train[tr], rows_train[va])
            inner_fold[va] = j
        if (inner_fold < 0).any() or not np.isfinite(yhat_inner).all():
            raise ValueError("Inner OOF predictions are incomplete or non-finite")
        resid = y_next[rows_train] - yhat_inner
        tg_tr = _binary_targets(y_index[rows_train], y_next[rows_train])
        pid_tr = groups[rows_train]
        # inner-OOF raw probabilities, each inner fold scored without its own residuals
        p_inner = {t: np.empty(n_tr) for t in PROB_TARGETS}
        for j in range(len(inner)):
            e, w = inner_pool(resid, pid_tr, inner_fold, exclude_fold=j)
            m = inner_fold == j
            for t in PROB_TARGETS:
                p_inner[t][m] = raw_probability(yhat_inner[m], tg_tr[t][0][m], e, w)
        platt = {t: platt_fit(p_inner[t], tg_tr[t][1]) for t in PROB_TARGETS}
        # outer fold: refit on the whole outer-training fold, full inner-OOF residual pool
        yhat_val = np.asarray(pred_fn(rows_train, rows_val), dtype=np.float64)
        e_all, w_all = inner_pool(resid, pid_tr, inner_fold, exclude_fold=None)
        tg_val = _binary_targets(y_index[rows_val], y_next[rows_val])
        sub = dev_pairs.iloc[rows_val]
        platt_rec = []
        for t in PROB_TARGETS:
            p_raw = raw_probability(yhat_val, tg_val[t][0], e_all, w_all)
            coef, icpt = platt[t]
            parts.append(pd.DataFrame({
                "pair_id": sub["pair_id"].to_numpy(), "participant_id": sub["participant_id"].to_numpy(),
                "population": np.nan, "fold": k, "model_id": model_id, "target": t, "p_raw": p_raw,
                "p_calibrated": platt_apply(p_raw, coef, icpt), "y_binary": tg_val[t][1],
                "index_fc_lt_250": y_index[rows_val] < LOG10_251,
            }))
            platt_rec.append({"fold": k, "model_id": model_id, "target": t, "coef": coef, "intercept": icpt,
                              "n_train": int(n_tr), "n_train_pos": int(tg_tr[t][1].sum())})
        records.append({"model_id": model_id, "outer_fold": k, "platt": platt_rec, "n_residuals": int(n_tr),
                        "wall_seconds": round(time.perf_counter() - t0, 2)})
    return pd.concat(parts, ignore_index=True)[PROB_COLUMNS], records


# ==============================================================================
# 9. Orchestration and CLI
# ==============================================================================

@dataclass
class FeatureContext:
    visit_store_df: pd.DataFrame
    omics_dict: dict[str, pd.DataFrame]
    guilds_cfg: dict[str, Any]


def load_feature_context(cfg_path: str | Path | None, dev_pairs: pd.DataFrame,
                         fc_floor: float | None = None) -> FeatureContext:
    """Cached omics tables and the visit store restricted to the development participants.

    `fc_floor` (P-1) is applied to the store only after that restriction."""
    paths = resolve_project_paths(cfg_path, strict=True)
    store = load_cached_visit_store(paths.processed_c1_dir)
    store["participant_id"] = store["participant_id"].astype(str)
    store = store.loc[store["participant_id"].isin(set(dev_pairs["participant_id"]))].reset_index(drop=True)
    store = apply_fc_floor_to_store(store, fc_floor)
    omics = load_and_align_omics_tables(paths.config_path, cache_dir=paths.processed_c1_dir)
    return FeatureContext(store, omics, default_guilds_cfg())


def _task(arm: str, population: str, fold: int, dev_pairs: pd.DataFrame, ctx: FeatureContext,
          secondary: Sequence[str] = ()):
    """Nested arm for one outer fold plus the requested secondary models; returns (tables, records)."""
    cache: dict = {}
    ibd_only = population == "ibd"

    def make() -> BaseEstimator:
        return C1ArmTransformer(arm, ctx.visit_store_df, ctx.omics_dict, dev_pairs, ibd_only=ibd_only,
                                guilds_cfg=ctx.guilds_cfg, cache=cache)

    table, record = run_outer_fold(arm, dev_pairs, fold, make)
    table["population"] = population
    record["population"] = population
    tables, records = [table], [record]
    if "rf" in secondary:
        t0 = time.perf_counter()
        rf = run_rf_fold(arm, dev_pairs, fold, make)
        rf["population"] = population
        tables.append(rf)
        records.append({"arm": arm, "outer_fold": fold, "model": "RandomForest", "population": population,
                        "wall_seconds": round(time.perf_counter() - t0, 2)})
    if "attn" in secondary and arm in ATTN_ARMS:  # Attn is defined only on the trajectory arms
        at, ar = run_attn_fold(arm, dev_pairs, fold, ctx, ibd_only=ibd_only)
        at["population"] = population
        ar["population"] = population
        tables.append(at)
        records.append(ar)
    return tables, records


def _prob_task(spec: str, population: str, fold: int, dev_pairs: pd.DataFrame, ctx: FeatureContext):
    cache: dict = {}
    ibd_only = population == "ibd"
    make = None
    if spec not in BASELINES:
        def make() -> BaseEstimator:
            return C1ArmTransformer(spec, ctx.visit_store_df, ctx.omics_dict, dev_pairs, ibd_only=ibd_only,
                                    guilds_cfg=ctx.guilds_cfg, cache=cache)
    tab, recs = probability_oof(spec, dev_pairs, make, outer_folds=[fold])
    tab["population"] = population
    for rec in recs:
        rec["population"] = population
        for pr in rec["platt"]:
            pr["population"] = population
    return tab, recs


def run_c1_v2(
    cfg_path: str | Path | None = None, populations: Sequence[str] = ("ibd", "all"),
    arms: Sequence[str] = ARMS, max_outer_folds: int | None = None, n_jobs: int = 1,
    out_dir: str | Path | None = None, secondary: Sequence[str] = (), probability: Sequence[str] = (),
    fc_floor: float | None = None, tag: str | None = None,
) -> dict[str, Any]:
    """Run baselines + nested arms (+ secondary models, + probability pipelines); write OOF tables and log."""
    bad = sorted(set(arms) - set(ARMS))
    if bad:
        raise ValueError(f"Unknown arms: {bad}")
    bad_sec = sorted(set(secondary) - set(SECONDARY_MODELS))
    if bad_sec:
        raise ValueError(f"Unknown secondary models: {bad_sec}")
    if "attn" in secondary:
        if not set(arms) & set(ATTN_ARMS):
            raise ValueError(f"MicroTrace-Attn runs only on {ATTN_ARMS}; none of them is in --arms {list(arms)}")
    bad_prob = sorted(set(probability) - set(BASELINES) - set(ARMS))
    if bad_prob:
        raise ValueError(f"Unknown probability model specs: {bad_prob}")
    paths = resolve_project_paths(cfg_path, strict=True)
    out = Path(out_dir) if out_dir is not None else paths.repo_root / "micro_trace" / "reports" / "c1_v2"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    tables: list[pd.DataFrame] = []
    records: list[dict[str, Any]] = []
    prob_tables: list[pd.DataFrame] = []
    prob_records: list[dict[str, Any]] = []
    for pop in populations:
        dev = load_dev_pairs(cfg_path, pop, fc_floor)
        folds = list(range(N_OUTER_FOLDS if max_outer_folds is None else max_outer_folds))
        base = baseline_oof(dev, folds)
        base["population"] = pop
        tables.append(base)
        ctx = load_feature_context(cfg_path, dev, fc_floor)
        jobs = [(arm, pop, k) for arm in arms for k in folds]
        results = Parallel(n_jobs=n_jobs)(delayed(_task)(a, pop, k, dev, ctx, secondary) for a, pop, k in jobs)
        for tbls, recs in results:
            tables.extend(tbls)
            records.extend(recs)
        pjobs = [(spec, k) for spec in probability for k in folds]
        presults = Parallel(n_jobs=n_jobs)(delayed(_prob_task)(s, pop, k, dev, ctx) for s, k in pjobs)
        for tab, recs in presults:
            prob_tables.append(tab)
            prob_records.extend(recs)
    oof = pd.concat(tables, ignore_index=True)[OOF_COLUMNS]
    oof = oof.sort_values(["population", "model_id", "fold", "pair_id"], kind="stable").reset_index(drop=True)
    records.sort(key=lambda r: (r["population"], r["arm"], r.get("model", ""), r["outer_fold"]))
    oof.to_csv(out / "c1_oof_predictions.csv.gz", index=False, float_format="%.12g",
               compression={"method": "gzip", "mtime": 0})
    metrics = {
        f"{pop}|{mid}": oof_metrics(g)
        for (pop, mid), g in oof.groupby(["population", "model_id"], sort=True)
    }
    log = {
        "seed": SEED, "populations": list(populations), "arms": list(arms), "max_outer_folds": max_outer_folds,
        "n_jobs": n_jobs, "tie_band": TIE_BAND, "secondary": list(secondary), "probability_models": list(probability),
        "fc_floor": fc_floor, "tag": tag,
        "records": records, "metrics_pooled_oof": metrics, "n_oof_rows": int(len(oof)),
    }
    if prob_tables:
        prob = pd.concat(prob_tables, ignore_index=True)[PROB_COLUMNS]
        prob = prob.sort_values(["population", "model_id", "target", "fold", "pair_id"], kind="stable")
        prob.reset_index(drop=True).to_csv(out / "c1_probability_oof.csv.gz", index=False, float_format="%.12g",
                                           compression={"method": "gzip", "mtime": 0})
        prob_records.sort(key=lambda r: (r["population"], r["model_id"], r["outer_fold"]))
        log["probability_records"] = prob_records
        log["n_probability_rows"] = int(len(prob))
    log["wall_seconds"] = round(time.perf_counter() - t0, 2)
    safe_json_dump(log, out / "c1_v2_run_log.json", indent=2)
    return log


def main(argv: Sequence[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="C1 v2 runner core (Amendment 1 section 4)")
    ap.add_argument("--populations", nargs="+", default=["ibd", "all"], choices=["ibd", "all"])
    ap.add_argument("--arms", nargs="*", default=list(ARMS))
    ap.add_argument("--secondary", nargs="*", default=[], choices=list(SECONDARY_MODELS),
                    help="descriptive secondary models (attn needs torch and arms M1_traj/M5)")
    ap.add_argument("--probability", nargs="*", default=[],
                    help="model specs (baseline names or arms) for the Platt residual-probability pipeline")
    ap.add_argument("--max-outer-folds", type=int, default=None)
    ap.add_argument("--n-jobs", type=int, default=1)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--cfg", default=None)
    ap.add_argument("--fc-floor", type=float, default=None,
                    help="P-1 sensitivity: set FC (ug/g) below this value to it before log10(FC+1)")
    ap.add_argument("--tag", default=None, help="free-text label written to the run log")
    a = ap.parse_args(argv)
    log = run_c1_v2(a.cfg, a.populations, a.arms, a.max_outer_folds, a.n_jobs, a.out_dir,
                 a.secondary, a.probability, a.fc_floor, a.tag)
    print(f"done: {log['n_oof_rows']} OOF rows in {log['wall_seconds']} s")


if __name__ == "__main__":
    main()
