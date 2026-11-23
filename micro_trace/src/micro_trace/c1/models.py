"""Phase P1 (C1: Future FC Prediction) Model Training and Benchmark Architecture.

Implements candidate model families and shared baselines (ADR-001, ADR-009, PRD Section 4.6):
1. Baselines:
   - B0: Training-set mean target baseline
   - B1 / Persistence: Most recent FC persistence reference (zero-delta in delta formulation)
2. Tabular ML Families:
   - Elastic Net (L1+L2 linear model; participant-grouped inner GridSearchCV, scaler fitted inside each split)
   - Random Forest Regressor
   - HistGradientBoosting Regressor (native missingness handling and gradient boosting)
3. Deep Architecture (MicroTrace-Attn):
   - Continuous-Time Residual Cross-Attention network over patient visit history (1..t)
   - Continuous-time decay Fourier embeddings phi(Delta t)
   - Cross-attention from current state query to history keys/values
   - Non-negotiable Linear Residual Skip Connection
   - Flexible target modes: "level" (direct future FC) or "delta" (change in FC)
   - Support for L1 loss, SmoothL1 loss, and Huber loss
4. Reproducible Evaluation:
   - 5-fold participant-grouped CV (dev N=371, 75 participants across 5 folds of 15)
   - Untouched test partition (test N=74, 18 participants held 100% untouched)
   - Reconstructed metrics: MAE on log10(FC + 1), RMSE, R2, Spearman rho, and Directional Accuracy.
"""

from __future__ import annotations

import logging
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.base import BaseEstimator, RegressorMixin
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import ElasticNet
from sklearn.model_selection import GridSearchCV, GroupKFold, KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from micro_trace.loading import safe_json_dump


logger = logging.getLogger("micro_trace.c1.models")


# ==============================================================================
# 1. Regression Metrics & Directional Accuracy
# ==============================================================================

def compute_regression_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    """Calculate standard regression metrics on log10(FC + 1).

    Parameters
    ----------
    y_true : np.ndarray
        Ground truth target values.
    y_pred : np.ndarray
        Model predicted values.

    Returns
    -------
    dict[str, float]
        Dictionary with MAE, RMSE, R2, Spearman rho, and Median AE.
    """
    y_t = np.asarray(y_true, dtype=np.float64).ravel()
    y_p = np.asarray(y_pred, dtype=np.float64).ravel()

    if len(y_t) == 0:
        return {"mae": 0.0, "rmse": 0.0, "r2": 0.0, "spearman_rho": 0.0, "median_ae": 0.0}

    errors = y_p - y_t
    abs_errors = np.abs(errors)
    mae = float(np.mean(abs_errors))
    rmse = float(np.sqrt(np.mean(errors ** 2)))
    median_ae = float(np.median(abs_errors))

    # R-squared calculation
    ss_tot = float(np.sum((y_t - np.mean(y_t)) ** 2))
    ss_res = float(np.sum(errors ** 2))
    r2 = float(1.0 - (ss_res / (ss_tot + 1e-12))) if ss_tot > 1e-12 else 0.0

    # Spearman rank correlation
    if len(y_t) >= 2 and np.std(y_t) > 1e-12 and np.std(y_p) > 1e-12:
        try:
            s_res = spearmanr(y_t, y_p)
            rho = float(s_res.statistic) if pd.notna(s_res.statistic) else 0.0
        except Exception:
            rho = 0.0
    else:
        rho = 0.0

    return {
        "mae": round(mae, 4),
        "rmse": round(rmse, 4),
        "r2": round(r2, 4),
        "spearman_rho": round(rho, 4),
        "median_ae": round(median_ae, 4),
    }


def compute_directional_accuracy(
    delta_y_true: np.ndarray,
    delta_y_pred: np.ndarray,
    tol: float = 1e-6,
) -> float | None:
    """Calculate directional accuracy percentage on non-zero transitions.

    Evaluates:
        100.0 * mean(sign(delta_y_pred) == sign(delta_y_true))
    for all pairs where |delta_y_true| > tol.

    Parameters
    ----------
    delta_y_true : np.ndarray
        True change in calprotectin: y_{t+1} - y_t.
    delta_y_pred : np.ndarray
        Predicted change: hat{delta_y}.
    tol : float
        Threshold for non-zero transitions.

    Returns
    -------
    float | None
        Percentage of correct directional transitions [0.0 - 100.0], or None when the metric
        does not apply: no pairs, no non-zero true transition, or every prediction is within
        `tol` of zero (e.g. Persistence; Amendment 1 s.4.2).
    """
    d_t = np.asarray(delta_y_true, dtype=np.float64).ravel()
    d_p = np.asarray(delta_y_pred, dtype=np.float64).ravel()

    if len(d_t) == 0:
        return None

    nonzero_mask = np.abs(d_t) > tol
    if not np.any(nonzero_mask):
        return None
    if np.all(np.abs(d_p) <= tol):
        return None

    t_signs = np.sign(d_t[nonzero_mask])
    p_signs = np.where(np.abs(d_p[nonzero_mask]) > tol, np.sign(d_p[nonzero_mask]), 0.0)
    correct = (t_signs == p_signs)
    return round(float(np.mean(correct) * 100.0), 2)


def compute_delta_regression_metrics(
    y_true_reconstructed: np.ndarray,
    y_pred_reconstructed: np.ndarray,
    delta_true: np.ndarray,
    delta_pred: np.ndarray,
    tol: float = 1e-6,
) -> dict[str, float | None]:
    """Calculate combined delta and reconstructed calprotectin metrics.

    `directional_accuracy` is None when it does not apply (see compute_directional_accuracy).
    """
    rec_metrics = compute_regression_metrics(y_true_reconstructed, y_pred_reconstructed)
    delta_metrics = compute_regression_metrics(delta_true, delta_pred)
    dir_acc = compute_directional_accuracy(delta_true, delta_pred, tol=tol)

    return {
        "mae_reconstructed": rec_metrics["mae"],
        "rmse_reconstructed": rec_metrics["rmse"],
        "r2_reconstructed": rec_metrics["r2"],
        "spearman_rho_reconstructed": rec_metrics["spearman_rho"],
        "median_ae_reconstructed": rec_metrics["median_ae"],
        "mae_delta": delta_metrics["mae"],
        "rmse_delta": delta_metrics["rmse"],
        "r2_delta": delta_metrics["r2"],
        "spearman_rho_delta": delta_metrics["spearman_rho"],
        "directional_accuracy": dir_acc,
    }


def compute_persistence_mae(y_true: np.ndarray, y_index: np.ndarray) -> float:
    """Pooled MAE of the Persistence baseline (y_hat_next = y_index) over all supplied pairs."""
    y_t = np.asarray(y_true, dtype=np.float64).ravel()
    y_i = np.asarray(y_index, dtype=np.float64).ravel()
    if y_t.shape != y_i.shape:
        raise ValueError(f"y_true and y_index shapes differ: {y_t.shape} vs {y_i.shape}")
    if len(y_t) == 0:
        raise ValueError("Cannot compute persistence MAE on zero pairs")
    return float(np.mean(np.abs(y_t - y_i)))


def load_cached_visit_store(processed_dir: str | Path) -> pd.DataFrame:
    """Load the cached causal visit trajectory store (`visit_trajectory_store.csv.gz`); it must exist."""
    store_path = Path(processed_dir) / "visit_trajectory_store.csv.gz"
    if not store_path.is_file():
        raise FileNotFoundError(f"Cached visit trajectory store not found: {store_path}")
    return pd.read_csv(store_path, low_memory=False)


# ==============================================================================
# 2. Baseline Regressors
# ==============================================================================

class MeanBaseline(BaseEstimator, RegressorMixin):
    """B0: Training-set mean target predictor."""

    def __init__(self) -> None:
        self.mean_: float = 0.0

    def fit(self, X: np.ndarray, y: np.ndarray) -> MeanBaseline:
        y_arr = np.asarray(y, dtype=np.float64)
        self.mean_ = float(np.mean(y_arr)) if len(y_arr) > 0 else 0.0
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        n_samples = len(X)
        return np.full(n_samples, self.mean_, dtype=np.float64)


class PersistenceBaseline(BaseEstimator, RegressorMixin):
    """B1 / Persistence: Most recent FC persistence reference.

    In 'level' mode: extracts index FC from feature matrix (column 0 by convention).
    In 'delta' mode: predicts 0.0 (zero calprotectin transition).
    """

    def __init__(self, fc_col_idx: int = 0, target_mode: str = "level") -> None:
        self.fc_col_idx = fc_col_idx
        self.target_mode = target_mode
        self.fallback_val_: float = 0.0

    def fit(self, X: np.ndarray, y: np.ndarray) -> PersistenceBaseline:
        if self.target_mode == "delta":
            self.fallback_val_ = 0.0
            return self

        X_arr = np.asarray(X, dtype=np.float64)
        if X_arr.ndim == 2 and X_arr.shape[1] > self.fc_col_idx:
            self.fallback_val_ = float(np.median(X_arr[:, self.fc_col_idx]))
        elif len(y) > 0:
            self.fallback_val_ = float(np.median(y))
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        if self.target_mode == "delta":
            return np.zeros(len(X), dtype=np.float64)

        X_arr = np.asarray(X, dtype=np.float64)
        if X_arr.ndim == 2 and X_arr.shape[1] > self.fc_col_idx:
            preds = X_arr[:, self.fc_col_idx].copy()
            preds = np.where(np.isfinite(preds), preds, self.fallback_val_)
            return preds
        return np.full(len(X_arr), self.fallback_val_, dtype=np.float64)


# ==============================================================================
# 3. Tabular Machine Learning Regressors
# ==============================================================================

class ElasticNetBenchmark(BaseEstimator, RegressorMixin):
    """Elastic Net tuned by participant-grouped inner CV (Amendment 1 s.4.1, s.4.4).

    `GridSearchCV(Pipeline([StandardScaler, ElasticNet(max_iter=5000)]))` over l1_ratio x alpha,
    scoring negative MSE, with `GroupKFold(n_splits=min(3, n_unique_participants))` splits so the
    scaler is refitted on the training part of every inner split. NaN features raise.
    """

    def __init__(
        self,
        l1_ratios: tuple[float, ...] = (0.1, 0.5, 0.7, 0.9, 0.95, 1.0),
        alphas: np.ndarray | list[float] = np.logspace(-4, 0, 13),
        max_iter: int = 5000,
        random_state: int = 42,
    ) -> None:
        self.l1_ratios = l1_ratios
        self.alphas = alphas
        self.max_iter = max_iter
        self.random_state = random_state

    def fit(self, X: np.ndarray, y: np.ndarray, groups: np.ndarray | None = None) -> ElasticNetBenchmark:
        if groups is None:
            raise ValueError("ElasticNetBenchmark.fit requires participant `groups` for grouped inner CV")
        X_arr = np.asarray(X, dtype=np.float64)
        y_arr = np.asarray(y, dtype=np.float64).ravel()
        g_arr = np.asarray(groups)
        if not (len(X_arr) == len(y_arr) == len(g_arr)):
            raise ValueError(f"X, y, groups length mismatch: {len(X_arr)}, {len(y_arr)}, {len(g_arr)}")
        if not np.isfinite(X_arr).all():
            raise ValueError("ElasticNetBenchmark received non-finite features; impute upstream (no silent zeroing)")

        n_unique = len(np.unique(g_arr))
        if n_unique >= 2:
            splitter = GroupKFold(n_splits=min(3, n_unique))
            self.cv_splits_ = list(splitter.split(X_arr, y_arr, g_arr))
        else:
            # Plan s.5.6 item 7: synthetic tests with < 2 participants only; real runs never reach this.
            logger.warning(
                "Grouped inner CV fallback: %d unique participant(s); using shuffled KFold (synthetic tests only)",
                n_unique,
            )
            splitter = KFold(n_splits=min(3, len(X_arr)), shuffle=True, random_state=42)
            self.cv_splits_ = list(splitter.split(X_arr, y_arr))

        pipe = Pipeline([
            ("scaler", StandardScaler()),
            ("enet", ElasticNet(max_iter=self.max_iter, random_state=self.random_state)),
        ])
        self.search_ = GridSearchCV(
            pipe,
            param_grid={
                "enet__l1_ratio": list(self.l1_ratios),
                "enet__alpha": [float(a) for a in np.asarray(self.alphas, dtype=np.float64)],
            },
            scoring="neg_mean_squared_error",
            cv=self.cv_splits_,
            n_jobs=1,
            refit=True,
        )
        self.search_.fit(X_arr, y_arr)
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        if not hasattr(self, "search_"):
            raise RuntimeError("ElasticNetBenchmark must be fitted before predict()")
        return self.search_.predict(np.asarray(X, dtype=np.float64))


class RandomForestBenchmark(BaseEstimator, RegressorMixin):
    """Standardized Random Forest regressor with depth and leaf regularizers."""

    def __init__(
        self,
        n_estimators: int = 150,
        max_depth: int = 8,
        min_samples_leaf: int = 3,
        random_state: int = 42,
    ) -> None:
        self.n_estimators = n_estimators
        self.max_depth = max_depth
        self.min_samples_leaf = min_samples_leaf
        self.random_state = random_state
        self.model_: RandomForestRegressor | None = None

    def fit(self, X: np.ndarray, y: np.ndarray) -> RandomForestBenchmark:
        X_arr = np.asarray(X, dtype=np.float64)
        y_arr = np.asarray(y, dtype=np.float64).ravel()

        self.model_ = RandomForestRegressor(
            n_estimators=self.n_estimators,
            max_depth=self.max_depth,
            min_samples_leaf=self.min_samples_leaf,
            random_state=self.random_state,
            n_jobs=-1,
        )
        self.model_.fit(X_arr, y_arr)
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        if self.model_ is None:
            raise RuntimeError("RandomForestBenchmark must be fitted before predict()")
        X_arr = np.asarray(X, dtype=np.float64)
        return self.model_.predict(X_arr)


class HistGradientBoostingBenchmark(BaseEstimator, RegressorMixin):
    """Histogram-based Gradient Boosting with native missingness and L2 penalty."""

    def __init__(
        self,
        max_iter: int = 120,
        learning_rate: float = 0.04,
        max_depth: int = 5,
        min_samples_leaf: int = 8,
        l2_regularization: float = 1.0,
        random_state: int = 42,
    ) -> None:
        self.max_iter = max_iter
        self.learning_rate = learning_rate
        self.max_depth = max_depth
        self.min_samples_leaf = min_samples_leaf
        self.l2_regularization = l2_regularization
        self.random_state = random_state
        self.model_: HistGradientBoostingRegressor | None = None

    def fit(self, X: np.ndarray, y: np.ndarray) -> HistGradientBoostingBenchmark:
        X_arr = np.asarray(X, dtype=np.float64)
        y_arr = np.asarray(y, dtype=np.float64).ravel()

        self.model_ = HistGradientBoostingRegressor(
            max_iter=self.max_iter,
            learning_rate=self.learning_rate,
            max_depth=self.max_depth,
            min_samples_leaf=self.min_samples_leaf,
            l2_regularization=self.l2_regularization,
            random_state=self.random_state,
        )
        self.model_.fit(X_arr, y_arr)
        return self

    def predict(self, X: np.ndarray) -> np.ndarray:
        if self.model_ is None:
            raise RuntimeError("HistGradientBoostingBenchmark must be fitted before predict()")
        X_arr = np.asarray(X, dtype=np.float64)
        return self.model_.predict(X_arr)



# ==============================================================================
# 5. Model Registry & Benchmark Pipelines
# ==============================================================================

# MicroTrace-Attn is resolved lazily from micro_trace.c1.neural (requires torch), so it
# is deliberately absent from this registry and imported inside the benchmark functions.
MODEL_FAMILIES = {
    "ElasticNet": ElasticNetBenchmark,
    "RandomForest": RandomForestBenchmark,
    "HistGradientBoosting": HistGradientBoostingBenchmark,
}


# The seven active arms (Protocol Amendment 1 s.4.3); MicroTrace-Attn runs only on SEQUENCE_ARMS.
MODELING_ARMS = ("M1", "M1+seq", "M1_traj", "M2", "M3", "M4", "M5")
SEQUENCE_ARMS = ("M1_traj", "M5")


def run_c1_model_benchmark(
    cfg_path: str | Path,
    arms: tuple[str, ...] = MODELING_ARMS,
    families: tuple[str, ...] = ("ElasticNet", "RandomForest", "HistGradientBoosting", "MicroTrace-Attn"),
    epochs_attn: int = 40,
    evaluate_test: bool = False,
    dev_pairs: pd.DataFrame | None = None,
    test_pairs: pd.DataFrame | None = None,
    visit_store_df: pd.DataFrame | None = None,
    omics_dict: dict[str, pd.DataFrame] | None = None,
) -> dict[str, Any]:
    """Execute standard Phase P1 direct level benchmark pipeline."""
    from micro_trace.loading import load_yaml, resolve_project_paths
    from micro_trace.c1.features import (
        DEFAULT_ZERO_SUM_SAMPLES,
        C1FeaturePipeline,
        build_visit_trajectory_store,
        load_and_align_omics_tables,
    )

    project_paths = resolve_project_paths(cfg_path, strict=True)
    cfg_file = project_paths.config_path
    cfg = load_yaml(str(cfg_file))
    reports_dir = project_paths.c1_reports_dir

    if dev_pairs is None or (evaluate_test and test_pairs is None):
        cohort_csv = reports_dir / "c1_cohort_consecutive_0d.csv"
        if not cohort_csv.exists():
            raise FileNotFoundError(f"Cohort table not found at {cohort_csv}")
        pairs_df = pd.read_csv(cohort_csv)
        if dev_pairs is None:
            dev_pairs = pairs_df[pairs_df["partition"] == "dev"].copy()
        if evaluate_test and test_pairs is None:
            test_pairs = pairs_df[pairs_df["partition"] == "test"].copy()

    # Load Multi-Omics if not provided
    if omics_dict is None:
        omics_dict = load_and_align_omics_tables(cfg_file)

    # Load Metadata & Build Trajectory Store if not provided
    if visit_store_df is None:
        meta_file = project_paths.raw_data_dir / "metadata" / "hmp2_metadata_2018-08-20.csv"
        if not meta_file.exists():
            raise FileNotFoundError(f"Metadata file missing: {meta_file}")
        meta_df = pd.read_csv(meta_file, low_memory=False)
        schema_cfg = load_yaml(str(project_paths.schema_mapping_path))

        excluded_zero = cfg.get("excluded_zero_sum_samples", DEFAULT_ZERO_SUM_SAMPLES)
        visit_store_df = build_visit_trajectory_store(
            meta_df=meta_df,
            omics_dict=omics_dict,
            schema_cfg=schema_cfg,
            excluded_zero_sum_samples=excluded_zero,
        )

    y_dev = dev_pairs["future_log10_fc_plus_1"].to_numpy(dtype=np.float64)
    y_test = (
        test_pairs["future_log10_fc_plus_1"].to_numpy(dtype=np.float64)
        if evaluate_test and test_pairs is not None
        else None
    )

    results_records: list[dict[str, Any]] = []

    # 1. Evaluate B0 (Mean Baseline) strictly out-of-fold: training-fold mean predicted on the held-out fold
    b0_oof = np.full(len(y_dev), np.nan, dtype=np.float64)
    b0_fold_maes: list[float] = []
    for fold in range(5):
        tr_m = (dev_pairs["cv_fold"] != fold).to_numpy()
        va_m = (dev_pairs["cv_fold"] == fold).to_numpy()
        b0_fold = MeanBaseline().fit(np.zeros((int(tr_m.sum()), 1)), y_dev[tr_m])
        b0_oof[va_m] = b0_fold.predict(np.zeros((int(va_m.sum()), 1)))
        b0_fold_maes.append(compute_regression_metrics(y_dev[va_m], b0_oof[va_m])["mae"])
    if np.isnan(b0_oof).any():
        raise ValueError("B0 out-of-fold predictions missing for some dev pairs; cv_fold must cover 0..4")
    b0_cv_metrics = compute_regression_metrics(y_dev, b0_oof)

    b0_record = {
        "arm": "B0",
        "model_family": "MeanBaseline",
        "cv_mae_mean": b0_cv_metrics["mae"],
        "cv_mae_std": round(float(np.std(b0_fold_maes)), 4),
        "cv_rmse_mean": b0_cv_metrics["rmse"],
        "cv_r2_mean": b0_cv_metrics["r2"],
        "cv_spearman_rho_mean": b0_cv_metrics["spearman_rho"],
        "feature_dim": 0,
    }
    results_records.append(b0_record)

    # 1b. Persistence baseline (index FC carried forward; not a modelling arm)
    X_pers = np.column_stack([
        dev_pairs["index_log10_fc_same_day"].to_numpy(dtype=np.float64),
        dev_pairs["elapsed_days"].to_numpy(dtype=np.float64),
    ])
    pers = PersistenceBaseline(fc_col_idx=0).fit(X_pers, y_dev)
    pers_cv_m = compute_regression_metrics(y_dev, pers.predict(X_pers))
    results_records.append({
        "arm": "Persistence",
        "model_family": "PersistenceBaseline",
        "cv_mae_mean": pers_cv_m["mae"],
        "cv_mae_std": 0.0,
        "cv_rmse_mean": pers_cv_m["rmse"],
        "cv_r2_mean": pers_cv_m["r2"],
        "cv_spearman_rho_mean": pers_cv_m["spearman_rho"],
        "feature_dim": X_pers.shape[1],
    })

    # 2. Iterate through Modeling Arms
    for arm in arms:
        pipe_dev = C1FeaturePipeline(arm=arm, prevalence_threshold=0.10)
        pipe_dev.fit(dev_pairs, visit_store_df, omics_dict)

        X_dev, feat_names = pipe_dev.transform(dev_pairs, visit_store_df, omics_dict)
        feat_dim = X_dev.shape[1]
        # MicroTrace-Attn consumes sequences, which exist only for the longitudinal arms
        attn_arm = "MicroTrace-Attn" in families and arm in SEQUENCE_ARMS
        if attn_arm:
            raise NotImplementedError("use run_c1_v2 (Phase 3): MicroTrace-Attn is not run by the legacy level runner")

        fold_data: list[dict[str, Any]] = []
        for fold in range(5):
            train_mask = (dev_pairs["cv_fold"] != fold).to_numpy()
            val_mask = (dev_pairs["cv_fold"] == fold).to_numpy()

            fold_pipe = C1FeaturePipeline(arm=arm, prevalence_threshold=0.10)
            fold_pipe.fit(dev_pairs[train_mask], visit_store_df, omics_dict)

            X_f_train, _ = fold_pipe.transform(dev_pairs[train_mask], visit_store_df, omics_dict)
            X_f_val, _ = fold_pipe.transform(dev_pairs[val_mask], visit_store_df, omics_dict)
            y_f_train = y_dev[train_mask]
            y_f_val = y_dev[val_mask]

            fold_data.append({
                "groups_train": dev_pairs.loc[train_mask, "participant_id"].to_numpy(),
                "X_train": X_f_train,
                "X_val": X_f_val,
                "y_train": y_f_train,
                "y_val": y_f_val,
            })

        for fam_name in families:
            if fam_name == "MicroTrace-Attn":
                continue  # arm-gated: no sequence input outside M1_traj / M5 (Amendment s.4.5); raised above for those
            fold_maes: list[float] = []
            fold_rmses: list[float] = []
            fold_r2s: list[float] = []
            fold_rhos: list[float] = []

            for fold_idx, f_info in enumerate(fold_data):
                X_f_train = f_info["X_train"]
                X_f_val = f_info["X_val"]
                y_f_train = f_info["y_train"]
                y_f_val = f_info["y_val"]

                model_cls = MODEL_FAMILIES[fam_name]
                model = model_cls()
                if fam_name == "ElasticNet":
                    model.fit(X_f_train, y_f_train, f_info["groups_train"])
                else:
                    model.fit(X_f_train, y_f_train)
                preds_val = model.predict(X_f_val)

                f_metrics = compute_regression_metrics(y_f_val, preds_val)
                fold_maes.append(f_metrics["mae"])
                fold_rmses.append(f_metrics["rmse"])
                fold_r2s.append(f_metrics["r2"])
                fold_rhos.append(f_metrics["spearman_rho"])

            fam_record = {
                "arm": arm,
                "model_family": fam_name,
                "cv_mae_mean": round(float(np.mean(fold_maes)), 4),
                "cv_mae_std": round(float(np.std(fold_maes)), 4),
                "cv_rmse_mean": round(float(np.mean(fold_rmses)), 4),
                "cv_r2_mean": round(float(np.mean(fold_r2s)), 4),
                "cv_spearman_rho_mean": round(float(np.mean(fold_rhos)), 4),
                "feature_dim": feat_dim,
            }
            results_records.append(fam_record)

    results_df = pd.DataFrame(results_records)
    out_csv = reports_dir / "c1_model_benchmark_results.csv"
    results_df.to_csv(out_csv, index=False)

    summary_dict = {
        "benchmark_timestamp": datetime.now(timezone.utc).isoformat(),
        "evaluated_arms": list(arms),
        "evaluated_families": list(families),
        "dev_pairs_count": len(dev_pairs),
        "test_pairs_count": len(test_pairs) if test_pairs is not None else 0,
        "test_partition_status": "evaluated" if evaluate_test else "untouched_held_out",
        "cv_folds": 5,
        "best_cv_model": results_df.sort_values("cv_mae_mean").iloc[0].to_dict(),
        "summary_table": results_records,
    }
    out_json = reports_dir / "c1_model_summary.json"
    safe_json_dump(summary_dict, out_json)

    return summary_dict


def run_c1_delta_benchmark(
    cfg_path: str | Path,
    arms: tuple[str, ...] = MODELING_ARMS,
    families: tuple[str, ...] = (
        "ElasticNet",
        "RandomForest",
        "HistGradientBoosting",
        "MicroTrace-Attn-SmoothL1",
        "MicroTrace-Attn-L1",
    ),
    epochs_attn: int = 35,
    evaluate_test: bool = False,
    use_inner_val: bool = True,
    dev_pairs: pd.DataFrame | None = None,
    test_pairs: pd.DataFrame | None = None,
    visit_store_df: pd.DataFrame | None = None,
    omics_dict: dict[str, pd.DataFrame] | None = None,
    output_csv_name: str = "c1_trial1_delta_benchmark_results.csv",
    output_json_name: str = "c1_trial1_delta_summary.json",
) -> dict[str, Any]:
    """Execute Trial 1 Target Delta Formulation Benchmark.

    Formulation:
      Delta y = log10(FC_{t+1} + 1) - log10(FC_t + 1)
      hat{y}_{t+1} = log10(FC_t + 1) + hat{Delta y}

    Evaluates across candidate models on frozen 5-fold participant-grouped CV
    (dev N=371, 75 participants). Strictly holds the 20% test partition
    (N=74) untouched (PR-03, zero leakage invariant). When use_inner_val=True,
    early stopping for MicroTrace-Attn is performed on an inner participant split
    of training folds, preventing any validation leakage from outer evaluation folds.
    """
    from micro_trace.loading import load_yaml, resolve_project_paths
    from micro_trace.c1.features import (
        DEFAULT_ZERO_SUM_SAMPLES,
        C1FeaturePipeline,
        build_visit_trajectory_store,
        load_and_align_omics_tables,
    )

    project_paths = resolve_project_paths(cfg_path, strict=True)
    cfg_file = project_paths.config_path
    cfg = load_yaml(str(cfg_file))
    reports_dir = project_paths.c1_reports_dir

    if dev_pairs is None or (evaluate_test and test_pairs is None):
        cohort_csv = reports_dir / "c1_cohort_consecutive_0d.csv"
        if not cohort_csv.exists():
            raise FileNotFoundError(f"Cohort table not found at {cohort_csv}")
        pairs_df = pd.read_csv(cohort_csv)
        if dev_pairs is None:
            dev_pairs = pairs_df[pairs_df["partition"] == "dev"].copy()
        if evaluate_test and test_pairs is None:
            test_pairs = pairs_df[pairs_df["partition"] == "test"].copy()

    # Load Multi-Omics if not provided
    if omics_dict is None:
        omics_dict = load_and_align_omics_tables(cfg_file)

    # Load Metadata & Build Trajectory Store if not provided
    if visit_store_df is None:
        meta_file = project_paths.raw_data_dir / "metadata" / "hmp2_metadata_2018-08-20.csv"
        if not meta_file.exists():
            raise FileNotFoundError(f"Metadata file missing: {meta_file}")
        meta_df = pd.read_csv(meta_file, low_memory=False)
        schema_cfg = load_yaml(str(project_paths.schema_mapping_path))

        excluded_zero = cfg.get("excluded_zero_sum_samples", DEFAULT_ZERO_SUM_SAMPLES)
        visit_store_df = build_visit_trajectory_store(
            meta_df=meta_df,
            omics_dict=omics_dict,
            schema_cfg=schema_cfg,
            excluded_zero_sum_samples=excluded_zero,
        )

    # Level targets and Index Anchors
    y_dev_level = dev_pairs["future_log10_fc_plus_1"].to_numpy(dtype=np.float64)
    y_dev_idx = dev_pairs["index_log10_fc_same_day"].to_numpy(dtype=np.float64)
    delta_dev = y_dev_level - y_dev_idx

    results_records: list[dict[str, Any]] = []

    # 1. Baseline: Persistence (Delta = 0.0) evaluated fold-by-fold
    m0_fold_rec_maes: list[float] = []
    m0_fold_rec_rmses: list[float] = []
    m0_fold_rec_r2s: list[float] = []
    m0_fold_rec_rhos: list[float] = []

    for fold in range(5):
        val_mask = (dev_pairs["cv_fold"] == fold).to_numpy()
        y_val = y_dev_level[val_mask]
        idx_val = y_dev_idx[val_mask]
        d_val = delta_dev[val_mask]
        d_pred = np.zeros_like(d_val)
        rec_pred = idx_val.copy()

        f_m = compute_delta_regression_metrics(
            y_true_reconstructed=y_val,
            y_pred_reconstructed=rec_pred,
            delta_true=d_val,
            delta_pred=d_pred,
        )
        m0_fold_rec_maes.append(f_m["mae_reconstructed"])
        m0_fold_rec_rmses.append(f_m["rmse_reconstructed"])
        m0_fold_rec_r2s.append(f_m["r2_reconstructed"])
        m0_fold_rec_rhos.append(f_m["spearman_rho_reconstructed"])

    m0_record = {
        "arm": "Persistence",
        "model_family": "PersistenceBaseline",
        "cv_mae_reconstructed": round(float(np.mean(m0_fold_rec_maes)), 4),
        "cv_mae_delta": round(float(np.mean(m0_fold_rec_maes)), 4),
        "cv_directional_acc": None,  # directional accuracy does not apply to Persistence (Amendment s.4.2)
        "cv_spearman_rho_reconstructed": round(float(np.mean(m0_fold_rec_rhos)), 4),
        "cv_r2_reconstructed": round(float(np.mean(m0_fold_rec_r2s)), 4),
        "cv_rmse_reconstructed": round(float(np.mean(m0_fold_rec_rmses)), 4),
        "cv_mae_reconstructed_std": round(float(np.std(m0_fold_rec_maes)), 4),
        "feature_dim": 2,
    }
    results_records.append(m0_record)
    print(
        f"[Persistence Baseline] Reconstructed MAE: {m0_record['cv_mae_reconstructed']:.4f} (+/- {m0_record['cv_mae_reconstructed_std']:.4f}) | "
        f"Delta MAE: {m0_record['cv_mae_delta']:.4f} | R2: {m0_record['cv_r2_reconstructed']:.4f} | "
        f"Spearman rho: {m0_record['cv_spearman_rho_reconstructed']:.4f}",
        flush=True,
    )

    # 2. Iterate through Modeling Arms
    for arm in arms:
        print(f"[{datetime.now().strftime('%H:%M:%S')}] Processing Modeling Arm: {arm}", flush=True)

        # Pre-extract fold features strictly on training folds (PR-03 train-only invariant)
        fold_data: list[dict[str, Any]] = []
        feat_dim = 0

        for fold in range(5):
            train_mask = (dev_pairs["cv_fold"] != fold).to_numpy()
            val_mask = (dev_pairs["cv_fold"] == fold).to_numpy()

            fold_pipe = C1FeaturePipeline(arm=arm, prevalence_threshold=0.10)
            fold_pipe.fit(dev_pairs[train_mask], visit_store_df, omics_dict)

            X_f_train, _ = fold_pipe.transform(dev_pairs[train_mask], visit_store_df, omics_dict)
            X_f_val, _ = fold_pipe.transform(dev_pairs[val_mask], visit_store_df, omics_dict)
            feat_dim = X_f_train.shape[1]

            y_level_f_train = y_dev_level[train_mask]
            y_idx_f_train = y_dev_idx[train_mask]
            delta_f_train = delta_dev[train_mask]

            y_level_f_val = y_dev_level[val_mask]
            y_idx_f_val = y_dev_idx[val_mask]
            delta_f_val = delta_dev[val_mask]

            seq_f_train = None
            seq_f_val = None
            seq_inner_train = None
            seq_inner_val = None
            delta_inner_train = None
            delta_inner_val = None

            # MicroTrace-Attn consumes sequences, which exist only for the longitudinal arms
            needs_attn = any("MicroTrace-Attn" in f for f in families) and arm in SEQUENCE_ARMS
            if needs_attn:
                if not use_inner_val:
                    raise ValueError("use_inner_val=False is not allowed for MicroTrace-Attn (Amendment s.4.5)")
                train_df = dev_pairs[train_mask].copy()
                train_pids = np.unique(train_df["participant_id"].values)
                rng = np.random.default_rng(42 + fold)
                val_pids = set(rng.choice(train_pids, size=max(1, int(len(train_pids) * 0.2)), replace=False))
                inner_train_mask = ~train_df["participant_id"].isin(val_pids).to_numpy()
                inner_val_mask = train_df["participant_id"].isin(val_pids).to_numpy()

                # Inner pipeline fitted strictly on inner train participants
                inner_pipe = C1FeaturePipeline(arm=arm, prevalence_threshold=0.10)
                inner_pipe.fit(train_df[inner_train_mask], visit_store_df, omics_dict)

                seq_inner_train = inner_pipe.build_causal_sequences(train_df[inner_train_mask], visit_store_df, omics_dict)
                seq_inner_val = inner_pipe.build_causal_sequences(train_df[inner_val_mask], visit_store_df, omics_dict)
                delta_inner_train = delta_dev[train_mask][inner_train_mask]
                delta_inner_val = delta_dev[train_mask][inner_val_mask]

                # Refit and scoring sequences come from the pipeline fitted on 100% of the outer
                # training fold (the inner pipeline is used only to choose the stopping epoch)
                seq_f_train = fold_pipe.build_causal_sequences(dev_pairs[train_mask], visit_store_df, omics_dict)
                seq_f_val = fold_pipe.build_causal_sequences(dev_pairs[val_mask], visit_store_df, omics_dict)

            fold_data.append({
                "groups_train": dev_pairs.loc[train_mask, "participant_id"].to_numpy(),
                "X_train": X_f_train,
                "X_val": X_f_val,
                "delta_train": delta_f_train,
                "delta_val": delta_f_val,
                "y_level_val": y_level_f_val,
                "y_idx_val": y_idx_f_val,
                "seq_train": seq_f_train,
                "seq_val": seq_f_val,
                "seq_inner_train": seq_inner_train,
                "seq_inner_val": seq_inner_val,
                "delta_inner_train": delta_inner_train,
                "delta_inner_val": delta_inner_val,
            })

        # Evaluate Candidate Families
        for fam_name in families:
            if "MicroTrace-Attn" in fam_name and arm not in SEQUENCE_ARMS:
                continue  # arm-gated: no sequence input outside M1_traj / M5 (Amendment s.4.5)
            fold_rec_maes: list[float] = []
            fold_delta_maes: list[float] = []
            fold_dir_accs: list[float | None] = []
            fold_rec_rhos: list[float] = []
            fold_rec_r2s: list[float] = []
            fold_rec_rmses: list[float] = []

            for fold_idx, f_info in enumerate(fold_data):
                X_train = f_info["X_train"]
                X_val = f_info["X_val"]
                delta_train = f_info["delta_train"]
                delta_val = f_info["delta_val"]
                y_level_val = f_info["y_level_val"]
                y_idx_val = f_info["y_idx_val"]

                if "MicroTrace-Attn" in fam_name:
                    from micro_trace.c1.neural import fit_attn_inner_select_then_refit

                    loss_mode = "l1" if "-L1" in fam_name else "smooth_l1"
                    trainer, _best_epoch = fit_attn_inner_select_then_refit(
                        f_info["seq_inner_train"],
                        f_info["delta_inner_train"],
                        f_info["seq_inner_val"],
                        f_info["delta_inner_val"],
                        f_info["seq_train"],
                        delta_train,
                        random_state=42 + fold_idx,
                        use_inner_val=use_inner_val,
                        epochs=epochs_attn,
                        loss_type=loss_mode,
                        target_mode="delta",
                    )
                    pred_delta = trainer.predict(f_info["seq_val"])
                elif fam_name == "ElasticNet":
                    model = ElasticNetBenchmark(random_state=42 + fold_idx)
                    model.fit(X_train, delta_train, f_info["groups_train"])
                    pred_delta = model.predict(X_val)
                elif fam_name == "RandomForest":
                    model = RandomForestBenchmark(n_estimators=150, max_depth=8, random_state=42 + fold_idx)
                    model.fit(X_train, delta_train)
                    pred_delta = model.predict(X_val)
                elif fam_name == "HistGradientBoosting":
                    model = HistGradientBoostingBenchmark(max_iter=120, max_depth=5, random_state=42 + fold_idx)
                    model.fit(X_train, delta_train)
                    pred_delta = model.predict(X_val)
                else:
                    raise ValueError(f"Unknown family: {fam_name}")

                pred_reconstructed = y_idx_val + pred_delta
                f_m = compute_delta_regression_metrics(
                    y_true_reconstructed=y_level_val,
                    y_pred_reconstructed=pred_reconstructed,
                    delta_true=delta_val,
                    delta_pred=pred_delta,
                )

                fold_rec_maes.append(f_m["mae_reconstructed"])
                fold_delta_maes.append(f_m["mae_delta"])
                fold_dir_accs.append(f_m["directional_accuracy"])
                fold_rec_rhos.append(f_m["spearman_rho_reconstructed"])
                fold_rec_r2s.append(f_m["r2_reconstructed"])
                fold_rec_rmses.append(f_m["rmse_reconstructed"])

            mean_rec_mae = round(float(np.mean(fold_rec_maes)), 4)
            std_rec_mae = round(float(np.std(fold_rec_maes)), 4)
            mean_delta_mae = round(float(np.mean(fold_delta_maes)), 4)
            applicable_dir_accs = [d for d in fold_dir_accs if d is not None]
            mean_dir_acc = round(float(np.mean(applicable_dir_accs)), 2) if applicable_dir_accs else None
            dir_acc_text = "N/A" if mean_dir_acc is None else f"{mean_dir_acc:.1f}%"
            mean_r2 = round(float(np.mean(fold_rec_r2s)), 4)
            mean_rho = round(float(np.mean(fold_rec_rhos)), 4)
            mean_rmse = round(float(np.mean(fold_rec_rmses)), 4)

            print(
                f"  -> Arm {arm} | {fam_name}: Reconstructed MAE = {mean_rec_mae:.4f} (+/- {std_rec_mae:.4f}) | "
                f"Delta MAE = {mean_delta_mae:.4f} | Dir Acc = {dir_acc_text} | R2 = {mean_r2:.4f} | Rho = {mean_rho:.4f}",
                flush=True,
            )

            results_records.append({
                "arm": arm,
                "model_family": fam_name,
                "cv_mae_reconstructed": mean_rec_mae,
                "cv_mae_delta": mean_delta_mae,
                "cv_directional_acc": mean_dir_acc,
                "cv_spearman_rho_reconstructed": mean_rho,
                "cv_r2_reconstructed": mean_r2,
                "cv_rmse_reconstructed": mean_rmse,
                "cv_mae_reconstructed_std": std_rec_mae,
                "feature_dim": feat_dim,
            })

    results_df = pd.DataFrame(results_records)
    out_csv = reports_dir / output_csv_name
    results_df.to_csv(out_csv, index=False)
    logger.info(f"Saved Delta benchmark results to {out_csv}")

    best_model_row = results_df.sort_values("cv_mae_reconstructed").iloc[0].to_dict()

    summary_dict = {
        "benchmark_timestamp": datetime.now(timezone.utc).isoformat(),
        "target_formulation": "Delta_y = log10(FC_{t+1} + 1) - log10(FC_t + 1)",
        "reconstructed_formulation": "hat{y}_{t+1} = log10(FC_t + 1) + hat{Delta y}",
        "persistence_baseline_mae": round(compute_persistence_mae(y_dev_level, y_dev_idx), 4),
        "evaluated_arms": list(arms),
        "evaluated_families": list(families),
        "dev_pairs_count": len(dev_pairs),
        "test_pairs_count": len(test_pairs) if test_pairs is not None else 0,
        "test_partition_status": "evaluated" if evaluate_test else "untouched_held_out",
        "cv_folds": 5,
        "best_cv_model": best_model_row,
        "summary_table": results_records,
    }

    out_json = reports_dir / output_json_name
    safe_json_dump(summary_dict, out_json)
    logger.info(f"Saved Delta benchmark summary to {out_json}")

    return summary_dict
