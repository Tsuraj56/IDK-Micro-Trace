"""Phase P2 (C2) Linear Mixed-Effects (LME) and Guilds.

Implements:
  - Dual outcome scope (ADR-002):
      1. Current FC (same-day MGX+FC visits, N=503 raw / 502 non-zero-sum)
      2. Future FC (consecutive next-FC pairs, N=445 total / 371 dev pairs)
  - Strict train-only compositional preprocessing (PR-03):
      prevalence >= 10% on dev/train fold, pseudocount = 0.5 * min positive, CLR.
  - Participant random-intercept Linear Mixed-Effects (1 | participant_id)
    with Benjamini-Hochberg FDR control per hypothesis family.
  - Subtype directional consistency audit (CD, UC, nonIBD).
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import optimize, stats

from micro_trace.c1.features import default_guilds_cfg, guild_feature_columns

logger = logging.getLogger(__name__)

# Guild columns come from the frozen allowlist (paths.guilds_v2_path in c1_config.yaml, ADR-017);
# the three diversity summaries are not guilds and are listed explicitly.
GUILD_FEATURE_COLS = guild_feature_columns(default_guilds_cfg()) + [
    "shannon_species",
    "simpson_species",
    "species_richness",
]


CLEANED_COVARIATES = [
    "consent_age", "consent_age_is_missing",
    "age_at_diagnosis", "age_at_diagnosis_is_missing",
    "sex_male", "sex_is_missing",
    "site_name", "site_name_is_missing",
    "antibiotics", "antibiotics_is_missing",
    "immunosuppressants", "immunosuppressants_is_missing",
    "log_read_depth", "log_read_depth_is_missing",
]


def _require_columns(df: pd.DataFrame, cols: list[str], source: Path) -> None:
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise KeyError(f"{source} is missing required cleaned columns: {missing}")


def build_c2_current_fc_cohort(
    current_fc_cohort_path: Path,
    dev_only: bool = True,
    ibd_only: bool = False,
    drop_flagged_zero_sum: bool = True,
) -> pd.DataFrame:
    """Build the Current FC cohort from the cleaned c2_current_fc_cohort.csv.

    Excludes visits flagged `is_zero_sum_mgx_sample` unless `drop_flagged_zero_sum` is False (the
    C2 v2 runner then excludes failed profiles per family from the abundance tables instead); no
    raw metadata is read and nothing is imputed.
    """
    path = Path(current_fc_cohort_path)
    if not path.exists():
        raise FileNotFoundError(f"Cleaned current-FC cohort table not found: {path}")
    cur = pd.read_csv(path, low_memory=False)
    _require_columns(
        cur,
        ["collection_event_id", "participant_id", "is_ibd", "partition", "cv_fold", "event_date",
         "visit_num", "is_zero_sum_mgx_sample", "fc_log10"] + CLEANED_COVARIATES,
        path,
    )
    if drop_flagged_zero_sum:
        cur = cur[~cur["is_zero_sum_mgx_sample"].astype(bool)].copy()
    if dev_only:
        cur = cur[cur["partition"] == "dev"].copy()
    if ibd_only:
        cur = cur[cur["is_ibd"].astype(bool)].copy()
    cur["target_fc_log10"] = cur["fc_log10"].astype(float)
    return cur.sort_values(["participant_id", "event_date", "visit_num"]).reset_index(drop=True)


def build_c2_future_fc_cohort(
    consecutive_cohort_path: Path,
    trajectory_store_path: Path,
    dev_only: bool = True,
) -> pd.DataFrame:
    """Build Future FC cohort (consecutive next-FC pairs, excluding zero-sum MGX).

    Covariates are the cleaned columns persisted in the consecutive cohort table.
    """
    consec = pd.read_csv(consecutive_cohort_path, low_memory=False)
    store = pd.read_csv(trajectory_store_path, low_memory=False)
    _require_columns(consec, ["is_zero_sum_mgx_sample", "partition"] + CLEANED_COVARIATES, Path(consecutive_cohort_path))

    consec = consec[~consec["is_zero_sum_mgx_sample"].astype(bool)].copy()
    if dev_only:
        consec = consec[consec["partition"] == "dev"].copy()

    guild_cols = ["collection_event_id", "clean_mgx_sample_id"] + [
        c for c in GUILD_FEATURE_COLS if c in store.columns
    ]
    store_sub = store[guild_cols].drop_duplicates(subset=["collection_event_id"], keep="first")

    merged = consec.merge(
        store_sub,
        left_on="index_collection_event",
        right_on="collection_event_id",
        how="left",
    )
    merged["target_fc_log10"] = merged["future_log10_fc_plus_1"].astype(float)
    merged["clean_mgx_sample_id"] = merged["clean_mgx_sample_id"].fillna(merged["index_mgx_sample_id"])
    merged = merged.sort_values(["participant_id", "index_date", "index_visit_num"]).reset_index(drop=True)
    return merged


def fit_transform_clr_train_only(
    relab_df: pd.DataFrame,
    train_sample_ids: list[str],
    eval_sample_ids: list[str] | None = None,
    prevalence_threshold: float = 0.10,
) -> tuple[pd.DataFrame, pd.DataFrame | None, list[str], float]:
    """Fit prevalence filter (>=10%) and pseudocount on train_sample_ids ONLY, then CLR-transform."""
    if "Unnamed: 0" in relab_df.columns:
        df = relab_df.set_index("Unnamed: 0")
    else:
        df = relab_df.copy()
    df.index = df.index.astype(str)

    train_idx = [s for s in train_sample_ids if s in df.index]
    if not train_idx:
        raise ValueError("No training sample IDs found in abundance table.")

    train_mat = df.loc[train_idx].astype(float)
    prevalence = (train_mat > 0.0).mean(axis=0)
    kept_cols = prevalence[prevalence >= prevalence_threshold].index.tolist()
    if not kept_cols:
        raise ValueError(f"No features passed prevalence >= {prevalence_threshold} in training set.")

    train_sub = train_mat[kept_cols]
    pos_vals = train_sub.values[train_sub.values > 0.0]
    pseudocount = 0.5 * float(np.min(pos_vals)) if len(pos_vals) > 0 else 1e-6

    def _clr(sub_df: pd.DataFrame) -> pd.DataFrame:
        x = np.log(sub_df.values + pseudocount)
        x_clr = x - np.mean(x, axis=1, keepdims=True)
        return pd.DataFrame(x_clr, index=sub_df.index, columns=sub_df.columns)

    train_clr = _clr(train_sub)
    eval_clr = None
    if eval_sample_ids is not None:
        eval_idx = [s for s in eval_sample_ids if s in df.index]
        eval_sub = df.loc[eval_idx, kept_cols].astype(float)
        eval_clr = _clr(eval_sub)

    return train_clr, eval_clr, kept_cols, pseudocount


def attach_features(
    cohort_df: pd.DataFrame,
    feature_table: pd.DataFrame,
    key: str = "clean_mgx_sample_id",
    zero_sum_col: str = "is_zero_sum_mgx_sample",
) -> pd.DataFrame:
    """Left-join feature columns onto the cohort by `key`, strictly.

    `feature_table` is keyed by `key` (a column of that name, or its index). Raises if a cohort
    row's key is absent from the table, unless that row is flagged zero-sum in `zero_sum_col`
    (its feature values are then NaN, never filled). Also raises on duplicate table keys and on
    feature columns that already exist in the cohort.
    """
    if key not in cohort_df.columns:
        raise KeyError(f"cohort is missing key column {key!r}")
    table = feature_table
    if key in table.columns:
        table = table.set_index(key)
    table = table.copy()
    table.index = table.index.astype(str)
    if table.index.has_duplicates:
        raise ValueError(f"feature table has duplicate {key} values")
    overlap = [c for c in table.columns if c in cohort_df.columns]
    if overlap:
        raise ValueError(f"feature columns already present in cohort: {overlap[:5]}")

    keys = cohort_df[key].astype(str)
    absent = ~keys.isin(table.index)
    if zero_sum_col in cohort_df.columns:
        zero_sum = cohort_df[zero_sum_col].astype(bool)
    else:
        zero_sum = pd.Series(False, index=cohort_df.index)
    bad = absent & ~zero_sum
    if bad.any():
        raise ValueError(
            f"{int(bad.sum())} cohort rows have {key} missing from the feature table "
            f"and are not zero-sum flagged: {keys[bad].tolist()[:5]}"
        )
    feats = table.reindex(keys.values)
    feats.index = cohort_df.index
    return pd.concat([cohort_df, feats], axis=1)


# ---------------------------------------------------------------------------------------------
# Mundlak design
# ---------------------------------------------------------------------------------------------

_ZERO_VAR_TOL = 1e-12
_COLLINEAR_TOL = 1e-8


def _participant_mean(values: np.ndarray, inv: np.ndarray, n_groups: int) -> np.ndarray:
    sums = np.bincount(inv, weights=values, minlength=n_groups)
    counts = np.bincount(inv, minlength=n_groups)
    return (sums / counts)[inv]


def build_mundlak_design(
    df: pd.DataFrame,
    feature_col: str,
    group_col: str = "participant_id",
    time_varying: tuple[str, ...] = ("log_read_depth", "antibiotics", "immunosuppressants"),
    time_invariant_numeric: tuple[str, ...] = ("consent_age", "sex_male"),
    categorical: tuple[str, ...] = ("diagnosis", "site_name"),
) -> tuple[np.ndarray, list[str], dict[str, Any]]:
    """Mundlak design for the RQ2a participant random-intercept model (Amendment 1 section 5.1).

    Columns in order: `intercept`, `x_within` (feature minus participant mean, divided by the
    pooled within-participant SD sqrt(sum (x - xbar_g)^2 / (n - G))), `x_between` (participant
    mean, unscaled), then `<cov>_within` / `<cov>_between` per time-varying covariate, the
    uncentered time-invariant numeric covariates, `drop_first` dummies of each categorical over
    the sorted levels observed in `df` (reference = first), and `<cov>_is_missing` indicators for
    every covariate with a missing value in `df`. Missing numeric values are replaced by the mean
    of the observed values (before the within/between split), always together with the indicator.
    A missing categorical value gets all-zero dummies (reference level) together with its
    indicator. Zero-variance and exactly collinear columns are dropped and listed in
    `info["dropped"]`. `info` also holds `p_between`, `G` and `n`.
    """
    for col in (feature_col, group_col, *time_varying, *time_invariant_numeric, *categorical):
        if col not in df.columns:
            raise KeyError(f"design column {col!r} not in dataframe")
    n = len(df)
    groups = df[group_col]
    if groups.isna().any():
        raise ValueError(f"{group_col} contains missing values")
    _, inv = np.unique(groups.astype(str).values, return_inverse=True)
    n_groups = int(inv.max()) + 1 if n else 0

    x = pd.to_numeric(df[feature_col], errors="coerce").to_numpy(dtype=float)
    if not np.isfinite(x).all():
        raise ValueError(f"feature {feature_col!r} has missing or non-finite values in the fit sample")
    if n - n_groups < 1:
        raise ValueError("no within-participant degrees of freedom (n - G < 1)")
    x_mean_g = _participant_mean(x, inv, n_groups)
    ss_within = float(np.sum((x - x_mean_g) ** 2))
    pooled_sd = float(np.sqrt(ss_within / (n - n_groups)))
    if not pooled_sd > _ZERO_VAR_TOL:
        raise ValueError(f"feature {feature_col!r} has zero within-participant variance")

    cols: dict[str, np.ndarray] = {
        "intercept": np.ones(n, dtype=float),
        "x_within": (x - x_mean_g) / pooled_sd,
        "x_between": x_mean_g,
    }
    missing_flags: dict[str, np.ndarray] = {}

    def _numeric(col: str) -> np.ndarray:
        vals = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)
        miss = ~np.isfinite(vals)
        if miss.any():
            if miss.all():
                raise ValueError(f"covariate {col!r} is entirely missing in the fit sample")
            missing_flags[col] = miss.astype(float)
            vals = np.where(miss, vals[~miss].mean(), vals)
        return vals

    for col in time_varying:
        vals = _numeric(col)
        mean_g = _participant_mean(vals, inv, n_groups)
        cols[f"{col}_within"] = vals - mean_g
        cols[f"{col}_between"] = mean_g
    for col in time_invariant_numeric:
        cols[col] = _numeric(col)
    for col in categorical:
        raw = df[col]
        miss = raw.isna().to_numpy()
        if miss.all():
            raise ValueError(f"covariate {col!r} is entirely missing in the fit sample")
        if miss.any():
            missing_flags[col] = miss.astype(float)
        levels = sorted(raw[~miss].astype(str).unique())
        as_str = raw.astype(str).to_numpy()
        for level in levels[1:]:
            cols[f"{col}_{level}"] = ((as_str == level) & ~miss).astype(float)
    for col, flag in missing_flags.items():
        cols[f"{col}_is_missing"] = flag

    names = list(cols)
    dropped: list[dict[str, str]] = []
    kept: list[str] = []
    basis = np.empty((n, 0))
    for name in names:
        v = cols[name]
        if name != "intercept" and float(np.std(v)) <= _ZERO_VAR_TOL:
            dropped.append({"column": name, "reason": "zero_variance"})
            continue
        if kept:
            coef, *_ = np.linalg.lstsq(basis, v, rcond=None)
            resid = float(np.linalg.norm(v - basis @ coef))
            if resid <= _COLLINEAR_TOL * max(float(np.linalg.norm(v)), 1.0):
                dropped.append({"column": name, "reason": "collinear"})
                continue
        kept.append(name)
        basis = np.column_stack([basis, v])

    p_between = sum(1 for name in kept if not name.endswith("_within"))
    info = {"p_between": int(p_between), "dropped": dropped, "G": n_groups, "n": n}
    return basis, kept, info


# ---------------------------------------------------------------------------------------------
# Exact profile REML for a participant random intercept
# ---------------------------------------------------------------------------------------------

_LOG_GAMMA_LO = -12.0
_LOG_GAMMA_HI = 12.0
_LOG_GAMMA_GRID = 97
_BRENT_XATOL = 1e-12
_BRENT_MAXITER = 500


def _group_codes(groups: np.ndarray, n: int) -> tuple[np.ndarray, int]:
    _, inv = np.unique(np.asarray(groups).astype(str), return_inverse=True)
    if len(inv) != n:
        raise ValueError("groups length does not match number of rows")
    return inv, int(inv.max()) + 1


def fit_reml_random_intercept(X: np.ndarray, y: np.ndarray, groups: np.ndarray) -> dict[str, Any]:
    """Exact profile REML for y = X b + u_g + e, u_g ~ N(0, s2_u), e ~ N(0, s2_e).

    With gamma = s2_u / s2_e, V_g = I + gamma 11' and V_g^{-1} = I - c_g 11', c_g = gamma / (1 + n_g
    gamma). For fixed gamma: b(gamma) = (X'V^-1 X)^-1 X'V^-1 y, rss_w = r'V^-1 r,
    s2_e(gamma) = rss_w / (n - p), and the profiled -2 REML (up to a constant) is
    (n - p) log s2_e + sum_g log(1 + n_g gamma) + log det(X'V^-1 X).
    gamma is searched on a log grid over [exp(-12), exp(12)], the best cell is refined with a
    tight bounded Brent search on log gamma, and gamma = 0 is checked as the boundary. A best
    grid point at the upper end (gamma unbounded) is reported as not converged.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    if X.ndim != 2 or y.ndim != 1 or X.shape[0] != y.shape[0]:
        raise ValueError("X must be (n, p) and y (n,) with matching n")
    if not (np.isfinite(X).all() and np.isfinite(y).all()):
        raise ValueError("X and y must be finite")
    n, p = X.shape
    if n - p < 1:
        raise ValueError(f"need n > p (n={n}, p={p})")
    inv, n_groups = _group_codes(groups, n)
    n_g = np.bincount(inv, minlength=n_groups).astype(float)
    s_x = np.zeros((n_groups, p))
    np.add.at(s_x, inv, X)
    s_y = np.bincount(inv, weights=y, minlength=n_groups)
    xtx = X.T @ X
    xty = X.T @ y

    def _profile(gamma: float) -> tuple[float, np.ndarray, np.ndarray, float]:
        c = gamma / (1.0 + n_g * gamma)
        a = xtx - (s_x * c[:, None]).T @ s_x
        b = xty - s_x.T @ (c * s_y)
        beta = np.linalg.solve(a, b)
        resid = y - X @ beta
        s_r = s_y - s_x @ beta
        rss_w = float(resid @ resid - np.sum(c * s_r**2))
        if not rss_w > 0.0:
            raise ValueError("non-positive weighted residual sum of squares (degenerate fit)")
        sign, logdet_a = np.linalg.slogdet(a)
        if sign <= 0:
            raise ValueError("X'V^-1 X is not positive definite (rank-deficient design)")
        obj = (n - p) * np.log(rss_w / (n - p)) + float(np.sum(np.log1p(n_g * gamma))) + logdet_a
        return float(obj), beta, a, rss_w

    def _obj_log(log_gamma: float) -> float:
        return _profile(float(np.exp(log_gamma)))[0]

    grid = np.linspace(_LOG_GAMMA_LO, _LOG_GAMMA_HI, _LOG_GAMMA_GRID)
    vals = np.array([_obj_log(g) for g in grid])
    n_iter = len(grid)
    best = int(np.argmin(vals))
    obj_zero = _profile(0.0)[0]

    if best == len(grid) - 1:
        converged = False
        gamma_hat, obj_hat = float(np.exp(grid[-1])), float(vals[-1])
    else:
        lo = grid[max(best - 1, 0)]
        hi = grid[best + 1]
        opt = optimize.minimize_scalar(
            _obj_log,
            bounds=(lo, hi),
            method="bounded",
            options={"xatol": _BRENT_XATOL, "maxiter": _BRENT_MAXITER},
        )
        n_iter += int(opt.nit)
        converged = bool(opt.success)
        gamma_hat, obj_hat = float(np.exp(opt.x)), float(opt.fun)
        if vals[best] < obj_hat:
            gamma_hat, obj_hat = float(np.exp(grid[best])), float(vals[best])
    boundary = bool(obj_zero <= obj_hat)
    if boundary:
        gamma_hat, obj_hat = 0.0, obj_zero

    _, beta, a, rss_w = _profile(gamma_hat)
    sigma2_e = rss_w / (n - p)
    cov_beta = sigma2_e * np.linalg.inv(a)
    finite = bool(np.isfinite(beta).all() and np.isfinite(cov_beta).all() and np.isfinite(sigma2_e))
    return {
        "beta": beta,
        "cov_beta": cov_beta,
        "gamma": gamma_hat,
        "sigma2_e": float(sigma2_e),
        "sigma2_u": float(gamma_hat * sigma2_e),
        "boundary": boundary,
        "converged": bool(converged and finite),
        "n_iter": int(n_iter),
        "objective": float(obj_hat),
    }


def _nan_result(n_obs: int, n_groups: int, status: str, reason: str) -> dict[str, Any]:
    return {
        "beta": np.nan, "se": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_value": np.nan,
        "direction": "undetermined", "converged": False, "method": "reml_1d_profile",
        "n_obs": int(n_obs), "n_participants": int(n_groups),
        "beta_within": np.nan, "se_within": np.nan, "t_within": np.nan, "df_t": np.nan,
        "p_within": np.nan, "beta_between": np.nan, "boundary": False, "gamma": np.nan,
        "p_between": np.nan, "dropped_columns": "", "status": status, "status_reason": reason,
    }


def fit_lme_single_feature(
    df: pd.DataFrame,
    feature_values: np.ndarray,
    outcome_col: str = "target_fc_log10",
    group_col: str = "participant_id",
    time_varying: tuple[str, ...] = ("log_read_depth", "antibiotics", "immunosuppressants"),
    time_invariant_numeric: tuple[str, ...] = ("consent_age", "sex_male"),
    categorical: tuple[str, ...] = ("diagnosis", "site_name"),
    min_obs: int = 15,
    min_participants: int = 5,
    estimate_only_if_no_df: bool = False,
) -> dict[str, Any]:
    """RQ2a fit: outcome ~ Mundlak(feature, covariates) + (1 | participant), exact profile REML.

    `estimate_only_if_no_df=True` is used only by the Phase 6 C2 one-shot replication (Amendment 5.2 item 5,
    which needs beta_within for sign concordance and correlation and no test-set inference): when
    df = G - p_between < 1 but the REML fit itself is identified, beta_within/SE are still estimated and
    t, p and CI stay NaN with status "estimate_only" (post-freeze fix, ledger I-044).

    Inference on `x_within` (standardised by the pooled within-participant SD) is Wald-t with
    df = G - p_between (Amendment 1 section 5.1). Rows with a missing outcome or feature are
    dropped; covariate gaps follow `build_mundlak_design`. Fits that cannot be run (n < `min_obs`,
    G < `min_participants`, zero within-participant variance, df <= 0) return NaN statistics with
    status "insufficient_data", never 0 or 1.
    """
    work = df.copy()
    work["_y"] = pd.to_numeric(df[outcome_col], errors="coerce").to_numpy(dtype=float)
    work["_x"] = pd.to_numeric(pd.Series(np.asarray(feature_values), index=df.index), errors="coerce")
    work = work[np.isfinite(work["_y"].to_numpy()) & np.isfinite(work["_x"].to_numpy())]
    work = work.reset_index(drop=True)
    n_obs = len(work)
    n_groups = int(work[group_col].astype(str).nunique()) if n_obs else 0
    if n_obs < min_obs or n_groups < min_participants:
        return _nan_result(n_obs, n_groups, "insufficient_data", "too_few_observations_or_participants")
    within_ss = float(np.sum((work["_x"] - work.groupby(group_col)["_x"].transform("mean")) ** 2))
    if not within_ss > _ZERO_VAR_TOL:
        return _nan_result(n_obs, n_groups, "insufficient_data", "zero_within_participant_variance")

    X, names, info = build_mundlak_design(
        work, "_x", group_col, time_varying, time_invariant_numeric, categorical
    )
    df_t = info["G"] - info["p_between"]
    no_df = df_t < 1
    if n_obs - X.shape[1] < 1 or (no_df and not estimate_only_if_no_df):
        return _nan_result(n_obs, n_groups, "insufficient_data", "non_positive_degrees_of_freedom")

    fit = fit_reml_random_intercept(X, work["_y"].to_numpy(dtype=float), work[group_col].to_numpy())
    dropped_txt = ";".join(f"{d['column']}:{d['reason']}" for d in info["dropped"])
    if not fit["converged"]:
        out = _nan_result(n_obs, n_groups, "not_converged", "optimiser_did_not_converge")
        out.update({
            "boundary": bool(fit["boundary"]), "gamma": float(fit["gamma"]),
            "p_between": int(info["p_between"]), "dropped_columns": dropped_txt, "df_t": float(df_t),
        })
        return out

    iw = names.index("x_within")
    beta = float(fit["beta"][iw])
    se = float(np.sqrt(fit["cov_beta"][iw, iw]))
    if no_df:  # estimate_only_if_no_df: point estimate without Wald-t inference
        out = _nan_result(n_obs, n_groups, "estimate_only", "non_positive_degrees_of_freedom")
        out.update({
            "beta": beta, "se": se, "beta_within": beta, "se_within": se, "converged": True,
            "direction": "positive" if beta > 0 else ("negative" if beta < 0 else "neutral"),
            "beta_between": float(fit["beta"][names.index("x_between")]), "boundary": bool(fit["boundary"]),
            "gamma": float(fit["gamma"]), "p_between": int(info["p_between"]), "dropped_columns": dropped_txt,
            "df_t": float(df_t),
        })
        return out
    t_stat = beta / se
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=df_t))
    t_crit = float(stats.t.ppf(0.975, df=df_t))
    beta_between = float(fit["beta"][names.index("x_between")])
    direction = "positive" if beta > 0 else ("negative" if beta < 0 else "neutral")
    return {
        "beta": beta, "se": se, "ci_low": beta - t_crit * se, "ci_high": beta + t_crit * se,
        "p_value": p_val, "direction": direction, "converged": True, "method": "reml_1d_profile",
        "n_obs": int(n_obs), "n_participants": int(n_groups),
        "beta_within": beta, "se_within": se, "t_within": float(t_stat), "df_t": float(df_t),
        "p_within": p_val, "beta_between": beta_between, "boundary": bool(fit["boundary"]),
        "gamma": float(fit["gamma"]), "p_between": int(info["p_between"]),
        "dropped_columns": dropped_txt,
        "status": "boundary" if fit["boundary"] else "ok", "status_reason": "",
    }


def fit_within_estimator(
    df: pd.DataFrame,
    feature_values: np.ndarray,
    outcome_col: str = "target_fc_log10",
    group_col: str = "participant_id",
    time_varying: tuple[str, ...] = ("log_read_depth", "antibiotics", "immunosuppressants"),
    time_invariant_numeric: tuple[str, ...] = ("consent_age", "sex_male"),
    categorical: tuple[str, ...] = ("diagnosis", "site_name"),
    min_obs: int = 15,
    min_participants: int = 5,
) -> dict[str, Any]:
    """Fixed-effects (within) estimate of the RQ2a `x_within` coefficient, without between-participant terms.

    Uses the same rows, the same standardised `x_within` and the same within-participant covariate columns
    as `build_mundlak_design`, and regresses the participant-demeaned outcome on them by OLS. Because the
    Mundlak design carries a participant mean for every time-varying regressor, this equals the REML
    `beta_within` (Mundlak 1978); it stays identified when the between-participant part is not, as at the
    13-participant test set. Used only by the Phase 6 C2 one-shot replication (ledger I-046), which needs
    beta_within for sign concordance and correlation and no test-set inference: SE, t, p and CI stay NaN.
    """
    work = df.copy()
    work["_y"] = pd.to_numeric(df[outcome_col], errors="coerce").to_numpy(dtype=float)
    work["_x"] = pd.to_numeric(pd.Series(np.asarray(feature_values), index=df.index), errors="coerce")
    work = work[np.isfinite(work["_y"].to_numpy()) & np.isfinite(work["_x"].to_numpy())]
    work = work.reset_index(drop=True)
    n_obs = len(work)
    n_groups = int(work[group_col].astype(str).nunique()) if n_obs else 0
    if n_obs < min_obs or n_groups < min_participants:
        return _nan_result(n_obs, n_groups, "insufficient_data", "too_few_observations_or_participants")
    within_ss = float(np.sum((work["_x"] - work.groupby(group_col)["_x"].transform("mean")) ** 2))
    if not within_ss > _ZERO_VAR_TOL:
        return _nan_result(n_obs, n_groups, "insufficient_data", "zero_within_participant_variance")
    X, names, info = build_mundlak_design(
        work, "_x", group_col, time_varying, time_invariant_numeric, categorical
    )
    w_idx = [i for i, name in enumerate(names) if name.endswith("_within")]
    Xw = X[:, w_idx]
    if np.linalg.matrix_rank(Xw) < Xw.shape[1] or n_obs - n_groups - Xw.shape[1] < 1:
        return _nan_result(n_obs, n_groups, "insufficient_data", "within_design_not_identified")
    y = work["_y"].to_numpy(dtype=float)
    y_dm = y - work.groupby(group_col)["_y"].transform("mean").to_numpy(dtype=float)
    coef, *_ = np.linalg.lstsq(Xw, y_dm, rcond=None)
    beta = float(coef[[names[i] for i in w_idx].index("x_within")])
    out = _nan_result(n_obs, n_groups, "estimate_only", "within_estimator_no_inference")
    out.update({
        "beta": beta, "beta_within": beta, "converged": True, "method": "within_fe",
        "direction": "positive" if beta > 0 else ("negative" if beta < 0 else "neutral"),
        "p_between": int(info["p_between"]),
        "dropped_columns": ";".join(f"{d['column']}:{d['reason']}" for d in info["dropped"]),
    })
    return out


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    """BH step-up q-values; the whole (finite, in [0, 1]) array is the family."""
    p = np.asarray(p_values, dtype=float)
    if not np.isfinite(p).all() or (p < 0).any() or (p > 1).any():
        raise ValueError("BH requires finite p-values in [0, 1]")
    m = len(p)
    if m == 0:
        return p.copy()
    order = np.argsort(p)
    q = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.clip(q, 0.0, 1.0)
    return out


def run_lme_family_scan(
    cohort_df: pd.DataFrame,
    feature_df: pd.DataFrame,
    family_name: str,
    target_name: str,
    outcome_col: str = "target_fc_log10",
    design_kwargs: dict[str, Any] | None = None,
    n_jobs: int = 1,
) -> pd.DataFrame:
    """Fit every feature of a family (rows of `feature_df` aligned to `cohort_df`), BH on p_within.

    Non-converged and insufficient-data features stay in the BH denominator with p = 1.0 for the
    BH computation only; their reported p_within and fdr_bh stay NaN. Counts are added as columns
    (`n_tests`, `n_not_converged`, `n_insufficient`, `n_boundary`) and logged. `n_jobs` > 1 fits
    the features in parallel (joblib, column order kept, so the output is identical).
    """
    if len(feature_df) != len(cohort_df):
        raise ValueError("feature_df and cohort_df must have the same number of rows")
    kwargs = dict(design_kwargs or {})
    def _fit(col: str) -> dict[str, Any]:
        res = fit_lme_single_feature(
            df=cohort_df,
            feature_values=feature_df[col].to_numpy(),
            outcome_col=outcome_col,
            group_col="participant_id",
            **kwargs,
        )
        res["feature"] = col
        res["family"] = family_name
        res["target"] = target_name
        return res

    columns = list(feature_df.columns)
    if n_jobs == 1:
        rows = [_fit(c) for c in columns]
    else:
        rows = Parallel(n_jobs=n_jobs)(delayed(_fit)(c) for c in columns)

    out = pd.DataFrame(rows)
    if len(out) == 0:
        for c in ("fdr_bh", "n_tests", "n_not_converged", "n_insufficient", "n_boundary"):
            out[c] = []
        return out
    p_raw = out["p_within"].to_numpy(dtype=float)
    usable = np.isfinite(p_raw)
    q = benjamini_hochberg(np.where(usable, p_raw, 1.0))
    out["fdr_bh"] = np.where(usable, q, np.nan)
    n_nc = int((out["status"] == "not_converged").sum())
    n_ins = int((out["status"] == "insufficient_data").sum())
    n_bd = int((out["status"] == "boundary").sum())
    out["n_tests"] = len(out)
    out["n_not_converged"] = n_nc
    out["n_insufficient"] = n_ins
    out["n_boundary"] = n_bd
    if n_nc or n_ins or n_bd:
        logger.warning(
            "LME family %s/%s: %d tests, %d not converged and %d insufficient (both kept in the BH "
            "denominator), %d boundary fits",
            family_name, target_name, len(out), n_nc, n_ins, n_bd,
        )
    return out.sort_values(["fdr_bh", "p_within", "feature"], ascending=True).reset_index(drop=True)


def run_subtype_sensitivity(
    cohort_df: pd.DataFrame,
    feature_df: pd.DataFrame,
    features_to_check: list[str],
    target_name: str,
    design_kwargs: dict[str, Any] | None = None,
) -> pd.DataFrame:
    """Check directional consistency across CD, UC, and nonIBD subtypes."""
    kwargs = dict(design_kwargs or {})
    kwargs.setdefault("categorical", ("site_name",))
    rows = []
    for diag in ["CD", "UC", "nonIBD"]:
        sub = cohort_df[cohort_df["diagnosis"] == diag].reset_index(drop=True)
        mask = (cohort_df["diagnosis"] == diag).values
        sub_feat = feature_df.loc[mask].reset_index(drop=True)
        for feat in features_to_check:
            if feat not in sub_feat.columns:
                continue
            res = fit_lme_single_feature(
                sub, sub_feat[feat].values, **kwargs
            )
            res["feature"] = feat
            res["diagnosis_subgroup"] = diag
            res["target"] = target_name
            rows.append(res)
    return pd.DataFrame(rows)
