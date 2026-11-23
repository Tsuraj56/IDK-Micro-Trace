"""T-2.8: exact 1D profile REML, Mundlak design and Wald-t inference for RQ2a (Amendment 1 section 5.1).

statsmodels reference settings (documented): `MixedLM(endog, exog, groups).fit(reml=True,
method=["bfgs"], gtol=1e-12, maxiter=2000)` (L-BFGS hits a singular line-search step on these
problems). The fixed-effect covariance of the reference is rebuilt from statsmodels' fitted
`scale` and `cov_re` as the GLS covariance `(X' V^-1 X)^-1`. `MixedLMResults.bse_fe` is NOT used
for the synthetic SE parity because statsmodels derives it from the inverse of the full
(fixed + variance parameters) Hessian, which includes fixed-variance cross terms and differs from
the GLS covariance by up to ~1e-2 relative on the synthetic sets (printed by the tests). On the real IBD
fits the literal `bse_fe` also agrees with our SE to < 1e-6 and is asserted there.
"""

from __future__ import annotations

import os
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy import stats

from micro_trace.c2 import lme_signatures
from micro_trace.c2.lme_signatures import (
    attach_features,
    benjamini_hochberg,
    build_c2_current_fc_cohort,
    build_mundlak_design,
    fit_lme_single_feature,
    fit_reml_random_intercept,
    fit_transform_clr_train_only,
    run_lme_family_scan,
)

PARITY_TOL = 1e-6
PKG_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = PKG_ROOT.parent
EVIDENCE_DIR = REPO_ROOT / ".orchestrator" / "v2" / "tasks" / "T-2.8" / "evidence"
PARITY_LOG: dict[str, float] = {"synthetic_beta": 0.0, "synthetic_se": 0.0, "real_beta": 0.0, "real_se": 0.0}


def statsmodels_reference(X: np.ndarray, y: np.ndarray, groups: np.ndarray) -> dict:
    """Fit statsmodels REML and return beta, GLS SE from its variance components, and bse_fe."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = sm.MixedLM(y, X, groups=groups).fit(reml=True, method=["bfgs"], gtol=1e-12, maxiter=2000)
    s2_e = float(res.scale)
    s2_u = float(np.asarray(res.cov_re).ravel()[0])
    p = X.shape[1]
    a = np.zeros((p, p))
    for g in np.unique(groups):
        xg = X[groups == g]
        v = np.eye(len(xg)) * s2_e + s2_u
        a += xg.T @ np.linalg.solve(v, xg)
    return {
        "beta": np.asarray(res.fe_params, dtype=float),
        "se_gls": np.sqrt(np.diag(np.linalg.inv(a))),
        "bse_fe": np.asarray(res.bse_fe, dtype=float),
    }


def _simulate(kind: str, seed: int = 1):
    rng = np.random.default_rng(seed)
    if kind == "balanced":
        sizes, sd_u = [5] * 30, 0.7
    elif kind == "unbalanced_singletons":
        sizes, sd_u = list(rng.integers(2, 9, size=40)) + [1, 1, 1, 1], 0.5
    elif kind == "near_boundary":
        sizes, sd_u = [4] * 25, 0.02
    else:
        raise ValueError(kind)
    g = np.repeat(np.arange(len(sizes)), sizes)
    n = len(g)
    X = np.column_stack([np.ones(n), rng.normal(size=(n, 3))])
    y = X @ np.array([1.0, 0.5, -0.3, 0.2]) + rng.normal(0, sd_u, len(sizes))[g] + rng.normal(0, 1, n)
    return X, y, g


@pytest.mark.parametrize("kind", ["balanced", "unbalanced_singletons", "near_boundary"])
def test_synthetic_parity_with_statsmodels(kind):
    X, y, g = _simulate(kind)
    ours = fit_reml_random_intercept(X, y, g)
    ref = statsmodels_reference(X, y, g)
    d_beta = float(np.abs(ours["beta"] - ref["beta"]).max())
    d_se = float(np.abs(np.sqrt(np.diag(ours["cov_beta"])) - ref["se_gls"]).max())
    PARITY_LOG["synthetic_beta"] = max(PARITY_LOG["synthetic_beta"], d_beta)
    PARITY_LOG["synthetic_se"] = max(PARITY_LOG["synthetic_se"], d_se)
    print(f"\n[synthetic {kind}] gamma={ours['gamma']:.6g} boundary={ours['boundary']} "
          f"max|dbeta|={d_beta:.3e} max|dSE|={d_se:.3e} "
          f"(bse_fe vs ours max rel diff {np.max(np.abs(ref['bse_fe'] / np.sqrt(np.diag(ours['cov_beta'])) - 1)):.2e})")
    assert ours["converged"]
    assert d_beta < PARITY_TOL
    assert d_se < PARITY_TOL
    if kind == "near_boundary":
        assert ours["boundary"] and ours["gamma"] == 0.0
    else:
        assert not ours["boundary"] and ours["gamma"] > 0.0


def test_reml_rejects_invalid_input():
    X, y, g = _simulate("balanced")
    with pytest.raises(ValueError):
        fit_reml_random_intercept(X[:3], y[:3], g[:3])  # n <= p
    y_bad = y.copy()
    y_bad[0] = np.nan
    with pytest.raises(ValueError):
        fit_reml_random_intercept(X, y_bad, g)
    with pytest.raises(ValueError):
        fit_reml_random_intercept(X, y[:-1], g)


# ---------------------------------------------------------------------------------------------
# Mundlak design
# ---------------------------------------------------------------------------------------------

def _design_df():
    """14 participants (two singletons, 'P00' and 'P01') with independent participant-level covariates."""
    rng = np.random.default_rng(11)
    sizes = [1, 1, 3, 2, 4, 2, 3, 2, 5, 2, 3, 2, 4, 3]
    ages = [30, 41, 25, 52, 37, 61, 28, 45, 33, 57, 22, 48, 39, 66]
    sexes = [1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0]
    diags = ["CD", "UC", "UC", "CD", "CD", "UC", "CD", "UC", "CD", "UC", "UC", "CD", "UC", "CD"]
    sites = ["MGH", "Emory", "Cincinnati", "MGH", "Emory", "MGH", "Cincinnati", "Emory", "MGH", "Cincinnati",
             "Emory", "MGH", "Cincinnati", "Emory"]
    rows = []
    for i, n_i in enumerate(sizes):
        for _ in range(n_i):
            rows.append({
                "participant_id": f"P{i:02d}", "x": rng.normal(i * 0.3, 1.0),
                "log_read_depth": 7.0 + rng.normal(0, 0.3), "antibiotics": float(rng.random() < 0.3),
                "immunosuppressants": float(rng.random() < 0.5), "consent_age": float(ages[i]),
                "sex_male": float(sexes[i]), "diagnosis": diags[i], "site_name": sites[i],
            })
    return pd.DataFrame(rows)


def test_mundlak_columns_scaling_and_singleton_within_zero():
    df = _design_df()
    X, names, info = build_mundlak_design(df, "x")
    assert names[:3] == ["intercept", "x_within", "x_between"]
    for expected in ("log_read_depth_within", "log_read_depth_between", "antibiotics_within",
                     "antibiotics_between", "immunosuppressants_within", "immunosuppressants_between",
                     "consent_age", "sex_male", "diagnosis_UC", "site_name_Emory", "site_name_MGH"):
        assert expected in names, expected
    xw = X[:, names.index("x_within")]
    xb = X[:, names.index("x_between")]
    singletons = df["participant_id"].map(df["participant_id"].value_counts()).eq(1).to_numpy()
    assert singletons.sum() == 2  # P00 and P01
    assert np.all(xw[singletons] == 0.0)
    # pooled within-participant SD scaling
    centred = df["x"] - df.groupby("participant_id")["x"].transform("mean")
    pooled_sd = np.sqrt((centred**2).sum() / (len(df) - df["participant_id"].nunique()))
    assert np.allclose(xw, centred / pooled_sd)
    assert np.isclose(np.sqrt((xw**2).sum() / (len(df) - df['participant_id'].nunique())), 1.0)
    assert np.allclose(xb, df.groupby("participant_id")["x"].transform("mean"))


def test_mundlak_drop_first_leaves_no_diagnosis_collinearity_on_ibd_only():
    df = _design_df()
    _, names, info = build_mundlak_design(df, "x")
    assert "diagnosis_CD" not in names and "diagnosis_UC" in names
    assert not any(d["column"].startswith("diagnosis") for d in info["dropped"])
    X, _, _ = build_mundlak_design(df, "x")
    assert np.linalg.matrix_rank(X) == X.shape[1]
    assert "diag_CD" not in names and "diag_UC" not in names


def test_mundlak_p_between_and_df_on_known_design():
    df = _design_df()
    X, names, info = build_mundlak_design(df, "x")
    # intercept, x_between, 3 covariate _between, consent_age, sex_male, diagnosis_UC, 2 site dummies = 10
    expected_between = ["intercept", "x_between", "log_read_depth_between", "antibiotics_between",
                        "immunosuppressants_between", "consent_age", "sex_male", "diagnosis_UC",
                        "site_name_Emory", "site_name_MGH"]
    assert info["dropped"] == []
    assert [c for c in names if not c.endswith("_within")] == expected_between
    assert info["p_between"] == 10
    assert info["G"] == 14 and info["n"] == len(df)
    assert info["G"] - info["p_between"] == 4  # df of the Wald-t reference
    assert names.count("x_within") == 1 and sum(c.endswith("_within") for c in names) == 4


def test_mundlak_missing_gets_mean_imputation_with_indicator_never_zero():
    df = _design_df()
    df.loc[0, "consent_age"] = np.nan
    df.loc[3, "antibiotics"] = np.nan
    df.loc[5, "site_name"] = np.nan
    X, names, info = build_mundlak_design(df, "x")
    for ind in ("consent_age_is_missing", "antibiotics_is_missing", "site_name_is_missing"):
        assert ind in names, ind
    ca = X[:, names.index("consent_age")]
    observed_mean = df["consent_age"].dropna().mean()
    assert np.isclose(ca[0], observed_mean) and ca[0] != 0.0
    assert X[0, names.index("consent_age_is_missing")] == 1.0
    assert X[1, names.index("consent_age_is_missing")] == 0.0
    # missing categorical: reference-level dummies together with its indicator
    assert X[5, names.index("site_name_is_missing")] == 1.0
    assert all(X[5, names.index(c)] == 0.0 for c in names if c.startswith("site_name_") and c != "site_name_is_missing")
    assert info["p_between"] == len([c for c in names if not c.endswith("_within")])


def test_mundlak_zero_variance_and_collinear_columns_dropped_and_logged():
    df = _design_df()
    df["sex_male"] = 1.0  # zero variance
    df["consent_age2"] = df["consent_age"] * 2.0  # exactly collinear with consent_age
    X, names, info = build_mundlak_design(df, "x", time_invariant_numeric=("consent_age", "consent_age2", "sex_male"))
    reasons = {d["column"]: d["reason"] for d in info["dropped"]}
    assert reasons["sex_male"] == "zero_variance"
    assert reasons["consent_age2"] == "collinear"
    assert "sex_male" not in names and "consent_age2" not in names
    assert np.linalg.matrix_rank(X) == X.shape[1]


def test_mundlak_raises_on_zero_within_variance_and_missing_columns():
    df = _design_df()
    df["x"] = df.groupby("participant_id")["x"].transform("mean")
    with pytest.raises(ValueError, match="zero within-participant variance"):
        build_mundlak_design(df, "x")
    with pytest.raises(KeyError):
        build_mundlak_design(_design_df(), "x", time_varying=("not_a_column",))


# ---------------------------------------------------------------------------------------------
# fit_lme_single_feature / family scan
# ---------------------------------------------------------------------------------------------

def _cohort(n_participants: int = 24, visits: int = 5, seed: int = 7) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    sites = ["MGH", "Emory", "Cincinnati"]
    for i in range(n_participants):
        u = rng.normal(0, 0.4)
        mu_x = rng.normal(0, 1)
        for v in range(visits):
            x = mu_x + rng.normal(0, 1)
            rows.append({
                "participant_id": f"P{i:03d}", "x_true": x,
                "target_fc_log10": 2.0 + u + 0.4 * (x - mu_x) + rng.normal(0, 0.3),
                "log_read_depth": 7.0 + rng.normal(0, 0.2), "antibiotics": float(rng.random() < 0.2),
                "immunosuppressants": float(rng.random() < 0.4), "consent_age": 20.0 + i,
                "sex_male": float(i % 2), "diagnosis": "CD" if i % 3 else "UC", "site_name": sites[i % 3],
            })
    return pd.DataFrame(rows)


def test_fit_single_feature_wald_t_df_and_schema():
    df = _cohort()
    res = fit_lme_single_feature(df, df["x_true"].to_numpy())
    for key in ("beta", "se", "ci_low", "ci_high", "p_value", "direction", "converged", "method",
                "n_obs", "n_participants", "beta_within", "se_within", "t_within", "df_t", "p_within",
                "beta_between", "boundary", "status"):
        assert key in res, key
    assert res["method"] == "reml_1d_profile"
    assert res["status"] in {"ok", "boundary"} and res["converged"] is True
    assert res["beta"] == res["beta_within"] and res["p_value"] == res["p_within"]
    assert res["df_t"] == res["n_participants"] - res["p_between"]
    assert np.isclose(res["t_within"], res["beta"] / res["se"])
    assert np.isclose(res["p_within"], 2 * stats.t.sf(abs(res["t_within"]), res["df_t"]))
    half = stats.t.ppf(0.975, res["df_t"]) * res["se"]
    assert np.isclose(res["ci_low"], res["beta"] - half) and np.isclose(res["ci_high"], res["beta"] + half)
    assert res["beta"] > 0.1 and res["p_within"] < 0.05


def test_insufficient_data_returns_nan_not_zero_or_one():
    df = _cohort(n_participants=3, visits=3)
    res = fit_lme_single_feature(df, df["x_true"].to_numpy())
    assert res["status"] == "insufficient_data" and res["converged"] is False
    for key in ("beta", "se", "p_value", "p_within", "t_within", "df_t"):
        assert np.isnan(res[key]), key
    df = _cohort()
    res = fit_lme_single_feature(df, np.ones(len(df)))
    assert res["status"] == "insufficient_data" and np.isnan(res["p_within"]) and np.isnan(res["beta"])
    # constant within participants (between-only feature) has zero within variance
    res = fit_lme_single_feature(df, df.groupby("participant_id")["x_true"].transform("mean").to_numpy())
    assert res["status"] == "insufficient_data"


def test_bh_denominator_keeps_non_converged_and_insufficient_features(monkeypatch):
    df = _cohort()
    feats = pd.DataFrame({
        "real": df["x_true"].to_numpy(),
        "noise1": np.random.default_rng(1).normal(size=len(df)),
        "noise2": np.random.default_rng(2).normal(size=len(df)),
        "constant": np.ones(len(df)),
        "stalled": np.random.default_rng(3).normal(size=len(df)),
    })
    original = lme_signatures.fit_reml_random_intercept
    calls = {"n": 0}

    def fake(X, y, groups):
        calls["n"] += 1
        out = original(X, y, groups)
        if calls["n"] == 4:  # 'constant' returns before fitting, so the 4th fit is 'stalled'
            out["converged"] = False
        return out

    monkeypatch.setattr(lme_signatures, "fit_reml_random_intercept", fake)
    scan = run_lme_family_scan(df, feats, "guild", "current_fc")
    st = scan.set_index("feature")["status"]
    assert st["constant"] == "insufficient_data" and st["stalled"] == "not_converged"
    assert scan["n_not_converged"].iloc[0] == 1 and scan["n_insufficient"].iloc[0] == 1
    assert scan["n_tests"].iloc[0] == 5
    nan_rows = scan.set_index("feature").loc[["constant", "stalled"]]
    assert nan_rows["p_within"].isna().all() and nan_rows["fdr_bh"].isna().all()
    expected = benjamini_hochberg(np.array([
        scan.set_index("feature").loc[f, "p_within"] if np.isfinite(scan.set_index("feature").loc[f, "p_within"]) else 1.0
        for f in feats.columns
    ]))
    got = scan.set_index("feature").loc[list(feats.columns), "fdr_bh"].to_numpy()
    ok = np.isfinite(got)
    assert np.allclose(got[ok], expected[ok])


def test_benjamini_hochberg_matches_reference():
    p = np.array([0.01, 0.04, 0.03, 0.2, 0.5])
    q = benjamini_hochberg(p)
    assert np.allclose(q, [0.05, 0.0666666667, 0.0666666667, 0.25, 0.5])
    with pytest.raises(ValueError):
        benjamini_hochberg(np.array([0.1, np.nan]))


def test_no_broad_exception_handlers_or_silent_defaults_in_module():
    src = Path(lme_signatures.__file__).read_text(encoding="utf-8")
    assert not re.search(r"\bexcept\b", src)
    assert "norm.sf" not in src and "fillna(0" not in src


def test_attach_features_is_strict():
    cohort = pd.DataFrame({"clean_mgx_sample_id": ["a", "b", "c"], "is_zero_sum_mgx_sample": [False, False, True]})
    table = pd.DataFrame({"f1": [1.0, 2.0]}, index=["a", "b"])
    out = attach_features(cohort, table)
    assert out["f1"].tolist()[:2] == [1.0, 2.0] and np.isnan(out["f1"].iloc[2])  # zero-sum row: NaN, not filled
    cohort2 = cohort.assign(is_zero_sum_mgx_sample=False)
    with pytest.raises(ValueError, match="missing from the feature table"):
        attach_features(cohort2, table)
    with pytest.raises(ValueError, match="duplicate"):
        attach_features(cohort, pd.DataFrame({"f1": [1.0, 2.0]}, index=["a", "a"]))
    with pytest.raises(ValueError, match="already present"):
        attach_features(cohort.assign(f1=0.0), table)
    keyed = table.reset_index().rename(columns={"index": "clean_mgx_sample_id"})
    assert attach_features(cohort, keyed)["f1"].iloc[1] == 2.0


# ---------------------------------------------------------------------------------------------
# Real-data parity (IBD development partition only; the test partition is never used)
# ---------------------------------------------------------------------------------------------

@pytest.mark.requires_raw_data
def test_real_ibd_dev_parity_with_statsmodels():
    from micro_trace.c1.features import compute_guilds, default_guilds_cfg

    cohort_path = PKG_ROOT / "reports" / "c1" / "c2_current_fc_cohort.csv"
    data_dir = REPO_ROOT / "micro-trace-data" / "processed" / "c1"
    for path in (cohort_path, data_dir / "species_relab.csv.gz", data_dir / "pathways_unstrat_relab.csv.gz"):
        assert path.exists(), f"{path} not found"

    cohort = build_c2_current_fc_cohort(cohort_path, dev_only=True, ibd_only=True)
    assert len(cohort) == 317 and cohort["participant_id"].nunique() == 56
    assert set(cohort["partition"]) == {"dev"} and set(cohort["diagnosis"]) == {"CD", "UC"}

    species = pd.read_csv(data_dir / "species_relab.csv.gz", index_col=0)
    pathways = pd.read_csv(data_dir / "pathways_unstrat_relab.csv.gz", index_col=0)
    guilds = compute_guilds(species, pathways, lme_signatures.default_guilds_cfg())
    guild_cols = [c for c in guilds.columns if c.endswith("_log")][:3]
    ids = cohort["clean_mgx_sample_id"].astype(str).tolist()
    clr, _, kept, _ = fit_transform_clr_train_only(species, ids, None, prevalence_threshold=0.10)
    prevalence = (species.loc[ids, kept] > 0).mean().sort_values(ascending=False)
    clr_cols = [c for c in prevalence.index if clr[c].std() > 0][:2]
    feature_table = pd.concat([guilds[guild_cols], clr[clr_cols].add_prefix("clr_")], axis=1)
    cohort = attach_features(cohort, feature_table)
    features = guild_cols + [f"clr_{c}" for c in clr_cols]
    assert len(features) >= 5

    rows = []
    for feat in features:
        x = cohort[feat].to_numpy(dtype=float)
        res = fit_lme_single_feature(cohort, x)
        assert res["converged"] and res["status"] in {"ok", "boundary"}, (feat, res["status"])
        X, names, info = build_mundlak_design(cohort.assign(_x=x), "_x")
        y = cohort["target_fc_log10"].to_numpy(dtype=float)
        g = cohort["participant_id"].to_numpy()
        ref = statsmodels_reference(X, y, g)
        iw = names.index("x_within")
        row = {
            "feature": feat,
            "beta_ours": res["beta_within"], "beta_sm": ref["beta"][iw],
            "se_ours": res["se_within"], "se_sm_gls": ref["se_gls"][iw], "se_sm_bse_fe": ref["bse_fe"][iw],
            "abs_diff_beta": abs(res["beta_within"] - ref["beta"][iw]),
            "abs_diff_se": abs(res["se_within"] - ref["se_gls"][iw]),
            "abs_diff_se_vs_bse_fe": abs(res["se_within"] - ref["bse_fe"][iw]),
            "max_abs_diff_beta_all": float(np.abs(
                fit_reml_random_intercept(X, y, g)["beta"] - ref["beta"]).max()),
            "gamma": res["gamma"], "boundary": res["boundary"], "G": info["G"],
            "p_between": info["p_between"], "df_t": res["df_t"],
        }
        rows.append(row)
        assert row["abs_diff_beta"] < PARITY_TOL, row
        assert row["abs_diff_se"] < PARITY_TOL, row
        assert row["abs_diff_se_vs_bse_fe"] < PARITY_TOL, row  # literal statsmodels bse_fe also matches on real fits
        assert row["max_abs_diff_beta_all"] < PARITY_TOL, row
        assert info["G"] == 56 and res["df_t"] == 56 - info["p_between"]
    table = pd.DataFrame(rows)
    PARITY_LOG["real_beta"] = float(table["abs_diff_beta"].max())
    PARITY_LOG["real_se"] = float(table["abs_diff_se"].max())
    print(f"\n[real] max|dbeta|={PARITY_LOG['real_beta']:.3e} max|dSE|={PARITY_LOG['real_se']:.3e} "
          f"max|dSE vs bse_fe|={table['abs_diff_se_vs_bse_fe'].max():.3e}")
    if os.environ.get("MT_WRITE_EVIDENCE") == "1":
        EVIDENCE_DIR.mkdir(parents=True, exist_ok=True)
        table.to_csv(EVIDENCE_DIR / "parity_real.csv", index=False)


def test_estimate_only_when_no_degrees_of_freedom():
    """Post-freeze fix (ledger I-044): with df = G - p_between < 1 the default refuses to fit, while
    estimate_only_if_no_df returns beta_within (same REML estimate) with t/p/CI left NaN."""
    from micro_trace.c2.lme_signatures import fit_lme_single_feature
    rng = np.random.default_rng(7)
    n_p, n_v = 6, 6
    pid = np.repeat([f"P{i}" for i in range(n_p)], n_v)
    df = pd.DataFrame({
        "participant_id": pid,
        "log_read_depth": rng.normal(7, 0.3, n_p * n_v),
        "antibiotics": rng.integers(0, 2, n_p * n_v).astype(float),
        "immunosuppressants": rng.integers(0, 2, n_p * n_v).astype(float),
        "consent_age": np.repeat(rng.normal(30, 8, n_p), n_v),
        "sex_male": np.repeat([0.0, 1.0, 0.0, 1.0, 1.0, 0.0], n_v),
        "diagnosis": np.repeat(["CD", "UC", "CD", "UC", "CD", "UC"], n_v),
        "site_name": np.repeat(["A", "B", "C", "A", "B", "C"], n_v),
    })
    x = rng.normal(size=n_p * n_v)
    df["target_fc_log10"] = 2.0 - 0.3 * x + rng.normal(0, 0.2, n_p * n_v)
    default = fit_lme_single_feature(df, x, min_participants=3)
    assert default["status"] == "insufficient_data"
    est = fit_lme_single_feature(df, x, min_participants=3, estimate_only_if_no_df=True)
    assert est["status"] == "estimate_only" and est["df_t"] < 1
    assert np.isfinite(est["beta_within"]) and np.isfinite(est["se_within"]) and est["beta_within"] < 0
    assert np.isnan(est["p_within"]) and np.isnan(est["t_within"]) and np.isnan(est["ci_low"])


def test_within_estimator_equals_reml_beta_within_and_survives_no_df():
    """I-046: the within (FE) estimator reproduces the Mundlak REML beta_within and stays identified when
    the between-participant part is not."""
    from micro_trace.c2.lme_signatures import fit_lme_single_feature, fit_within_estimator
    rng = np.random.default_rng(11)
    n_p, n_v = 20, 6
    pid = np.repeat([f"P{i}" for i in range(n_p)], n_v)
    df = pd.DataFrame({
        "participant_id": pid,
        "log_read_depth": rng.normal(7, 0.3, n_p * n_v),
        "antibiotics": rng.integers(0, 2, n_p * n_v).astype(float),
        "immunosuppressants": rng.integers(0, 2, n_p * n_v).astype(float),
        "consent_age": np.repeat(rng.normal(30, 8, n_p), n_v),
        "sex_male": np.repeat(rng.integers(0, 2, n_p).astype(float), n_v),
        "diagnosis": np.repeat(np.where(np.arange(n_p) % 2 == 0, "CD", "UC"), n_v),
        "site_name": np.repeat(np.array(["A", "B", "C", "D"])[np.arange(n_p) % 4], n_v),
    })
    x = rng.normal(size=n_p * n_v) + np.repeat(rng.normal(size=n_p), n_v)
    df["target_fc_log10"] = 2.0 - 0.3 * x + np.repeat(rng.normal(0, 0.5, n_p), n_v) + rng.normal(0, 0.2, n_p * n_v)
    re = fit_lme_single_feature(df, x)
    fe = fit_within_estimator(df, x)
    assert re["status"] in ("ok", "boundary") and fe["status"] == "estimate_only"
    assert abs(re["beta_within"] - fe["beta_within"]) < 1e-9
    assert np.isnan(fe["p_within"]) and np.isnan(fe["se_within"])
    small = df[df["participant_id"].isin([f"P{i}" for i in range(6)])].reset_index(drop=True)
    xs = x[: len(small)]
    assert fit_lme_single_feature(small, xs, min_participants=3)["status"] == "insufficient_data"
    fe_small = fit_within_estimator(small, xs, min_participants=3)
    assert fe_small["status"] == "estimate_only" and np.isfinite(fe_small["beta_within"])
