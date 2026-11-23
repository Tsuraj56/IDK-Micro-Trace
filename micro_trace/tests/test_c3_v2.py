"""Tests for the C3 v2 runner and the generalised conformal adapter (Amendment 1 section 6)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.linear_model import QuantileRegressor

from micro_trace.c1.run_c1_v2 import fit_predict_baseline
from micro_trace.c3 import conformal as cf
from micro_trace.c3 import run_c3_v2 as r3

REPO = Path(__file__).resolve().parents[2]
FINAL_MODEL_JSON = REPO / "micro_trace" / "reports" / "c1_v2" / "final_model.json"


def _universe(n_p: int = 20, vpp: int = 3, seed: int = 11):
    rng = np.random.default_rng(seed)
    pids = np.repeat([f"P{i:02d}" for i in range(n_p)], vpp)
    X = rng.normal(size=(len(pids), 4))
    y = 1.0 + 0.5 * X[:, 0] + rng.normal(0, 0.2 + 0.2 * np.abs(X[:, 1]), size=len(pids))
    val = np.isin(pids, [f"P{i:02d}" for i in range(n_p - 5, n_p)])
    return pids, X, y, np.flatnonzero(~val), np.flatnonzero(val)


# ------------------------------------------------------------------ adapter isolation

def test_adapter_isolation_of_outer_and_inner_folds():
    pids, X, y, rows_tr, rows_va = _universe()
    val_pids = set(pids[rows_va])
    base_calls: list[tuple[set, set]] = []
    sigma_fit_pids: list[set] = []

    def base_predict(rows_fit, rows_pred):  # intercept-only model fitted on rows_fit
        base_calls.append((set(pids[rows_fit]), set(pids[rows_pred])))
        return np.full(len(rows_pred), float(np.mean(y[rows_fit])))

    def sigma_features(rows_fit, rows_pred):
        sigma_fit_pids.append(set(pids[rows_fit]))
        return X[rows_fit], X[rows_pred]

    y_masked = y.copy()
    y_masked[rows_va] = np.nan  # the outer-validation target must never be read
    ff = cf.fit_fold_base_and_sigma(rows_tr, rows_va, y_masked, pids, base_predict, sigma_features, seed=42)

    assert len(base_calls) == 1 + 3  # outer fit + 3 inner folds
    for fit_p, pred_p in base_calls:
        assert not fit_p & pred_p  # calibration participants never in their own fit
        assert not fit_p & val_pids  # outer-fold participants never in any base fit
    assert len(sigma_fit_pids) == 3 + 1  # 3 cross-fit subsets + the full refit
    for fit_p in sigma_fit_pids:
        assert not fit_p & val_pids
    assert np.isfinite(ff.sigma_tr).all() and ff.sigma_tr.min() >= 0.05 and ff.sigma_va.min() >= 0.05
    assert len(ff.oof_tr_pred) == len(rows_tr) and len(ff.y_hat_va) == len(rows_va)


def test_adapter_rejects_shared_participants_and_nonfinite_targets():
    pids, X, y, rows_tr, rows_va = _universe()
    feats = lambda a, b: (X[a], X[b])  # noqa: E731
    base = lambda a, b: np.zeros(len(b))  # noqa: E731
    with pytest.raises(ValueError):
        cf.fit_fold_base_and_sigma(np.arange(len(pids)), rows_va, y, pids, base, feats)
    y_bad = y.copy()
    y_bad[rows_tr[0]] = np.nan
    with pytest.raises(ValueError):
        cf.fit_fold_base_and_sigma(rows_tr, rows_va, y_bad, pids, base, feats)


def test_adapter_is_deterministic():
    pids, X, y, rows_tr, rows_va = _universe()
    base = lambda a, b: np.full(len(b), float(np.mean(y[a])))  # noqa: E731
    feats = lambda a, b: (X[a], X[b])  # noqa: E731
    a = cf.fit_fold_base_and_sigma(rows_tr, rows_va, y, pids, base, feats, seed=7)
    b = cf.fit_fold_base_and_sigma(rows_tr, rows_va, y, pids, base, feats, seed=7)
    for name in ("oof_tr_pred", "y_hat_va", "sigma_tr", "sigma_va", "sigma_va_raw"):
        np.testing.assert_array_equal(getattr(a, name), getattr(b, name))
    assert a.sigma_floor == b.sigma_floor


# ------------------------------------------------------------------ base models

def test_lad_horizon_adapter_equals_direct_quantile_regressor_and_c1_baseline():
    rng = np.random.default_rng(3)
    n = 60
    y_index = rng.uniform(0.5, 3.0, n)
    elapsed = rng.uniform(7, 90, n)
    y_next = 0.3 + 0.7 * y_index + 0.05 * np.log1p(elapsed) + rng.normal(0, 0.2, n)
    model = cf.final_model_from_json(FINAL_MODEL_JSON)
    assert model.model_id == "LAD_AR1_horizon" and model.requires_fit
    rows_fit, rows_pred = np.arange(45), np.arange(45, n)
    got = model.bind(y_index, elapsed, y_next)(rows_fit, rows_pred)

    h = np.log1p(elapsed)
    X = np.column_stack([y_index, h, y_index * h])
    direct = QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs").fit(X[rows_fit], y_next[rows_fit])
    np.testing.assert_allclose(got, direct.predict(X[rows_pred]), rtol=0, atol=1e-12)

    frame = pd.DataFrame({"index_log10_fc_same_day": y_index, "future_log10_fc_plus_1": y_next, "elapsed_days": elapsed})
    c1 = fit_predict_baseline("LAD_AR1_horizon", frame.iloc[rows_fit], frame.iloc[rows_pred])
    np.testing.assert_allclose(got, c1, rtol=0, atol=1e-12)


def test_final_model_from_json_raises_for_unsupported_model(tmp_path):
    p = tmp_path / "final_model.json"
    p.write_text(json.dumps({"model_id": "M5"}), encoding="utf-8")
    with pytest.raises(ValueError, match="Unsupported"):
        cf.final_model_from_json(p)
    p.write_text(json.dumps({"arm": "baseline"}), encoding="utf-8")
    with pytest.raises(ValueError):
        cf.final_model_from_json(p)


def test_persistence_reference_needs_no_fit():
    y_index = np.array([1.0, 2.0, 3.0, 4.0])
    model = cf.persistence_model()
    assert not model.requires_fit
    pred = model.bind(y_index, np.full(4, np.nan), np.full(4, np.nan))  # no targets, no elapsed days
    out = pred(np.array([], dtype=int), np.array([1, 3]))
    np.testing.assert_array_equal(out, [2.0, 4.0])


# ------------------------------------------------------------------ quantiles, gate, AURC

def test_u0_weighted_quantile_hand_example_with_unequal_m_p():
    # G = 20: target = min(1, 0.9 + 1/21) = 0.94762; 18 single-score participants (1..18), one with scores 19,
    # one with scores 0.5 and 0.6 (each 0.025). cumulative: 0.5->.025, 0.6->.05, k->.05+.05k; 18 -> 0.95 >= target.
    scores = list(np.arange(1.0, 19.0)) + [19.0] + [0.5, 0.6]
    pids = [f"S{i}" for i in range(18)] + ["T"] + ["V", "V"]
    # participant T has a single score 19.0 (weight .05); V two scores (.025 each) -> G = 20
    assert len(set(pids)) == 20
    assert cf.participant_cluster_conformal_quantile(np.array(scores), np.array(pids), alpha=0.10) == 18.0
    # pooled (unweighted) quantile would differ: this is the 1/m_p effect
    assert cf.conformal_quantile(np.array(scores), alpha=0.10) != 18.0


def test_u0_quantile_returns_largest_score_when_target_is_one():
    scores = np.array([0.1, 0.5, 0.2, 0.4])
    assert cf.participant_cluster_conformal_quantile(scores, np.array(["A", "A", "B", "C"]), alpha=0.10) == 0.5


def test_tau_is_left_continuous_weighted_quantile_without_bump():
    widths = np.array([1.0, 2.0, 3.0, 4.0, 10.0])
    pids = np.array(["A", "A", "B", "C", "D"])  # weights: A 1/8, 1/8; B, C, D 1/4 -> cdf .125 .25 .5 .75 1
    tau = r3.u3_thresholds(widths, pids, (1.0, 0.75, 0.5, 0.25, 0.2))
    assert np.isinf(tau[1.0])  # accept-all by construction
    assert tau[0.75] == 4.0 and tau[0.5] == 3.0
    assert tau[0.25] == 2.0  # left-continuous: level exactly on a cdf step takes that step, not the next
    assert tau[0.2] == 2.0


def test_aurc_trapezoid_hand_example():
    assert r3.aurc_trapezoid(np.array([0.5, 1.0]), np.array([1.0, 2.0])) == pytest.approx(0.75)
    # unsorted input, three points: 0.5*(0.5)*(1+3)/... computed by hand
    x, r = np.array([1.0, 0.5, 0.75]), np.array([2.0, 1.0, 1.25])
    assert r3.aurc_trapezoid(x, r) == pytest.approx(0.25 * (1.0 + 1.25) / 2 + 0.25 * (1.25 + 2.0) / 2)
    with pytest.raises(ValueError):
        r3.aurc_trapezoid(np.array([1.0]), np.array([1.0]))


def test_u2_drop_gate():
    rng = np.random.default_rng(0)
    e = np.abs(rng.normal(size=300))
    uncorrelated = r3.spearman_gate(np.abs(rng.normal(size=300)), e)
    assert not uncorrelated["u2_kept"] and not uncorrelated["u3_kept"]
    assert uncorrelated["status"] == "dropped_by_gate" and uncorrelated["spearman"] < 0.2
    correlated = r3.spearman_gate(e + rng.normal(0, 0.1, size=300), e)
    assert correlated["u2_kept"] and correlated["u3_kept"] and correlated["spearman"] >= 0.2
    with pytest.raises(ValueError):
        r3.spearman_gate(np.ones(10), np.arange(10.0))  # undefined correlation never defaults


# ------------------------------------------------------------------ descriptors, calibration, audit

def test_interval_features_cutoffs_and_ug_conversion():
    lo = np.array([0.0, -0.5, 1.9, 1.0])
    hi = np.array([3.0, 0.5, 2.0, 2.2])
    f = r3.interval_features(lo, hi)
    np.testing.assert_array_equal(f["spans_50_250"], [1.0, 0.0, 0.0, 0.0])
    np.testing.assert_array_equal(f["contains_150"], [1.0, 0.0, 0.0, 1.0])
    assert f["width_log"][1] == pytest.approx(1.0)
    assert f["width_ug"][1] == pytest.approx(10 ** 0.5 - 1.0)  # lower bound floored at 0 ug/g
    assert f["width_ug"][0] == pytest.approx(10 ** 3.0 - 1.0)


def test_calibration_curve_equal_count_bins_and_determinism():
    p = np.linspace(0.01, 0.99, 20)
    y = (p > 0.5).astype(float)
    ids = np.array([f"id{i}" for i in range(20)])
    a = r3.calibration_curve(p, y, ids, bins=10)
    assert [b["n"] for b in a] == [2] * 10
    assert a[0]["mean_predicted"] == pytest.approx(np.mean(p[:2])) and a[-1]["observed_rate"] == 1.0
    assert a == r3.calibration_curve(p, y, ids, bins=10)


def test_subgroup_audit_exact_participant_weighting():
    df = pd.DataFrame({
        "participant_id": ["A", "A", "A", "B"], "y_true": [0.0, 0.0, 0.0, 0.0], "y_pred_base": [0.0] * 4,
        "u0_lo": [-1, -1, 1, -1], "u0_hi": [1, 1, 2, 1], "u1_pred": [0.0] * 4, "u1_lo": [-1] * 4, "u1_hi": [1] * 4,
        "u2_lo": [-1] * 4, "u2_hi": [1] * 4, "diagnosis": ["CD"] * 4, "consent_age": [10.0, 30.0, 30.0, 30.0],
        "site_name": ["S1", "S1", "S2", "S2"], "index_fc_same_day": [10.0, 100.0, 300.0, 100.0],
        "future_fc": [10.0, 100.0, 300.0, 20.0], "elapsed_days": [20.0, 20.0, 20.0, 20.0],
    })
    audit = cf.compute_subgroup_calibration_audit(df)
    u0 = audit[audit["system"] == "U0"].set_index("subgroup")
    # overall: A covers 2/3, B covers 1/1 -> 1/m_p weighting = mean(2/3, 1) = 5/6, visit level = 3/4
    assert u0.loc["overall", "coverage_pw"] == pytest.approx(5 / 6)
    assert u0.loc["overall", "coverage"] == pytest.approx(0.75)
    assert u0.loc["age_group=<18", "n_participants"] == 1 and u0.loc["age_group=>=18", "n_participants"] == 2
    assert {"site=S1", "site=S2", "index_fc_stratum=<50", "index_fc_stratum=50_to_<250",
            "index_fc_stratum=>=250", "retrospective_future_fc_stratum=<50"} <= set(u0.index)


def test_bootstrap_ci_follows_the_less_than_ten_rule():
    boot = r3.Boot(B=200)
    few = np.repeat([f"P{i}" for i in range(9)], 2)
    many = np.repeat([f"P{i}" for i in range(12)], 2)
    v = np.tile([0.0, 1.0], 9)
    assert r3.mean_block(boot, few, v)["visit"]["ci_low"] is None
    block = r3.mean_block(boot, many, np.tile([0.0, 1.0], 12))
    assert block["visit"]["ci_low"] <= 0.5 <= block["visit"]["ci_high"]
    assert r3.mean_block(boot, many, np.tile([0.0, 1.0], 12)) == block  # deterministic


def test_subgroup_masks_missing_age_and_site_become_own_strata():
    """Post-freeze fix (ledger I-043): a missing covariate is its own stratum, never imputed or dropped."""
    df = pd.DataFrame({"consent_age": [12.0, 30.0, np.nan], "site_name": ["A", None, "B"]})
    masks = dict(cf.subgroup_masks(df))
    assert masks["age_group=<18"].tolist() == [True, False, False]
    assert masks["age_group=>=18"].tolist() == [False, True, False]
    assert masks["age_group=missing"].tolist() == [False, False, True]
    assert masks["site=missing"].tolist() == [False, True, False]
    assert "site=None" not in masks and "site=nan" not in masks
    complete = dict(cf.subgroup_masks(pd.DataFrame({"consent_age": [12.0], "site_name": ["A"]})))
    assert "age_group=missing" not in complete and "site=missing" not in complete
