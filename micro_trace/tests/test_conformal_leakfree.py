"""Leak-freeness and naming tests for the C3 conformal module (T-2.7b, Amendment 1 section 6)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from micro_trace.c3 import conformal as cf
from test_c3_uncertainty import _make_synthetic_c3_folds


def _one_fold(seed: int = 3, n_p: int = 18, vpp: int = 4, n_feat: int = 5):
    rng = np.random.default_rng(seed)
    pids = np.repeat([f"P{i:02d}" for i in range(n_p)], vpp)
    X = rng.normal(size=(len(pids), n_feat))
    y = 1.0 + 0.5 * X[:, 0] + rng.normal(0, 0.2 + 0.2 * np.abs(X[:, 1]))
    n_tr = (n_p - 4) * vpp
    return X[:n_tr], y[:n_tr], pids[:n_tr], X[n_tr:]


class _Recorder(GridSearchCV):
    calls: list = []

    def fit(self, X, y=None, **params):
        type(self).calls.append(
            {"estimator": self.estimator, "cv": self.cv, "groups": np.asarray(params["groups"]), "n": len(X)}
        )
        return super().fit(X, y, **params)


def test_all_searches_group_by_participant_with_scaler_inside_pipeline(monkeypatch):
    _Recorder.calls = []
    monkeypatch.setattr(cf, "GridSearchCV", _Recorder)
    X_tr, y_tr, p_tr, X_va = _one_fold()
    cf._fit_base_point_and_sigma(X_tr, y_tr, p_tr, X_va, seed=42)
    # 1 full base + 3 inner base + 3 cross-fit scale + 1 full scale
    assert len(_Recorder.calls) == 8
    for c in _Recorder.calls:
        est = c["estimator"]
        assert isinstance(est, Pipeline) and isinstance(est.steps[0][1], StandardScaler)
        assert isinstance(c["cv"], GroupKFold)
        dummy = np.zeros((c["n"], 1))
        for a, b in c["cv"].split(dummy, groups=c["groups"]):
            assert not set(c["groups"][a]) & set(c["groups"][b])


def test_base_oof_and_crossfit_partitions_disjoint_and_distinct():
    _, _, p_tr, _ = _one_fold()
    n = len(p_tr)
    base_folds = np.zeros(n, dtype=int)
    for k, (_, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(n), groups=p_tr)):
        base_folds[te] = k
        assert not set(p_tr[te]) & set(np.delete(p_tr, te))
    part = cf._crossfit_partition(p_tr, 42)
    for k in np.unique(part):
        assert not set(p_tr[part == k]) & set(p_tr[part != k])
    # same participant never split inside the cross-fit partition and it differs from the base partition
    assert not np.array_equal(part, base_folds)
    assert np.array_equal(part, cf._crossfit_partition(p_tr, 42))


def test_sigma_floor_and_no_random_forest():
    X_tr, y_tr, p_tr, X_va = _one_fold()
    _, _, sigma_tr, sigma_va = cf._fit_base_point_and_sigma(X_tr, y_tr, p_tr, X_va, seed=42)
    assert sigma_tr.min() >= 0.05 and sigma_va.min() >= 0.05
    assert np.all(np.isfinite(sigma_tr)) and np.all(np.isfinite(sigma_va))
    assert not hasattr(cf, "RandomForestRegressor")


def test_fit_is_deterministic():
    args = _one_fold()
    a = cf._fit_base_point_and_sigma(*args, seed=42)
    b = cf._fit_base_point_and_sigma(*args, seed=42)
    for u, v in zip(a, b):
        np.testing.assert_array_equal(u, v)


def test_nan_input_raises():
    X_tr, y_tr, p_tr, X_va = _one_fold()
    X_tr = X_tr.copy()
    X_tr[0, 0] = np.nan
    with pytest.raises(ValueError):
        cf._fit_base_point_and_sigma(X_tr, y_tr, p_tr, X_va)


def test_single_participant_tuning_uses_kfold_fallback_only_for_tuning():
    cv = cf._inner_cv(np.array(["A"] * 6))
    assert not isinstance(cv, GroupKFold)
    assert isinstance(cf._inner_cv(np.array(["A", "A", "B", "B"])), GroupKFold)


def test_weighted_left_quantile_is_left_continuous():
    vals = np.array([1.0, 2.0, 3.0, 10.0])
    pids = np.array(["A", "A", "B", "C"])  # weights .25,.25,.5... A=1/3 split, B=1/3, C=1/3
    # cdf: 1->1/6, 2->1/3, 3->2/3, 10->1
    assert cf.participant_weighted_left_quantile(vals, pids, 1 / 3) == 2.0
    assert cf.participant_weighted_left_quantile(vals, pids, 0.5) == 3.0
    assert cf.participant_weighted_left_quantile(vals, pids, 1.0) == 10.0


def test_keys_names_meta_and_tau_none():
    fold_data = _make_synthetic_c3_folds(n_participants=30, visits_per_p=3, seed=1)
    for fd in fold_data:
        fd["meta_va"] = fd["meta_va"].assign(consent_age=40.0, site_name="Boston")
    res = cf.evaluate_uncertainty_systems_cv(fold_data, alpha=0.10, seed=42, acceptance_grid=(1.0,))
    summ = res["system_summary"]
    assert "U2_locally_weighted_oof_conformal" in summ
    assert "U2_locally_weighted_cv_plus" not in summ
    assert {"consent_age", "site_name"} <= set(res["oof_df"].columns)
    assert res["risk_coverage_df"]["mean_train_tau"].iloc[0] is None
    assert isinstance(res["oof_df"], pd.DataFrame)


def test_evaluate_is_deterministic():
    fd = _make_synthetic_c3_folds(n_participants=20, visits_per_p=3, seed=5)
    r1 = cf.evaluate_uncertainty_systems_cv(fd, seed=42)["oof_df"]
    r2 = cf.evaluate_uncertainty_systems_cv(fd, seed=42)["oof_df"]
    pd.testing.assert_frame_equal(r1, r2)
