"""T-2.7: grouped inner CV (no participant leakage, scaler inside inner splits), honest persistence
metrics and the strict JSON writer (Amendment 1 s.4.1, s.4.2, s.4.4; plan s.5.6 items 7, 9, 10)."""

import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

from micro_trace.c1 import models as c1_models
from micro_trace.c1.models import (
    ElasticNetBenchmark,
    compute_directional_accuracy,
    compute_persistence_mae,
)
from micro_trace.loading import safe_json_dump, safe_json_dumps, to_json_safe


def _grouped_data(n_groups: int = 8, per_group: int = 4, seed: int = 42):
    rng = np.random.default_rng(seed)
    groups = np.repeat([f"P{i}" for i in range(n_groups)], per_group)
    X = rng.normal(loc=3.0, scale=2.0, size=(len(groups), 5))
    # participant-level offset so a leaky split would be visible in group means
    X += np.repeat(rng.normal(size=n_groups), per_group)[:, None]
    y = 0.4 * X[:, 0] - 0.2 * X[:, 1] + rng.normal(scale=0.1, size=len(groups))
    return X, y, groups


# ---------------------------------------------------------------- grouped inner CV
def test_inner_splits_never_share_a_participant():
    X, y, groups = _grouped_data()
    model = ElasticNetBenchmark().fit(X, y, groups)
    splits = model.cv_splits_
    assert len(splits) == 3
    for tr, va in splits:
        assert set(groups[tr]).isdisjoint(set(groups[va]))
    expected = list(GroupKFold(n_splits=3).split(X, y, groups))
    for (tr, va), (etr, eva) in zip(splits, expected):
        assert np.array_equal(tr, etr) and np.array_equal(va, eva)
    # GridSearchCV received exactly these precomputed splits
    for (tr, va), (str_, sva) in zip(splits, model.search_.cv):
        assert np.array_equal(tr, str_) and np.array_equal(va, sva)


def test_n_splits_is_min_of_three_and_unique_participants():
    X, y, groups = _grouped_data(n_groups=2, per_group=6)
    model = ElasticNetBenchmark().fit(X, y, groups)
    assert len(model.cv_splits_) == 2
    for tr, va in model.cv_splits_:
        assert set(groups[tr]).isdisjoint(set(groups[va]))


def test_scaler_is_fitted_inside_every_inner_split(monkeypatch):
    recorded: list[np.ndarray] = []

    class RecordingScaler(StandardScaler):
        def fit(self, X, y=None, sample_weight=None):
            super().fit(X, y, sample_weight)
            recorded.append(self.mean_.copy())
            return self

    monkeypatch.setattr(c1_models, "StandardScaler", RecordingScaler)
    X, y, groups = _grouped_data()
    model = ElasticNetBenchmark(alphas=np.array([0.01, 0.1]), l1_ratios=(0.5,)).fit(X, y, groups)

    full_mean = X.mean(axis=0)
    split_means = [X[tr].mean(axis=0) for tr, _ in model.cv_splits_]
    assert recorded, "scaler never fitted"
    for mean in recorded:
        assert any(np.allclose(mean, m) for m in split_means + [full_mean])
    for m in split_means:
        assert any(np.allclose(r, m) for r in recorded)
    assert np.allclose(model.search_.best_estimator_.named_steps["scaler"].mean_, full_mean)
    # inner-split means genuinely differ from the full mean (otherwise the test proves nothing)
    assert all(not np.allclose(m, full_mean) for m in split_means)


def test_grid_matches_amendment_4_4():
    X, y, groups = _grouped_data()
    model = ElasticNetBenchmark().fit(X, y, groups)
    grid = model.search_.param_grid
    assert list(grid["enet__l1_ratio"]) == [0.1, 0.5, 0.7, 0.9, 0.95, 1.0]
    assert np.allclose(grid["enet__alpha"], np.logspace(-4, 0, 13))
    assert model.search_.scoring == "neg_mean_squared_error"
    assert model.search_.estimator.named_steps["enet"].max_iter == 5000


def test_groups_none_raises():
    X, y, _ = _grouped_data()
    with pytest.raises(ValueError, match="groups"):
        ElasticNetBenchmark().fit(X, y)
    with pytest.raises(ValueError, match="groups"):
        ElasticNetBenchmark().fit(X, y, None)


def test_nan_features_raise_instead_of_being_zeroed():
    X, y, groups = _grouped_data()
    X[0, 0] = np.nan
    with pytest.raises(ValueError):
        ElasticNetBenchmark().fit(X, y, groups)


def test_single_participant_uses_logged_kfold_fallback(caplog):
    rng = np.random.default_rng(42)
    X = rng.normal(size=(12, 3))
    y = X[:, 0] + rng.normal(scale=0.1, size=12)
    groups = np.array(["only"] * 12)
    with caplog.at_level("WARNING", logger="micro_trace.c1.models"):
        model = ElasticNetBenchmark(alphas=np.array([0.01, 0.1]), l1_ratios=(0.5,)).fit(X, y, groups)
    assert len(model.cv_splits_) == 3
    assert any("fallback" in r.message.lower() for r in caplog.records)
    assert model.predict(X).shape == (12,)


# ---------------------------------------------------------------- directional accuracy / persistence
def test_directional_accuracy_none_cases():
    assert compute_directional_accuracy(np.array([]), np.array([])) is None
    assert compute_directional_accuracy(np.zeros(4), np.array([0.3, -0.2, 0.1, 0.5])) is None
    d_true = np.array([0.5, -0.3, 0.8])
    assert compute_directional_accuracy(d_true, np.zeros(3)) is None  # persistence
    assert compute_directional_accuracy(d_true, np.array([1e-9, -1e-9, 0.0])) is None
    assert compute_directional_accuracy(d_true, np.array([0.1, -0.1, -0.1])) == pytest.approx(66.67)


def test_persistence_mae_matches_hand_computation():
    y_true = np.array([2.0, 3.0, 1.0, 4.0, 2.5, 0.5])
    y_idx = np.array([1.5, 3.5, 1.0, 2.0, 2.5, 1.5])
    # 0.5 + 0.5 + 0 + 2.0 + 0 + 1.0 = 4.0 over 6 pairs
    assert compute_persistence_mae(y_true, y_idx) == pytest.approx(4.0 / 6.0)
    with pytest.raises(ValueError):
        compute_persistence_mae(np.array([]), np.array([]))


# ---------------------------------------------------------------- strict JSON
def test_to_json_safe_types():
    payload = {
        1: np.bool_(True),
        "flag": False,
        "n": np.int64(3),
        "nan": float("nan"),
        "inf": np.float64("inf"),
        "ninf": -np.inf,
        "arr": np.array([1.0, np.nan, 2.0]),
        "tuple": (np.float32(0.5), np.bool_(False)),
        "ts": pd.Timestamp("2020-01-02"),
        "dt": datetime(2020, 1, 3, 4, 5, 6),
        "path": Path("a") / "b",
        "nested": {"x": [np.int32(1), {"y": np.float64("nan")}]},
    }
    out = to_json_safe(payload)
    assert out["1"] is True and out["flag"] is False
    assert type(out["n"]) is int and out["n"] == 3
    assert out["nan"] is None and out["inf"] is None and out["ninf"] is None
    assert out["arr"] == [1.0, None, 2.0]
    assert out["tuple"] == [0.5, False] and out["tuple"][1] is False
    assert out["ts"] == "2020-01-02T00:00:00" and out["dt"] == "2020-01-03T04:05:06"
    assert out["path"] == str(Path("a") / "b")
    assert out["nested"] == {"x": [1, {"y": None}]}
    with pytest.raises(TypeError):
        to_json_safe({"bad": object()})


def test_safe_json_dump_is_strict(tmp_path):
    def _refuse(token):
        raise AssertionError(f"non-strict constant {token}")

    path = tmp_path / "out.json"
    safe_json_dump({"b": np.bool_(True), "a": float("inf"), "m": [np.nan, 1.5]}, path)
    text = path.read_text(encoding="utf-8")
    assert "NaN" not in text and "Infinity" not in text
    parsed = json.loads(text, parse_constant=_refuse)
    assert parsed == {"a": None, "b": True, "m": [None, 1.5]}
    assert '"b": true' in text
    assert safe_json_dumps({"x": 1}, indent=None, separators=(",", ":")) == '{"x":1}'
