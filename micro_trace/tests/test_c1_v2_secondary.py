"""Tests for T-3.1b: RandomForest / MicroTrace-Attn secondary comparisons and the Platt pipeline."""

from __future__ import annotations

import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from sklearn.linear_model import LogisticRegression

from micro_trace.c1 import run_c1_v2 as r
from test_c1_v2 import FEATS, make_dev, matrix_factory

LOG251 = float(np.log10(251.0))


# ---------------------------------------------------------------- torch-free import
def test_runner_imports_without_torch():
    code = (
        "import sys\n"
        "class _B:\n"
        "    def find_spec(self, name, path=None, target=None):\n"
        "        if name == 'torch' or name.startswith('torch.'):\n"
        "            raise ImportError('torch blocked')\n"
        "sys.meta_path.insert(0, _B())\n"
        "import micro_trace.c1.run_c1_v2\n"
        "print('torch' in sys.modules, 'micro_trace.c1.neural' in sys.modules)\n"
    )
    res = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == "False False"


# ---------------------------------------------------------------- RandomForest
def test_rf_rows_schema_and_excluded_from_final_selection():
    dev = make_dev("linear", n_part=15)
    tab = r.run_rf_fold("MX", dev, 0, matrix_factory(dev))
    assert list(tab.columns) == r.OOF_COLUMNS
    assert set(tab["model_id"]) == {"MX__RandomForest"} and set(tab["selection"]) == {"secondary"}
    assert (tab["fold"] == 0).all() and len(tab) == int((dev["cv_fold"] == 0).sum())
    for name in ("MX__RandomForest", "M1__RandomForest", "M1_traj__MicroTraceAttn"):
        with pytest.raises(ValueError, match="never eligible"):
            r.select_final_model([{"name": "B0", "oof_mae": 1.0}, {"name": name, "oof_mae": 0.1}])


def test_rf_hyperparameters_and_seed(monkeypatch):
    seen = {}
    orig = r.RandomForestRegressor

    def spy(**kw):
        seen.update(kw)
        return orig(**kw)

    monkeypatch.setattr(r, "RandomForestRegressor", spy)
    dev = make_dev("linear", n_part=15)
    r.run_rf_fold("MX", dev, 2, matrix_factory(dev))
    assert seen == {"n_estimators": 150, "max_depth": 8, "min_samples_leaf": 3, "random_state": 44}


def test_rf_fits_only_on_outer_training_participants():
    dev = make_dev("linear", n_part=15)
    fits: list = []
    r.run_rf_fold("MX", dev, 1, matrix_factory(dev, fits))
    val = set(dev.loc[dev["cv_fold"] == 1, "participant_id"])
    assert len(fits) == 1 and not (fits[0] & val)


# ---------------------------------------------------------------- MicroTrace-Attn
class StubPipe:
    fits: list = []

    def __init__(self, arm, ibd_only, guilds_cfg):
        self.arm = arm

    def fit(self, pairs, store, omics):
        StubPipe.fits.append(frozenset(pairs["participant_id"]))
        return self

    def build_causal_sequences(self, pairs, store, omics):
        return {"n": len(pairs), "pids": tuple(pairs["participant_id"])}


class StubTrainer:
    def predict(self, seq):
        return np.full(seq["n"], 0.25)


def make_stub_fit(calls):
    def fit_fn(seq_it, y_it, seq_iv, y_iv, seq_full, y_full, *, random_state, **kw):
        calls.append({"it": set(seq_it["pids"]), "iv": set(seq_iv["pids"]), "full": set(seq_full["pids"]),
                      "y_full_n": len(y_full), "rs": random_state, "kw": kw})
        return StubTrainer(), 7
    return fit_fn


def test_attn_split_isolation_and_prediction():
    StubPipe.fits = []
    dev = make_dev("linear", n_part=20)
    ctx = r.FeatureContext(pd.DataFrame(), {}, {})
    calls: list = []
    log: list = []
    tab, rec = r.run_attn_fold("M1_traj", dev, 3, ctx, split_log=log, pipeline_cls=StubPipe,
                               fit_fn=make_stub_fit(calls))
    outer_val = set(dev.loc[dev["cv_fold"] == 3, "participant_id"])
    c = calls[0]
    assert not (c["it"] & c["iv"]) and not ((c["it"] | c["iv"]) & outer_val)
    assert c["it"] | c["iv"] == c["full"] and not (c["full"] & outer_val)
    assert 0.1 <= len(c["iv"]) / len(c["full"]) <= 0.3 and c["rs"] == 45
    assert all(not (f & outer_val) for f in StubPipe.fits) and len(StubPipe.fits) == 2
    assert rec["best_epoch"] == 7 and rec["outer_fold"] == 3
    sub = dev.loc[dev["cv_fold"] == 3]
    np.testing.assert_allclose(tab["delta_pred"], 0.25)
    np.testing.assert_allclose(tab["prediction"], sub["index_log10_fc_same_day"].to_numpy() + 0.25)
    assert set(tab["model_id"]) == {"M1_traj__MicroTraceAttn"} and set(tab["selection"]) == {"secondary"}
    ev = [e for e in log if e["level"] == "attn_inner"][0]
    assert not (ev["train_participants"] & ev["val_participants"])


def test_attn_split_deterministic():
    dev = make_dev("linear", n_part=20)
    a = r.attn_inner_split(dev["participant_id"].to_numpy()[dev["cv_fold"] != 0], 0)
    b = r.attn_inner_split(dev["participant_id"].to_numpy()[dev["cv_fold"] != 0], 0)
    assert all((x == y).all() for x, y in zip(a, b))


@pytest.mark.parametrize("arm", ["M1", "M1+seq", "M2", "M3", "M4"])
def test_attn_raises_for_non_trajectory_arms(arm):
    dev = make_dev("linear", n_part=10)
    with pytest.raises(ValueError, match="M1_traj"):
        r.run_attn_fold(arm, dev, 0, r.FeatureContext(pd.DataFrame(), {}, {}), pipeline_cls=StubPipe,
                        fit_fn=make_stub_fit([]))


# ---------------------------------------------------------------- p_raw
def test_raw_probability_hand_computed():
    # residual pool [-0.2, 0.0, 0.4] with weights 1, 1, 2 (-> 0.25, 0.25, 0.5)
    e = np.array([-0.2, 0.0, 0.4])
    w = np.array([1.0, 1.0, 2.0])
    yhat = np.array([1.0, 0.5])
    cut = np.array([1.0, 0.8])
    # row 0: 1.0+e = [0.8, 1.0, 1.4] >= 1.0 -> weights 0.25 + 0.5 = 0.75
    # row 1: 0.5+e = [0.3, 0.5, 0.9] >= 0.8 -> 0.5
    np.testing.assert_allclose(r.raw_probability(yhat, cut, e, w), [0.75, 0.5])


def test_pool_excludes_own_inner_fold_and_uses_inverse_mp_weights():
    resid = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
    pid = np.array(["a", "a", "b", "c", "c"])
    fold = np.array([0, 0, 1, 2, 2])
    e, w = r.inner_pool(resid, pid, fold, exclude_fold=0)
    assert e.tolist() == [0.3, 0.4, 0.5]
    # m_p is the participant's pair count in the whole training pool: b -> 1, c -> 2
    np.testing.assert_allclose(w, [1.0, 0.5, 0.5])
    e_all, w_all = r.inner_pool(resid, pid, fold, exclude_fold=None)
    np.testing.assert_allclose(w_all, [0.5, 0.5, 1.0, 0.5, 0.5])


# ---------------------------------------------------------------- Platt
def test_platt_recovers_known_logistic_relationship():
    rng = np.random.default_rng(0)
    p = rng.uniform(0.02, 0.98, size=20000)
    x = np.log(p / (1 - p))
    true_p = 1 / (1 + np.exp(-(0.5 + 1.7 * x)))
    y = (rng.uniform(size=p.size) < true_p).astype(int)
    coef, icpt = r.platt_fit(p, y)
    assert coef == pytest.approx(1.7, abs=0.1) and icpt == pytest.approx(0.5, abs=0.1)
    np.testing.assert_allclose(r.platt_apply(p[:5], coef, icpt), 1 / (1 + np.exp(-(icpt + coef * x[:5]))))


def test_platt_matches_unpenalised_logistic_and_single_class_raises():
    p = np.array([0.1, 0.3, 0.4, 0.6, 0.8, 0.9, 0.5, 0.2])
    y = np.array([0, 0, 1, 0, 1, 1, 1, 0])
    coef, icpt = r.platt_fit(p, y)
    ref = LogisticRegression(C=np.inf, solver="lbfgs").fit(np.log(p / (1 - p)).reshape(-1, 1), y)
    assert coef == pytest.approx(ref.coef_[0, 0]) and icpt == pytest.approx(ref.intercept_[0])
    with pytest.raises(ValueError, match="both classes"):
        r.platt_fit(p, np.zeros(8, dtype=int))


# ---------------------------------------------------------------- probability_oof
def prob_dev(n_part=20, seed=1):
    dev = make_dev("linear", n_part=n_part, seed=seed)
    dev["future_log10_fc_plus_1"] = dev["index_log10_fc_same_day"] + 1.5 * dev["f0"]  # spreads across cutoffs
    dev["index_log10_fc_same_day"] = dev["index_log10_fc_same_day"] + 0.7
    dev["future_log10_fc_plus_1"] = dev["future_log10_fc_plus_1"] + 0.7
    return dev


def test_persistence_residuals_and_schema():
    dev = prob_dev()
    tab, recs = r.probability_oof("Persistence", dev, outer_folds=[0])
    assert list(tab.columns) == ["pair_id", "participant_id", "population", "fold", "model_id", "target",
                                 "p_raw", "p_calibrated", "y_binary", "index_fc_lt_250"]
    assert set(tab["target"]) == {"fc_ge_250", "rise_0.30", "rise_0.18", "rise_0.48"}
    n_val = int((dev["cv_fold"] == 0).sum())
    assert len(tab) == 4 * n_val
    assert tab["p_raw"].between(0, 1).all() and tab["p_calibrated"].between(0, 1).all()
    # y_binary definitions
    sub = dev.loc[dev["cv_fold"] == 0].set_index("pair_id")
    fc = tab[tab["target"] == "fc_ge_250"].set_index("pair_id")
    assert (fc["y_binary"] == (sub.loc[fc.index, "future_log10_fc_plus_1"] >= LOG251).astype(int)).all()
    assert (fc["index_fc_lt_250"] == (sub.loc[fc.index, "index_log10_fc_same_day"] < LOG251)).all()
    rise = tab[tab["target"] == "rise_0.30"].set_index("pair_id")
    d = sub.loc[rise.index, "future_log10_fc_plus_1"] - sub.loc[rise.index, "index_log10_fc_same_day"]
    assert (rise["y_binary"] == (d >= 0.30).astype(int)).all()
    # persistence: yhat = y_index, residuals = y - y_index from training fold only
    tr = dev.loc[dev["cv_fold"] != 0]
    e = (tr["future_log10_fc_plus_1"] - tr["index_log10_fc_same_day"]).to_numpy()
    w = 1.0 / tr["participant_id"].map(tr["participant_id"].value_counts()).to_numpy()
    exp = r.raw_probability(sub.loc[rise.index, "index_log10_fc_same_day"].to_numpy(),
                            sub.loc[rise.index, "index_log10_fc_same_day"].to_numpy() + 0.30, e, w)
    np.testing.assert_allclose(rise["p_raw"].to_numpy(), exp)
    assert {"fold", "model_id", "target", "coef", "intercept"} <= set(recs[0]["platt"][0])


def test_platt_never_sees_outer_fold_labels_or_participants():
    dev = prob_dev()
    calls: list = []

    def predictor(rows_fit, rows_pred):
        calls.append((set(dev["participant_id"].iloc[rows_fit]), set(dev["participant_id"].iloc[rows_pred])))
        return dev["index_log10_fc_same_day"].to_numpy()[rows_pred] + 0.1

    base, _ = r.probability_oof("X", dev, outer_folds=[0], predictor=predictor)
    outer = set(dev.loc[dev["cv_fold"] == 0, "participant_id"])
    # inner refits (3) + outer refit (1); none ever includes or predicts-from outer participants in training
    assert len(calls) == 4 and all(not (fit & outer) for fit, _ in calls)
    assert all(not (pred & outer) for fit, pred in calls[:3])
    # perturb outer-fold labels: calibrated probabilities and Platt coefficients must not change
    dev2 = dev.copy()
    m = dev2["cv_fold"] == 0
    dev2.loc[m, "future_log10_fc_plus_1"] = dev2.loc[m, "future_log10_fc_plus_1"] + 1.0
    pert, rec2 = r.probability_oof("X", dev2, outer_folds=[0], predictor=predictor)
    np.testing.assert_array_equal(base["p_calibrated"].to_numpy(), pert["p_calibrated"].to_numpy())
    np.testing.assert_array_equal(base["p_raw"].to_numpy(), pert["p_raw"].to_numpy())


def test_probability_oof_calibration_improves_overconfident_residuals():
    # y = y_index + 1.5 f0; LAD AR(1) ignores f0 so raw probabilities are mis-specified; Platt must
    # reduce the log loss of the rise target relative to the raw probabilities on pooled OOF rows.
    dev = prob_dev(n_part=40, seed=3)
    tab, _ = r.probability_oof("LAD_AR1", dev)
    t = tab[tab["target"] == "rise_0.30"]
    eps = 1e-6

    def ll(p, y):
        p = np.clip(p, eps, 1 - eps)
        return float(-np.mean(y * np.log(p) + (1 - y) * np.log(1 - p)))

    assert ll(t["p_calibrated"].to_numpy(), t["y_binary"].to_numpy()) <= ll(t["p_raw"].to_numpy(), t["y_binary"].to_numpy()) + 1e-9


def test_probability_oof_deterministic_and_one_class_raises():
    dev = prob_dev()
    a, _ = r.probability_oof("LAD_AR1", dev, outer_folds=[0, 1])
    b, _ = r.probability_oof("LAD_AR1", dev, outer_folds=[0, 1])
    pd.testing.assert_frame_equal(a, b, check_exact=True)
    dev2 = dev.copy()
    dev2["future_log10_fc_plus_1"] = dev2["index_log10_fc_same_day"] + 0.01  # no rises anywhere
    with pytest.raises(ValueError, match="both classes"):
        r.probability_oof("Persistence", dev2, outer_folds=[0])


def test_probability_oof_nested_arm_runs_on_matrix_features():
    dev = prob_dev(n_part=15)
    tab, recs = r.probability_oof("MX", dev, make_transformer=matrix_factory(dev), outer_folds=[0])
    assert set(tab["model_id"]) == {"MX__nested"} and len(recs) == 1


def test_attn_requested_with_mixed_arms_runs_only_on_trajectory_arms(monkeypatch):
    calls = []

    def fake_attn(arm, dev, fold, ctx, ibd_only=True):
        calls.append(arm)
        return pd.DataFrame(columns=r.OOF_COLUMNS), {"arm": arm, "outer_fold": fold, "model": "MicroTrace-Attn"}

    monkeypatch.setattr(r, "run_attn_fold", fake_attn)
    monkeypatch.setattr(r, "run_outer_fold", lambda arm, dev, fold, make: (pd.DataFrame(columns=r.OOF_COLUMNS), {"arm": arm, "outer_fold": fold}))
    dev = make_dev("linear", n_part=10)
    for arm in ("M1", "M1_traj", "M5"):
        r._task(arm, "ibd", 0, dev, None, ("attn",))
    assert calls == ["M1_traj", "M5"]
    with pytest.raises(ValueError, match="none of them"):
        r.run_c1_v2(None, ["ibd"], arms=["M1"], secondary=["attn"], out_dir="unused")
