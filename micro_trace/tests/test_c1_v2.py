"""Tests for the C1 v2 runner core (Amendment 1 section 4) and ledger I-031."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from sklearn.linear_model import QuantileRegressor

from micro_trace.c1 import run_c1_v2 as r
from micro_trace.c1.cohort import combine_fc_columns


# ---------------------------------------------------------------- synthetic data
def make_dev(kind: str, n_part: int = 20, seed: int = 0) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(n_part):
        for j in range(5):
            f = rng.normal(size=4)
            if kind == "linear":
                delta = 0.8 * f[0] - 0.5 * f[1] + rng.normal(scale=0.01)
            else:  # symmetric band in f0: no linear model can fit it, trees can
                delta = 2.0 * float(abs(f[0]) > 0.8) - 0.8 + rng.normal(scale=0.05)
            y_idx = float(rng.normal(loc=1.5, scale=0.3))
            rows.append({
                "pair_id": f"P{p:02d}__{j}", "participant_id": f"P{p:02d}", "diagnosis": "CD",
                "cv_fold": p % 5, "index_log10_fc_same_day": y_idx, "future_log10_fc_plus_1": y_idx + delta,
                "elapsed_days": float(rng.integers(7, 90)), **{f"f{i}": f[i] for i in range(4)},
            })
    return pd.DataFrame(rows)


FEATS = ["f0", "f1", "f2", "f3"]


def matrix_factory(dev: pd.DataFrame, fit_log: list | None = None):
    return lambda: r.MatrixArmTransformer(dev, FEATS, fit_log)


@pytest.fixture(scope="module")
def linear_run():
    dev = make_dev("linear")
    log: list = []
    fits: list = []
    table, recs = r.run_nested_arm("MX", dev, matrix_factory(dev, fits), split_log=log)
    return dev, table, recs, log, fits


@pytest.fixture(scope="module")
def xor_run():
    dev = make_dev("xor", n_part=25)
    table, recs = r.run_nested_arm("MX", dev, matrix_factory(dev))
    return dev, table, recs


# ---------------------------------------------------------------- (a) split isolation
def test_split_isolation_at_all_levels(linear_run):
    _, _, recs, log, _ = linear_run
    levels = {e["level"] for e in log}
    assert levels == {"middle", "inner"}
    for e in log:
        assert not (e["train_participants"] & e["val_participants"]), e["level"]
    assert len(recs) == 5


def test_every_fit_excludes_outer_validation_participants():
    dev = make_dev("linear", n_part=15)
    fits: list = []
    log: list = []
    r.run_outer_fold("MX", dev, 2, matrix_factory(dev, fits), split_log=log)
    outer_val = set(dev.loc[dev["cv_fold"] == 2, "participant_id"])
    assert fits and all(not (f & outer_val) for f in fits)
    # inner splits inside a middle-training set stay inside it
    mids = [e for e in log if e["level"] == "middle"]
    for e in log:
        if e["level"] == "inner" and "middle" in e:
            tr = [m for m in mids if m["outer_fold"] == e["outer_fold"]]
            assert any((e["train_participants"] | e["val_participants"]) <= m["train_participants"] for m in tr)


# ---------------------------------------------------------------- (b) preprocessing inside splits
class StubPipeline:
    fit_ids: list = []
    transform_ids: list = []

    def __init__(self, arm, ibd_only, guilds_cfg):
        self.feature_names_ = ["f0", "f1", "f2", "f3"]

    def fit(self, train_pairs_df, visit_store_df, omics_dict):
        StubPipeline.fit_ids.append(frozenset(train_pairs_df["participant_id"]))
        return self

    def transform(self, pairs_df, visit_store_df, omics_dict, standardize=False):
        StubPipeline.transform_ids.append(frozenset(pairs_df["participant_id"]))
        return pairs_df[FEATS].to_numpy(dtype=float), FEATS


def test_arm_transformer_fits_only_on_training_rows():
    dev = make_dev("linear", n_part=15)
    StubPipeline.fit_ids, StubPipeline.transform_ids = [], []
    cache: dict = {}
    mk = lambda: r.C1ArmTransformer("M1", None, None, dev, True, None, StubPipeline, cache)  # noqa: E731
    groups = dev["participant_id"].to_numpy()
    _, _, delta = r._targets(dev)
    rows_train = np.flatnonzero(dev["cv_fold"].to_numpy() != 0)
    (tr, va) = r.grouped_splits(groups[rows_train], 3, "middle")[0]
    r.fit_predict_family("ElasticNet", rows_train[tr], rows_train[va], groups, delta, mk, 0)
    val_p = set(groups[rows_train[va]])
    assert StubPipeline.fit_ids and all(not (f & val_p) for f in StubPipeline.fit_ids)
    # cache: one fit per distinct training set (3 inner folds + the refit on the whole middle-train set)
    assert len(StubPipeline.fit_ids) == 4


def test_feature_cache_does_not_change_results():
    dev = make_dev("linear", n_part=15)
    groups = dev["participant_id"].to_numpy()
    _, _, delta = r._targets(dev)
    rows_train = np.flatnonzero(dev["cv_fold"].to_numpy() != 1)
    rows_val = np.flatnonzero(dev["cv_fold"].to_numpy() == 1)
    cached = lambda c: (lambda: r.C1ArmTransformer("M1", None, None, dev, True, None, StubPipeline, c))  # noqa: E731
    p1, _ = r.fit_predict_family("QuantileRegressor(0.5)", rows_train, rows_val, groups, delta, cached({}), 1)
    p2, _ = r.fit_predict_family("QuantileRegressor(0.5)", rows_train, rows_val, groups, delta, cached(None), 1)
    assert np.array_equal(p1, p2)


# ---------------------------------------------------------------- (c) synthetic family recovery
def test_linear_target_selects_elasticnet_every_fold(linear_run):
    _, _, recs, _, _ = linear_run
    assert [x["chosen_family"] for x in recs] == ["ElasticNet"] * 5
    for x in recs:
        m = x["middle_mae"]
        assert m["HGB-L2"] > m["ElasticNet"] + 0.002 and m["HGB-L1"] > m["ElasticNet"] + 0.002


def test_nonlinear_target_selects_hgb_every_fold(xor_run):
    _, table, recs = xor_run
    for x in recs:
        assert x["chosen_family"] in ("HGB-L2", "HGB-L1")
        m = x["middle_mae"]
        assert min(m["HGB-L2"], m["HGB-L1"]) + 0.002 < min(m["ElasticNet"], m["QuantileRegressor(0.5)"])
    nested = table[table["selection"] == "nested"]
    assert set(nested["family"]) <= {"HGB-L2", "HGB-L1"}


def test_oof_schema_and_row_counts(linear_run):
    dev, table, _, _, _ = linear_run
    assert set(r.OOF_COLUMNS) - {"population"} <= set(table.columns)
    nested = table[table["selection"] == "nested"]
    assert len(nested) == len(dev) and nested["pair_id"].is_unique
    assert table[table["selection"] == "fixed"]["model_id"].nunique() == 4
    assert np.allclose(table["prediction"], table["y_index"] + table["delta_pred"])
    assert np.allclose(table["y_true"] - table["y_index"], table["delta_true"])


# ---------------------------------------------------------------- (d) LAD AR(1), families
def test_lad_ar1_equals_direct_quantile_regressor():
    dev = make_dev("linear", n_part=15)
    tr, va = dev[dev["cv_fold"] != 0], dev[dev["cv_fold"] == 0]
    got = r.fit_predict_baseline("LAD_AR1", tr, va)
    ref = QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs").fit(
        tr[["index_log10_fc_same_day"]].to_numpy(), tr["future_log10_fc_plus_1"].to_numpy())
    assert np.allclose(got, ref.predict(va[["index_log10_fc_same_day"]].to_numpy()), atol=1e-12)


def test_horizon_baseline_design_and_simple_baselines():
    dev = make_dev("linear", n_part=15)
    tr, va = dev[dev["cv_fold"] != 0], dev[dev["cv_fold"] == 0]
    assert np.allclose(r.fit_predict_baseline("Persistence", tr, va), va["index_log10_fc_same_day"])
    assert np.allclose(r.fit_predict_baseline("B0", tr, va), tr["future_log10_fc_plus_1"].mean())
    y, h = tr["index_log10_fc_same_day"].to_numpy(), np.log1p(tr["elapsed_days"].to_numpy())
    X = np.column_stack([np.ones_like(y), y, h, y * h])
    beta = np.linalg.lstsq(X, tr["future_log10_fc_plus_1"].to_numpy(), rcond=None)[0]
    yv, hv = va["index_log10_fc_same_day"].to_numpy(), np.log1p(va["elapsed_days"].to_numpy())
    exp = beta[0] + beta[1] * yv + beta[2] * hv + beta[3] * yv * hv
    assert np.allclose(r.fit_predict_baseline("OLS_AR1_horizon", tr, va), exp, atol=1e-9)
    lad_h = r.fit_predict_baseline("LAD_AR1_horizon", tr, va)
    assert lad_h.shape == (len(va),) and np.isfinite(lad_h).all()


def test_family_grids_scoring_and_settings():
    t = r.MatrixArmTransformer(make_dev("linear", n_part=6), FEATS)
    splits = [(np.arange(3), np.arange(3, 6))]
    qr = r.build_family_search("QuantileRegressor(0.5)", t, splits, 0)
    assert qr.scoring == "neg_mean_absolute_error"
    assert np.allclose(qr.param_grid["model__alpha"], np.logspace(-4, 0, 13))
    m = qr.estimator.named_steps["model"]
    assert m.quantile == 0.5 and m.solver == "highs"
    en = r.build_family_search("ElasticNet", t, splits, 0)
    assert en.scoring == "neg_mean_squared_error"
    assert en.param_grid["model__l1_ratio"] == [0.1, 0.5, 0.7, 0.9, 0.95, 1.0]
    assert en.estimator.named_steps["model"].max_iter == 5000
    h1 = r.build_family_search("HGB-L1", t, splits, 3).named_steps["model"]
    h2 = r.build_family_search("HGB-L2", t, splits, 3).named_steps["model"]
    assert (h1.loss, h2.loss) == ("absolute_error", "squared_error")
    assert (h1.max_iter, h1.max_depth, h1.learning_rate, h1.min_samples_leaf, h1.l2_regularization,
            h1.random_state) == (120, 5, 0.05, 20, 1.0, 45)


# ---------------------------------------------------------------- (e) bootstrap
def _toy_oof():
    rng = np.random.default_rng(3)
    rows = []
    for p in range(8):
        for j in range(rng.integers(1, 5)):
            rows.append((f"p{p}", f"p{p}__{j}", rng.normal()))
    d = pd.DataFrame(rows, columns=["participant_id", "pair_id", "y_true"])
    ref = d.assign(prediction=d["y_true"] + rng.normal(scale=0.6, size=len(d)))
    cand = d.assign(prediction=d["y_true"] + rng.normal(scale=0.3, size=len(d)))
    return ref, cand


def test_bootstrap_matches_hand_loop_and_resamples_participants():
    ref, cand = _toy_oof()
    B, seed = 300, 42
    got = r.participant_cluster_bootstrap(ref, cand, B=B, seed=seed)
    pids = sorted(ref["participant_id"].unique())
    draws = np.random.default_rng(seed).integers(0, len(pids), size=(B, len(pids)))
    deltas = []
    for b in range(B):
        rr, cc = [], []
        for g in draws[b]:  # whole participants travel together, duplicates repeated
            rr.append(ref[ref["participant_id"] == pids[g]])
            cc.append(cand[cand["participant_id"] == pids[g]])
        rr, cc = pd.concat(rr), pd.concat(cc)
        deltas.append((rr["y_true"] - rr["prediction"]).abs().mean() - (cc["y_true"] - cc["prediction"]).abs().mean())
    deltas = np.array(deltas)
    lo, hi = np.percentile(deltas, [2.5, 97.5])
    p = min(1.0, 2 * min(np.mean(deltas <= 0), np.mean(deltas >= 0)))
    assert got["ci_low"] == pytest.approx(lo, abs=1e-12) and got["ci_high"] == pytest.approx(hi, abs=1e-12)
    assert got["p"] == pytest.approx(p, abs=1e-12)
    point = (ref["y_true"] - ref["prediction"]).abs().mean() - (cand["y_true"] - cand["prediction"]).abs().mean()
    assert got["delta_mae"] == pytest.approx(point, abs=1e-12)
    # sign convention: candidate better (smaller error) -> positive
    assert got["delta_mae"] > 0
    assert r.participant_cluster_bootstrap(cand, ref, B=B, seed=seed)["delta_mae"] == pytest.approx(-point)


def test_bootstrap_shares_draws_across_contrasts():
    ref, cand = _toy_oof()
    boot = r.ClusterBootstrap(ref["participant_id"], B=50, seed=42)
    a = boot.contrast(ref, cand)
    b = r.participant_cluster_bootstrap(ref, cand, B=50, seed=42)
    assert a == b


# ---------------------------------------------------------------- (f) 1/m_p MAE
def test_weighted_mae_matches_hand_computation():
    pid = np.array(["a", "a", "a", "b", "c", "c"])
    yt = np.array([1.0, 2.0, 3.0, 1.0, 0.0, 1.0])
    yp = np.array([1.5, 2.0, 2.0, 0.0, 0.5, 1.0])
    w = np.array([1 / 3, 1 / 3, 1 / 3, 1.0, 0.5, 0.5])
    err = np.abs(yt - yp)
    hand = (w * err).sum() / w.sum()
    assert r.weighted_mae(pid, yt, yp) == pytest.approx(hand)
    assert hand == pytest.approx(np.mean([np.mean(err[:3]), err[3], np.mean(err[4:])]))
    assert r.pooled_mae(yt, yp) == pytest.approx(err.mean())


def test_weighted_bootstrap_uses_participant_means():
    ref, cand = _toy_oof()
    boot = r.ClusterBootstrap(ref["participant_id"], B=20, seed=1)
    out = boot.contrast(ref, cand, weighted=True)
    ea = (ref["y_true"] - ref["prediction"]).abs().groupby(ref["participant_id"]).mean()
    eb = (cand["y_true"] - cand["prediction"]).abs().groupby(cand["participant_id"]).mean()
    assert out["delta_mae"] == pytest.approx((ea - eb).mean())


def test_metrics_and_class_agreement():
    yt = np.log10(np.array([10.0, 60.0, 200.0, 300.0]) + 1)
    yp = np.log10(np.array([20.0, 40.0, 210.0, 100.0]) + 1)
    assert r.class_agreement(yt, yp, (50, 250))["accuracy"] == pytest.approx(0.5)  # classes 0,1,1,2 vs 0,0,1,1
    four = r.class_agreement(yt, yp, (50, 150, 250))
    assert np.array(four["confusion_true_by_pred"]).shape == (4, 4)
    oof = pd.DataFrame({"participant_id": ["a", "a", "b", "b"], "y_true": yt, "prediction": yp})
    m = r.oof_metrics(oof)
    assert m["median_ae_ugg"] == pytest.approx(np.median([10.0, 20.0, 10.0, 200.0]))


# ---------------------------------------------------------------- (g) Holm
def test_holm_matches_hand_computation():
    p = [0.01, 0.04, 0.03, 0.005]
    # sorted: .005(x4=.02), .01(x3=.03), .03(x2=.06), .04(x1=.04->max with .06 = .06)
    assert r.holm_adjust(p) == pytest.approx([0.03, 0.06, 0.06, 0.02])
    assert r.holm_adjust([0.5, 0.9]) == pytest.approx([1.0, 1.0])
    assert r.holm_adjust([0.2]) == pytest.approx([0.2])


def test_stratum_rule():
    assert not r.stratum_ci_allowed(9, 50) and not r.stratum_ci_allowed(40, 9)
    assert r.stratum_ci_allowed(10, 10) and r.stratum_ci_allowed(10)


# ---------------------------------------------------------------- (h) tie rules
def test_family_tie_rule():
    base = {"ElasticNet": 0.50, "QuantileRegressor(0.5)": 0.50, "HGB-L2": 0.50, "HGB-L1": 0.50}
    assert r.choose_family(base) == "ElasticNet"
    assert r.choose_family({**base, "ElasticNet": 0.5019, "HGB-L1": 0.40}) == "HGB-L1"  # >band -> best
    assert r.choose_family({**base, "ElasticNet": 0.5 + 0.0019, "QuantileRegressor(0.5)": 0.5}) == "ElasticNet"
    assert r.choose_family({**base, "ElasticNet": 0.5021}) == "QuantileRegressor(0.5)"
    assert r.choose_family({**base, "ElasticNet": 0.6, "QuantileRegressor(0.5)": 0.6, "HGB-L1": 0.4,
                            "HGB-L2": 0.4015}) == "HGB-L2"
    with pytest.raises(ValueError):
        r.choose_family({"ElasticNet": 0.1})


def _c(name, mae, nf=None):
    return {"name": name, "oof_mae": mae, "n_features": nf}


def test_select_final_model_rule_and_order():
    assert r.select_final_model([_c("M5", 0.40), _c("M1", 0.4019), _c("LAD_AR1", 0.50)])["selected"] == "M1"
    out = r.select_final_model([_c("M4", 0.400), _c("Persistence", 0.401), _c("LAD_AR1", 0.402)])
    assert out["selected"] == "Persistence" and out["band"] == ["LAD_AR1", "M4", "Persistence"]
    # just outside the band
    assert r.select_final_model([_c("M4", 0.400), _c("Persistence", 0.4021)])["selected"] == "M4"
    # full order, all inside the band
    order = ["B0", "Persistence", "LAD_AR1", "OLS_AR1", "LAD_AR1_horizon", "OLS_AR1_horizon", "M1", "M1+seq",
             "M1_traj", "M2", "M4", "M5"]
    for i, name in enumerate(order):
        rest = [_c(n, 0.4) for n in order[i:]]
        assert r.select_final_model(rest[::-1])["selected"] == name
    assert [r.COMPLEXITY_RANK[n] for n in ("M2", "M3")] == [9, 9]


def test_select_final_m2_m3_tie_prefers_fewer_features():
    out = r.select_final_model([_c("M2", 0.40, 120), _c("M3", 0.401, 80), _c("M4", 0.399, 200)])
    assert out["selected"] == "M3"
    out = r.select_final_model([_c("M2", 0.40, 70), _c("M3", 0.401, 80)])
    assert out["selected"] == "M2"
    with pytest.raises(ValueError):
        r.select_final_model([_c("M2", 0.40), _c("M3", 0.40)])
    with pytest.raises(ValueError):
        r.select_final_model([_c("RandomForest", 0.3)])


# ---------------------------------------------------------------- (i) dev loader / seal
@pytest.mark.requires_raw_data
def test_load_dev_pairs_never_returns_test_participants():
    audit = pd.read_csv(r.resolve_project_paths(None).c1_reports_dir / "split_audit_80_20.csv")
    test_ids = set(audit.loc[audit["partition"] == "test", "participant_id"])
    ibd = r.load_dev_pairs(None, "ibd")
    allp = r.load_dev_pairs(None, "all")
    assert (len(ibd), ibd["participant_id"].nunique()) == (286, 56)
    assert (len(allp), allp["participant_id"].nunique()) == (371, 75)
    assert not (set(ibd["participant_id"]) & test_ids) and not (set(allp["participant_id"]) & test_ids)
    assert set(ibd["diagnosis"]) == {"CD", "UC"} and "nonIBD" in set(allp["diagnosis"])
    assert ibd.groupby("cv_fold")["participant_id"].nunique().tolist() == [12, 11, 11, 11, 11]
    assert ibd.groupby("cv_fold").size().tolist() == [50, 50, 67, 57, 62]


@pytest.mark.requires_raw_data
def test_validate_dev_frame_rejects_test_participant():
    ibd = r.load_dev_pairs(None, "ibd")
    leaked = {ibd["participant_id"].iloc[0]}
    with pytest.raises(AssertionError, match="Test participants"):
        r._validate_dev_frame(ibd, leaked, "ibd")
    with pytest.raises(AssertionError):
        r._validate_dev_frame(ibd.iloc[:-1], set(), "ibd")


def test_targets_missing_values_raise():
    dev = make_dev("linear", n_part=6)
    dev.loc[0, "future_log10_fc_plus_1"] = np.nan
    with pytest.raises(ValueError):
        r._targets(dev)


# ---------------------------------------------------------------- (j) determinism and output
def test_determinism_two_runs_identical():
    dev = make_dev("linear", n_part=15)
    t1, _ = r.run_nested_arm("MX", dev, matrix_factory(dev), outer_folds=[0, 1])
    t2, _ = r.run_nested_arm("MX", dev, matrix_factory(dev), outer_folds=[0, 1])
    pd.testing.assert_frame_equal(t1, t2, check_exact=True)


def test_baseline_oof_schema_and_cli_output(tmp_path):
    dev = make_dev("linear", n_part=15)
    base = r.baseline_oof(dev)
    assert set(base["model_id"]) == set(r.BASELINES) and len(base) == 6 * len(dev)
    assert base.groupby("model_id")["pair_id"].nunique().eq(len(dev)).all()
    mae = {m: g["delta_true"].abs().mean() for m, g in base.groupby("model_id")}
    assert mae["Persistence"] == pytest.approx(dev["future_log10_fc_plus_1"].sub(dev["index_log10_fc_same_day"]).abs().mean())


# ---------------------------------------------------------------- I-031
def test_combine_fc_columns_agreement_check():
    a = pd.Series([1.0, np.nan, 3.0, 4.0])
    b = pd.Series([1.0005 - 0.0004, 2.0, np.nan, np.nan])
    assert combine_fc_columns(a, b).tolist() == [1.0, 2.0, 3.0, 4.0]
    with pytest.raises(ValueError, match="both FC columns"):
        combine_fc_columns(pd.Series([1.0]), pd.Series([1.01]))


# ---------------------------------------------------------------- (k) P-1 FC floor (Amendment 1 s.11.2)
def _fc_pairs() -> pd.DataFrame:
    idx = np.array([5.0, 20.0, 15.6, 300.0])
    nxt = np.array([10.0, 3.0, 40.0, 15.0])
    return pd.DataFrame({
        "index_fc_same_day": idx, "future_fc": nxt,
        "index_log10_fc_same_day": np.log10(idx + 1.0), "future_log10_fc_plus_1": np.log10(nxt + 1.0),
    })


def test_floor_applied_to_index_and_next_fc_and_target_stays_log10_plus_1():
    out = r.apply_fc_floor_to_pairs(_fc_pairs(), 15.6)
    np.testing.assert_allclose(out["index_fc_same_day"], [15.6, 20.0, 15.6, 300.0])
    np.testing.assert_allclose(out["future_fc"], [15.6, 15.6, 40.0, 15.6])
    np.testing.assert_allclose(out["index_log10_fc_same_day"], np.log10(out["index_fc_same_day"] + 1.0))
    np.testing.assert_allclose(out["future_log10_fc_plus_1"], np.log10(out["future_fc"] + 1.0))


def test_floor_none_leaves_pairs_unchanged_and_input_not_mutated():
    src = _fc_pairs()
    pd.testing.assert_frame_equal(r.apply_fc_floor_to_pairs(src, None), src, check_exact=True)
    before = src.copy()
    r.apply_fc_floor_to_pairs(src, 15.6)
    pd.testing.assert_frame_equal(src, before, check_exact=True)


def test_floor_pairs_missing_or_invalid_raises():
    bad = _fc_pairs()
    bad.loc[1, "future_fc"] = np.nan
    with pytest.raises(ValueError):
        r.apply_fc_floor_to_pairs(bad, 15.6)
    with pytest.raises(ValueError):
        r.apply_fc_floor_to_pairs(_fc_pairs().drop(columns=["future_fc"]), 15.6)
    with pytest.raises(ValueError):
        r.apply_fc_floor_to_pairs(_fc_pairs(), -1.0)


def _fc_store() -> pd.DataFrame:
    from micro_trace.c1.features import compute_causal_variable_trajectory
    rows = []
    for pid, fcs in (("A", [4.0, 30.0, np.nan, 10.0]), ("B", [100.0, 2.0, 50.0, 60.0])):
        lg = np.log10(np.array(fcs) + 1.0)
        st = compute_causal_variable_trajectory(pd.date_range("2020-01-01", periods=4, freq="10D"), lg, False)
        for k in range(4):
            row = {"collection_event_id": f"{pid}{k}", "participant_id": pid,
                   "event_date": str(pd.Timestamp("2020-01-01") + pd.Timedelta(days=10 * k))[:10],
                   "fc_value": fcs[k], "fc_log10": lg[k]}
            row.update({f"fc_log10_{key}": v[k] for key, v in st.items()})
            rows.append(row)
    return pd.DataFrame(rows)


def test_floor_applied_to_trajectory_fc_history():
    from micro_trace.c1.features import compute_causal_variable_trajectory
    store = _fc_store()
    out = r.apply_fc_floor_to_store(store, 15.6)
    a = out[out["participant_id"] == "A"]
    np.testing.assert_allclose(a["fc_value"].to_numpy(), [15.6, 30.0, np.nan, 15.6])
    exp_log = np.log10(np.array([15.6, 30.0, np.nan, 15.6]) + 1.0)
    np.testing.assert_allclose(a["fc_log10"].to_numpy(), exp_log)
    exp = compute_causal_variable_trajectory(pd.date_range("2020-01-01", periods=4, freq="10D"), exp_log, False)
    for key, v in exp.items():
        np.testing.assert_allclose(a[f"fc_log10_{key}"].to_numpy(), v, err_msg=key)
    # previous value at visit 1 is the floored first value, not the raw 4.0
    assert a["fc_log10_prev"].iloc[1] == pytest.approx(np.log10(16.6))
    assert a["fc_log10_roll_min"].iloc[3] == pytest.approx(np.log10(16.6))


def test_floor_none_leaves_store_unchanged():
    store = _fc_store()
    pd.testing.assert_frame_equal(r.apply_fc_floor_to_store(store, None), store, check_exact=True)


def test_floor_store_does_not_change_other_rows():
    store = _fc_store()
    out = r.apply_fc_floor_to_store(store, 15.6)
    np.testing.assert_array_equal(out["collection_event_id"].to_numpy(), store["collection_event_id"].to_numpy())
    assert out.loc[store["fc_value"] >= 15.6, "fc_value"].equals(store.loc[store["fc_value"] >= 15.6, "fc_value"])


@pytest.mark.requires_raw_data
def test_load_dev_pairs_floor_real_cohort_counts_and_target():
    base = r.load_dev_pairs(None, "ibd")
    fl = r.load_dev_pairs(None, "ibd", fc_floor=15.6)
    assert (len(fl), fl["participant_id"].nunique()) == (286, 56)
    assert (fl["index_fc_same_day"] >= 15.6).all() and (fl["future_fc"] >= 15.6).all()
    assert (fl["index_log10_fc_same_day"] >= np.log10(16.6) - 1e-12).all()
    low = base["index_fc_same_day"] < 15.6
    assert low.any() and (fl.loc[low, "index_fc_same_day"] == 15.6).all()
    np.testing.assert_array_equal(fl.loc[~low, "index_log10_fc_same_day"], base.loc[~low, "index_log10_fc_same_day"])
    np.testing.assert_allclose(fl["future_log10_fc_plus_1"], np.log10(fl["future_fc"] + 1.0))
    assert base["pair_id"].tolist() == fl["pair_id"].tolist()


@pytest.mark.requires_raw_data
def test_feature_context_floor_only_dev_participants_and_runlog_field(tmp_path):
    dev = r.load_dev_pairs(None, "ibd")
    ctx = r.load_feature_context(None, dev, fc_floor=15.6)
    assert set(ctx.visit_store_df["participant_id"]) <= set(dev["participant_id"])
    fc = ctx.visit_store_df["fc_value"].dropna()
    assert (fc >= 15.6).all()
    assert ctx.visit_store_df["fc_log10_roll_min"].dropna().min() >= np.log10(16.6) - 1e-12
    log = r.run_c1_v2(None, ["ibd"], arms=[], max_outer_folds=1, out_dir=tmp_path, fc_floor=15.6, tag="t")
    assert log["fc_floor"] == 15.6 and log["tag"] == "t"
    assert r.run_c1_v2(None, ["ibd"], arms=[], max_outer_folds=1, out_dir=tmp_path)["fc_floor"] is None
