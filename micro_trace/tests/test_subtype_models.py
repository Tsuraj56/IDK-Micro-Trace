from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from micro_trace.exploratory import subtype_models as sm


def _oof(pred, y=(1.0, 2.0, 3.0, 4.0), pid=("a", "a", "b", "b")):
    return pd.DataFrame({"pair_id": range(4), "participant_id": pid, "y_true": y, "prediction": pred})


def test_group_frames_blank_only_inapplicable_scores_and_keep_groups_apart():
    pairs = pd.DataFrame({"diagnosis": ["CD", "UC", "nonIBD"], "participant_id": ["p", "q", "r"]} | {
        c: [1.0, 2.0, 3.0] for c in (*sm.SCORES["hbi"], *sm.SCORES["sccai"], "Age at diagnosis")})
    store = pd.DataFrame({"participant_id": ["p", "q", "r"], "hbi_prev": 1.0, "sccai_prev": 1.0})
    cd, cd_s = sm.group_frames(pairs, store, "CD")
    assert list(cd["participant_id"]) == ["p"] and cd["sccai"].iloc[0] == 0.0 and cd["hbi"].iloc[0] == 1.0
    assert cd_s["sccai_prev"].iloc[0] == 0.0 and cd_s["hbi_prev"].iloc[0] == 1.0
    uc, _ = sm.group_frames(pairs, store, "UC")
    assert uc["hbi"].iloc[0] == 0.0 and uc["Abdominal pain"].iloc[0] == 0.0 and uc["sccai"].iloc[0] == 2.0
    non, _ = sm.group_frames(pairs, store, "nonIBD")
    assert (non[["hbi", "sccai", "Age at diagnosis"]].to_numpy() == 0.0).all()
    assert pairs["hbi"].tolist() == [1.0, 2.0, 3.0]  # inputs untouched


def test_bootstrap_delta_sign_and_pair_alignment():
    worse, better = _oof([0.0, 1.0, 2.0, 3.0]), _oof([1.0, 2.0, 3.0, 4.0])
    r = sm.cluster_bootstrap_delta(worse, better)
    assert r["delta_mae"] == pytest.approx(1.0) and r["ci_low"] == pytest.approx(1.0) and r["p"] == 0.0
    with pytest.raises(ValueError):
        sm.cluster_bootstrap_delta(worse, better.iloc[:3])


def test_direction_accuracy_is_undefined_for_persistence():
    o = pd.DataFrame({"delta_pred": [0.0, 0.0], "delta_true": [0.1, -0.1]})
    assert np.isnan(sm.direction_accuracy(o))
    assert sm.direction_accuracy(o.assign(delta_pred=[0.2, 0.3])) == 0.5


def _rows(n_p=8, n_v=5, seed=0):
    rng = np.random.default_rng(seed)
    n = n_p * n_v
    return pd.DataFrame({"participant_id": np.repeat([f"P{i}" for i in range(n_p)], n_v), "index_log10_fc_same_day": rng.normal(size=n),
                         "elapsed_days": rng.integers(5, 90, n).astype(float), "log_read_depth": rng.normal(size=n),
                         "antibiotics": rng.integers(0, 2, n).astype(float), "immunosuppressants": rng.integers(0, 2, n).astype(float),
                         "consent_age": np.repeat(rng.normal(30, 5, n_p), n_v), "sex_male": np.repeat(np.arange(n_p) % 2, n_v).astype(float),
                         "site_name": np.repeat(np.array(["A", "B"])[np.arange(n_p) % 2], n_v)})


def test_design_drops_collinear_site_but_never_a_required_column():
    rows = _rows()
    X, names, kb = sm.next_visit_design(rows, np.random.default_rng(1).normal(size=len(rows)))
    assert "site_B" not in names  # identical to sex_male here, so it adds no rank
    assert X.shape[1] == len(names) and kb == 3
    with pytest.raises(ValueError):
        sm.next_visit_design(rows, np.ones(len(rows)))
    with pytest.raises(ValueError):
        sm.next_visit_design(rows.assign(antibiotics=np.nan), np.arange(len(rows), dtype=float))


def test_next_visit_fit_recovers_effect_and_keeps_failed_features_in_bh():
    rows = _rows(n_p=20, n_v=5, seed=3).assign(site_name="A")
    rng = np.random.default_rng(5)
    x = rng.normal(size=len(rows))
    rows["future_log10_fc_plus_1"] = rows["index_log10_fc_same_day"] + 0.8 * x / np.std(x, ddof=1) + rng.normal(0, 0.2, len(rows))
    feats = pd.DataFrame({"good": x, "flat": np.ones(len(rows))})
    empty = {"kept": [], "features": pd.DataFrame(index=rows.index)}
    d = sm.fit_group_next_visit(rows, {"species": {"kept": ["good", "flat"], "features": feats}, "pathway": empty, "guild": empty})
    g, f = d[d.feature == "good"].iloc[0], d[d.feature == "flat"].iloc[0]
    assert g["coef"] == pytest.approx(0.8, abs=0.1) and g["p_t"] > g["p_normal"]  # t reference is more conservative
    assert f["status"] == "not_estimable" and np.isnan(f["fdr_bh"]) and g["fdr_bh"] == pytest.approx(min(1.0, 2 * g["p_t"]))
