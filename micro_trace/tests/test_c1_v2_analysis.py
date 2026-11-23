"""Tests for the C1 v2 development analyses (T-3.3 / T-3.4); synthetic data only."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from sklearn.metrics import balanced_accuracy_score, f1_score

from micro_trace.c1 import analyze_c1_v2 as a
from micro_trace.c1 import run_c1_v2 as r


def make_oof(n_part: int = 12, per: int = 4, seed: int = 0, models: dict | None = None) -> pd.DataFrame:
    """Synthetic OOF: true y, and per-model prediction = y_true + noise*scale."""
    rng = np.random.default_rng(seed)
    models = models or {"REF": 0.5, "CAND": 0.2}
    rows = []
    for p in range(n_part):
        for j in range(per):
            yi = float(rng.normal(1.5, 0.4))
            yt = yi + float(rng.normal(0, 0.3))
            noise = rng.normal(size=len(models))
            for k, (mid, scale) in enumerate(models.items()):
                pred = yt + scale * noise[k]
                rows.append({"pair_id": f"P{p:02d}__{j}", "participant_id": f"P{p:02d}", "population": "ibd",
                             "fold": p % 3, "model_id": mid, "arm": "x", "family": "f", "selection": "s",
                             "y_index": yi, "y_true": yt, "prediction": pred, "delta_true": yt - yi,
                             "delta_pred": pred - yi})
    return pd.DataFrame(rows)


def test_contrast_matches_runner_bootstrap_and_p_definition():
    oof = a.OOFSet(make_oof(), "t")
    cache = a.BootCache(B=500)
    rs = oof.resampler(cache)
    res = a.paired_contrast(oof, "REF", "CAND", rs)
    ref = r.participant_cluster_bootstrap(oof.models["REF"], oof.models["CAND"], B=500, boot=cache.get(oof.participant_id))
    for k in ("delta_mae", "ci_low", "ci_high", "p"):
        assert res[k] == pytest.approx(ref[k], abs=1e-12)
    b = res["boot_values"]
    assert res["p"] == pytest.approx(min(1.0, 2 * min(np.mean(b <= 0), np.mean(b >= 0))))
    assert res["delta_mae"] > 0  # candidate is closer to the truth


def test_bootstrap_p_on_constructed_example():
    # candidate strictly better on every pair -> no resample has delta <= 0 -> p = 0
    df = make_oof(models={"REF": 0.5, "CAND": 0.2})
    df.loc[df.model_id == "CAND", "prediction"] = df.loc[df.model_id == "CAND", "y_true"]  # perfect
    oof = a.OOFSet(df, "t")
    res = a.paired_contrast(oof, "REF", "CAND", oof.resampler(a.BootCache(B=300)))
    assert res["p"] == 0.0
    # identical models: delta == 0 everywhere -> P(<=0) = P(>=0) = 1 -> p = 1
    same = a.paired_contrast(oof, "REF", "REF", oof.resampler(a.BootCache(B=300)))
    assert same["delta_mae"] == 0.0 and same["p"] == 1.0


def test_holm_known_pvalues_and_family_isolation():
    assert r.holm_adjust([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
    df = make_oof(models={"M1__nested": 0.4, "M2__nested": 0.3, "M3__nested": 0.4, "M4__nested": 0.4,
                          "M1_traj__nested": 0.4, "M5__nested": 0.3, "LAD_AR1": 0.5, "LAD_AR1_horizon": 0.5})
    oof = a.OOFSet(df, "t")
    rows, _ = a.contrast_rows(oof, oof.resampler(a.BootCache(B=300)), "s", "ibd", a.CONFIRMATORY, "confirmatory", True)
    t = pd.DataFrame(rows)
    micro = t[(t.claim_family == "microbiome") & (~t.weighted_1_over_mp)]
    assert len(micro) == 4 and len(t[t.claim_family == "clinical"]) == 4  # 2 contrasts x {unweighted, weighted}
    assert micro["p_holm"].tolist() == pytest.approx(r.holm_adjust(micro["p"].tolist()))
    clin = t[(t.claim_family == "clinical") & (~t.weighted_1_over_mp)]
    assert clin["p_holm"].tolist() == pytest.approx(r.holm_adjust(clin["p"].tolist()))
    assert (t["win"] == ((t["delta_mae"] > 0) & (t["p_holm"] < 0.05))).all()


def test_shared_resamples_make_contrasts_additive():
    oof = a.OOFSet(make_oof(models={"A": 0.6, "B": 0.4, "C": 0.2}), "t")
    rs = oof.resampler(a.BootCache(B=400))
    ab = a.paired_contrast(oof, "A", "B", rs)["boot_values"]
    bc = a.paired_contrast(oof, "B", "C", rs)["boot_values"]
    ac = a.paired_contrast(oof, "A", "C", rs)["boot_values"]
    assert np.allclose(ab + bc, ac, atol=1e-12)
    cache = a.BootCache(B=50)
    assert cache.get(["x", "y", "z"]) is cache.get(["z", "y", "x", "x"])


def test_inverse_participant_weighting():
    # participant 1: one pair, error 1.0; participant 2: three pairs, error 0.0
    df = pd.DataFrame({"pair_id": ["a", "b", "c", "d"], "participant_id": ["p1", "p2", "p2", "p2"],
                       "population": "ibd", "fold": 0, "model_id": "M", "arm": "x", "family": "f", "selection": "s",
                       "y_index": 0.0, "y_true": [1.0, 0, 0, 0], "prediction": 0.0, "delta_true": 0.0, "delta_pred": 0.0})
    oof = a.OOFSet(df, "t")
    rs = oof.resampler(a.BootCache(B=10))
    assert rs.mean_point_boot(oof.abs_err("M"))[0] == pytest.approx(0.25)
    assert rs.mean_point_boot(oof.abs_err("M"), weighted=True)[0] == pytest.approx(0.5)
    assert r.weighted_mae(df["participant_id"], df["y_true"], df["prediction"]) == pytest.approx(0.5)


def test_stratum_rule_suppresses_cis():
    # 5 participants -> no CI in RQ1b binary metrics; 12 participants with >=10 events -> CI
    rng = np.random.default_rng(1)
    for n_part, expect_ci in ((5, False), (12, True)):
        pid = np.repeat([f"p{i}" for i in range(n_part)], 10 if n_part == 5 else 6)
        y = (rng.random(len(pid)) < 0.4).astype(int)
        y[:12] = 1
        p = np.clip(0.3 * y + rng.random(len(pid)) * 0.5, 0, 1)
        rs = a.Resampler(pid, a.BootCache(B=100))
        m = a.binary_metrics(y, p, rs, rs.G)
        assert m["ci_allowed"] is expect_ci
        assert np.isfinite(m["auroc"])
        assert np.isfinite(m["auroc_ci_low"]) is np.bool_(expect_ci)
    # < 10 events: counts, sensitivity and specificity only
    y = np.zeros(60, int)
    y[:4] = 1
    p = np.linspace(0, 1, 60)[::-1]
    rs = a.Resampler(np.repeat([f"p{i}" for i in range(20)], 3), a.BootCache(B=50))
    m = a.binary_metrics(y, p, rs, rs.G)
    assert m["events"] == 4 and not m["point_metrics_reported"] and np.isnan(m["auroc"])
    assert m["sensitivity_at_0.20"] == 1.0 and m["specificity_at_0.20"] == pytest.approx(
        np.sum((p[4:] < 0.2)) / 56)


def test_decision_curve_hand_example():
    y = np.array([1, 1, 0, 0, 0])
    p = np.array([0.9, 0.3, 0.4, 0.1, 0.05])
    # t = 0.2: flagged = {0.9, 0.3, 0.4}: TP=2, FP=1 -> 2/5 - 1/5 * 0.25 = 0.35
    assert a.net_benefit(y, p, [0.2])[0] == pytest.approx(0.35)
    # t = 0.5: flagged {0.9}: TP=1, FP=0 -> 0.2
    assert a.net_benefit(y, p, [0.5])[0] == pytest.approx(0.2)
    # treat all at 0.2: prevalence 0.4 - 0.6 * 0.25 = 0.25
    assert a.treat_all_net_benefit(y, [0.2])[0] == pytest.approx(0.25)
    assert len(a.DC_THRESHOLDS) == 41 and a.DC_THRESHOLDS[0] == 0.10 and a.DC_THRESHOLDS[-1] == 0.50


def test_rq1d_class_metrics_toy_confusion():
    true = np.array([2, 2, 2, 1, 1, 1, 1, 0, 0, 1])
    pred = np.array([2, 1, 1, 1, 1, 2, 1, 0, 1, 1])
    conf = np.zeros((3, 3))
    np.add.at(conf, (true, pred), 1)
    m = a.class_metrics_from_conf(conf)
    assert m["balanced_accuracy"] == pytest.approx(balanced_accuracy_score(true, pred))
    assert m["macro_f1"] == pytest.approx(f1_score(true, pred, average="macro", labels=[0, 1, 2], zero_division=0))
    assert m["rise_sensitivity"] == pytest.approx(1 / 3)
    assert m["rise_ppv"] == pytest.approx(1 / 2)
    # always stable: rise sensitivity 0, PPV undefined, balanced accuracy 1/3
    stable = np.ones_like(true)
    c2 = np.zeros((3, 3))
    np.add.at(c2, (true, stable), 1)
    m2 = a.class_metrics_from_conf(c2)
    assert m2["balanced_accuracy"] == pytest.approx(1 / 3) and m2["rise_sensitivity"] == 0.0
    assert np.isnan(m2["rise_ppv"])
    assert a.classify_delta(np.array([0.3, -0.3, 0.29, 0.0]), 0.30).tolist() == [2, 0, 1, 1]


def test_p4_restriction_and_counts():
    n = 10
    dev = pd.DataFrame({"pair_id": [f"p{i}" for i in range(n)], "antibiotics": 0.0, "future_antibiotics": 0.0,
                        "immunosuppressants": 0.0, "future_immunosuppressants": 0.0})
    dev.loc[:2, "future_antibiotics"] = 1.0
    dev.loc[2:3, "future_immunosuppressants"] = 1.0
    dev["medication_changed_between_index_and_future"] = (dev.antibiotics != dev.future_antibiotics) | (
        dev.immunosuppressants != dev.future_immunosuppressants)
    changed, unchanged, br = a.medication_change_split(dev, {"changed": 4, "unchanged": 6})
    assert br["both_changed"] == 1 and br["antibiotics_changed"] == 3 and br["immunosuppressants_changed"] == 2
    with pytest.raises(ValueError, match="P-4 counts"):
        a.medication_change_split(dev, {"changed": 57, "unchanged": 229})
    oof = a.OOFSet(make_oof(n_part=5, per=2), "t")
    keep = set(oof.pair_ids[:7])
    sub = oof.restrict(keep, "sub")
    assert len(sub.pair_ids) == 7 and set(sub.pair_ids) == keep
    # same predictions (no refit)
    full = oof.models["CAND"].set_index("pair_id").loc[sorted(keep), "prediction"].to_numpy()
    assert np.allclose(sub.models["CAND"]["prediction"].to_numpy(), full)


def test_final_model_band_and_tiebreak():
    models = {n: 0.3 for n in ["B0", "Persistence", "LAD_AR1", "OLS_AR1", "LAD_AR1_horizon", "OLS_AR1_horizon"]}
    base = {"B0": 0.6, "Persistence": 0.40, "LAD_AR1": 0.2500, "OLS_AR1": 0.30, "LAD_AR1_horizon": 0.2515,
            "OLS_AR1_horizon": 0.30}
    arms = {f"{x}__nested": 0.26 for x in r.ARMS}
    arms["M3__nested"] = 0.2490  # lowest
    arms["M2__nested"] = 0.2495
    cands = [{"name": k, "oof_mae": v, "n_features": None} for k, v in base.items()]
    cands += [{"name": x, "oof_mae": arms[f"{x}__nested"], "n_features": {"M2": 300, "M3": 50}.get(x)} for x in r.ARMS]
    sel = r.select_final_model(cands)
    # band = [0.2490, 0.2510]: M3, M2, LAD_AR1 (0.2500); LAD_AR1_horizon 0.2515 is outside -> simplest = LAD_AR1
    assert sel["selected"] == "LAD_AR1"
    assert sorted(sel["band"]) == ["LAD_AR1", "M2", "M3"]
    # M2 vs M3 tie when both are the simplest in the band: fewer features wins
    cands2 = [c for c in cands if c["name"] not in ("LAD_AR1",)]
    assert r.select_final_model(cands2)["selected"] == "M3"
    assert a.model_id_of("M3") == "M3__nested" and a.model_id_of("LAD_AR1") == "LAD_AR1"


def test_final_model_record_arm_reports_per_fold_choices():
    names = list(r.BASELINES) + [f"{x}__nested" for x in r.ARMS]
    rng = np.random.default_rng(3)
    df = make_oof(models={n: float(rng.uniform(0.2, 0.6)) for n in names})
    oof = a.OOFSet(df, "t")
    log = {"records": [{"arm": x, "outer_fold": k, "population": "ibd", "chosen_family": "ElasticNet",
                        "middle_mae": {}, "best_params": {"ElasticNet": {"alpha": 0.1}}, "n_features": 10 + k}
                       for x in r.ARMS for k in range(3)]}
    rec = a.final_model_record(oof, oof.resampler(a.BootCache(B=100)), log, "ibd")
    assert rec["model_id"] in names and rec["selection_population"] == "ibd"
    assert len(rec["bootstrap_ci_95"]) == 2 and rec["oof_mae"] > 0
    if rec["arm"] != "baseline":
        assert len(rec["per_fold_family_choice"]) == 3


def test_deterministic_metrics():
    oof = a.OOFSet(make_oof(), "t")
    t1 = a.metrics_table(oof, oof.resampler(a.BootCache(B=200)), "s", "ibd")
    t2 = a.metrics_table(oof, oof.resampler(a.BootCache(B=200)), "s", "ibd")
    pd.testing.assert_frame_equal(t1, t2)
    assert {"mae_ci_low", "logit_cal_slope", "ols_cal_slope", "agree_3class"} <= set(t1.columns)


def test_calibration_helpers():
    x = np.linspace(0, 1, 50)
    y = (x > 0.5).astype(int)
    s, i = a.logistic_calibration(x, y)
    assert s > 0
    assert all(np.isnan(v) for v in a.logistic_calibration(np.ones(5), np.array([0, 1, 0, 1, 0])))
    b, c = a.ols_calibration(2 * x + 1, x)
    assert b == pytest.approx(2.0) and c == pytest.approx(1.0)


def test_mde_formula():
    boots = {("c1", False): np.array([0.0, 1.0, 2.0, 3.0])}
    df = pd.DataFrame([{"tier": "confirmatory", "weighted_1_over_mp": False, "claim_family": "f",
                        "contrast": "c1", "delta_mae": 0.05}])
    row = a.mde_rows(boots, df, "ibd", "primary_ibd")[0]
    sd = np.std([0, 1, 2, 3], ddof=1)
    assert row["mde_test"] == pytest.approx((1.959964 + 0.841621) * sd * np.sqrt(56 / 13), rel=1e-5)


def test_informative_testing_toy():
    rows = []
    for p in range(6):
        for v in range(8):
            has_fc = (v % (p + 1) == 0)
            rows.append({"participant_id": f"p{p}", "has_mgx_sample": True, "fc_value": 10.0 * (p + 1) if has_fc else np.nan,
                         "fc_log10": np.log10(10.0 * (p + 1) + 1) if has_fc else np.nan,
                         "event_date": f"2020-01-{v + 1:02d}"})
    res = a.informative_testing(pd.DataFrame(rows))
    assert res["n_participants"] == 6
    assert res["spearman_mean_log10fc_vs_share"]["rho"] < 0  # higher mean FC <-> fewer tests in this toy
    assert res["share_tested_by_follow_up_half"] is not None


def test_montreal_and_horizon_groups():
    assert a.montreal_group("L1") == "ileal_only" and a.montreal_group("L1+L4") == "ileal_only"
    assert a.montreal_group("L3+L4") == "colonic_involving" and a.montreal_group("L2") == "colonic_involving"
    assert a.montreal_group(np.nan) == "missing"
    with pytest.raises(ValueError):
        a.montreal_group("L9")
    assert [a.horizon_group(d) for d in (35, 36, 70, 71)] == ["h_le_35", "h_36_70", "h_36_70", "h_gt_70"]
    assert a.age_group(17.9) == "age_lt_18" and a.age_group(18) == "age_ge_18"
