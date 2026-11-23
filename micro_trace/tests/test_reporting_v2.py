"""Tests for the manuscript table/figure builder (T-7.1).

All inputs are tiny synthetic files written into ``tmp_path`` with the same layout as
``micro_trace/reports``; no real data and no test-partition rows are read.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest

from micro_trace.reporting import build_manuscript_assets as bma

SP = "k__Bacteria|p__Firmicutes|g__Ruminococcus|s__Ruminococcus_bicirculans"
SP2 = "k__Bacteria|p__Bacteroidetes|g__Alistipes|s__Alistipes_putredinis"
PW = "PWY-0001: synthetic pathway"
GD = "guild_synthetic_log"


def _w(root: Path, rel: str, obj) -> None:
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(obj, pd.DataFrame):
        obj.to_csv(p, index=False)
    else:
        p.write_text(json.dumps(obj, indent=1, sort_keys=True), encoding="utf-8")


def _ci(v, lo, hi):
    return {"value": v, "ci_low": lo, "ci_high": hi}


def _system(label, cov):
    return {
        "label": label,
        "n_pairs": 20,
        "n_participants": 5,
        "coverage_visit_level": _ci(cov, cov - 0.05, cov + 0.04),
        "coverage_participant_weighted": _ci(cov - 0.01, cov - 0.06, cov + 0.03),
        "participant_coverage_distribution": {"median": 1.0, "median_ci_low": 0.9, "median_ci_high": 1.0},
        "median_width_log10": 1.6,
        "median_width_ug_per_g": 456.0,
        "share_spanning_50_and_250": {"visit": _ci(0.61, 0.5, 0.7), "participant_weighted": _ci(0.57, 0.48, 0.66)},
        "width_log10": {"visit": _ci(1.7, 1.6, 1.8), "participant_weighted": _ci(1.71, 1.6, 1.8)},
        "width_ug_per_g": {"visit": _ci(900.0, 800.0, 1000.0), "participant_weighted": _ci(910.0, 810.0, 1010.0)},
    }


GATE = {"spearman": -0.0894, "spearman_pooled_floor_sigma": -0.088, "status": "dropped_by_gate", "threshold": 0.2,
        "u2_kept": False, "u3_kept": False}


def _calib(offset):
    return [{"bin": i, "n": 10, "mean_predicted": 0.1 * i + 0.05, "observed_rate": min(1.0, 0.1 * i + offset),
             "min_predicted": 0.1 * i, "max_predicted": 0.1 * i + 0.1} for i in range(4)]


def _rq3b_block(brier):
    out = {}
    for strat in ("overall", "index_fc_lt_250"):
        out[strat] = {"brier": _ci(brier, brier - 0.02, brier + 0.02), "brier_constant_prevalence": 0.137,
                      "brier_participant_weighted": _ci(brier + 0.001, brier - 0.02, brier + 0.02),
                      "calibration_curve_10_equal_count_bins": _calib(0.02), "ci_reported": True,
                      "n_events": 12, "n_pairs": 30, "n_participants": 6}
    return out


def _c2_row(family, feature, beta, fdr, label=None):
    return {"population": "ibd", "family": family, "feature": feature, "beta_within": beta,
            "ci_low": beta - 0.04, "ci_high": beta + 0.04, "p_within": fdr / 50, "fdr_bh": fdr, "pathway_label": label}


def write_inputs(root: Path, *, replication_fitted: bool = False) -> None:
    # ---- C1 cohort / flow -------------------------------------------------------------------
    def demo(n, pairs, diag, age, sex, site):
        return {"n_participants": n, "n_pairs": pairs, "by_diagnosis": diag,
                "pairs_by_diagnosis": {k: v * 5 for k, v in diag.items()},
                "by_age_group": age, "by_sex": sex, "by_site": site}
    flow = {
        "demographics": {
            "dev": {
                "ibd": demo(56, 286, {"CD": 34, "UC": 22}, {"<18": 26, ">=18": 30, "missing": 0},
                            {"female": 31, "male": 25, "missing": 0}, {"A": 40, "B": 16}),
                "all": demo(75, 371, {"CD": 34, "UC": 22, "nonIBD": 19}, {"<18": 36, ">=18": 39, "missing": 0},
                            {"female": 39, "male": 36, "missing": 0}, {"A": 50, "B": 25}),
            },
            "test": {
                "ibd": demo(13, 55, {"CD": 8, "UC": 5}, {"<18": 5, ">=18": 5, "missing": 3},
                            {"female": 4, "male": 9, "missing": 0}, {"A": 9, "B": 4}),
                "all": demo(18, 74, {"CD": 8, "UC": 5, "nonIBD": 5}, {"<18": 8, ">=18": 7, "missing": 3},
                            {"female": 7, "male": 11, "missing": 0}, {"A": 12, "B": 6}),
            },
        },
        "fc_dev": {"ibd": {"index_fc_median_ug_g": 149.19, "index_fc_iqr_ug_g": [23.2, 235.9], "n_pairs": 286},
                   "all": {"index_fc_median_ug_g": 76.92, "index_fc_iqr_ug_g": [18.2, 221.2], "n_pairs": 371}},
        "horizon_days_dev": {"ibd": {"median": 54.0, "iqr": [16.0, 69.0]}, "all": {"median": 56.0, "iqr": [21.0, 70.0]}},
        "flow": {"metadata_participants": 131, "participants_with_any_fc_event": 98,
                 "participants_with_0d_mgx_fc_visit": 95, "participants_with_consecutive_pair": 93,
                 "dev_participants": 75, "test_participants": 18, "pairs_dev": 371, "pairs_test": 74,
                 "pairs_total": 445, "ibd_dev_participants": 56, "ibd_dev_pairs": 286,
                 "ibd_test_participants": 13, "ibd_test_pairs": 55},
    }
    _w(root, "c1/cohort_demographics_and_flow.json", flow)

    # ---- C1 v2 analysis -----------------------------------------------------------------------
    _w(root, "c1_v2/final_model.json", {"model_id": "LAD_AR1_horizon", "oof_mae": 0.25,
                                        "bootstrap_ci_95": [0.21, 0.30], "selected_by_tiebreak": False})
    mae = {"B0": (0.50, "baseline"), "Persistence": (0.30, "baseline"), "LAD_AR1": (0.26, "baseline"),
           "LAD_AR1_horizon": (0.25, "baseline"), "M1__nested": (0.27, "nested"), "M2__nested": (0.26, "nested")}
    rows = []
    for mid, (v, sel) in mae.items():
        arm = "baseline" if sel == "baseline" else mid.split("__")[0]
        fam = mid if sel == "baseline" else "QuantileRegressor(0.5)"
        rows.append({"source": "primary", "population": "ibd", "model_id": mid, "arm": arm, "family": fam,
                     "selection": sel, "n_pairs": 286, "n_participants": 56, "mae": v,
                     "mae_ci_low": v - 0.04, "mae_ci_high": v + 0.04})
    rows.append({"source": "primary", "population": "ibd", "model_id": "M1__HGB-L1", "arm": "M1", "family": "HGB-L1",
                 "selection": "fixed", "n_pairs": 286, "n_participants": 56, "mae": 0.9, "mae_ci_low": 0.8, "mae_ci_high": 1.0})
    _w(root, "c1_v2/analysis/c1_metrics.csv", pd.DataFrame(rows))

    def con(set_, contrast, ref, cand, delta, p, holm, win, tier="confirmatory", weighted=False):
        return {"set": set_, "population": "ibd", "tier": tier, "claim_family": "x", "contrast": contrast,
                "reference": ref, "candidate": cand, "weighted_1_over_mp": weighted, "n_pairs": 286,
                "n_participants": 56, "delta_mae": delta, "ci_low": delta - 0.02, "ci_high": delta + 0.02,
                "p": p, "p_holm": holm, "win": win}
    cons = [con("primary_ibd", "M2 vs M1", "M1__nested", "M2__nested", 0.01, 0.07, 0.30, False),
            con("primary_ibd", "M1 vs LAD_AR1", "LAD_AR1", "M1__nested", -0.01, 0.002, 0.008, False),
            con("primary_ibd", "M1 vs LAD_AR1_horizon", "LAD_AR1_horizon", "M1__nested", -0.02, 0.002, 0.008, False),
            con("primary_ibd", "M2 vs M1", "M1__nested", "M2__nested", 0.5, 0.5, 0.5, True, weighted=True),
            con("primary_ibd", "M1 vs Persistence", "Persistence", "M1__nested", 0.03, None, None, None, tier="secondary"),
            con("lloq", "M2 vs M1", "M1__nested", "M2__nested", 0.011, 0.05, 0.2, False),
            con("p4_229", "M2 vs M1", "M1__nested", "M2__nested", 0.012, 0.06, 0.25, False),
            con("all", "M2 vs M1", "M1__nested", "M2__nested", -0.0016, 0.1, 0.21, False)]
    _w(root, "c1_v2/analysis/c1_contrasts.csv", pd.DataFrame(cons))

    def m_ci(a, c):
        return {"auroc": a, "auroc_ci_low": a - 0.08, "auroc_ci_high": a + 0.07, "brier": c, "brier_ci_low": c - 0.03,
                "brier_ci_high": c + 0.03, "events": 20, "n_pairs": 100, "n_participants": 40, "ci_allowed": True}
    rq1b = {"ibd": {"overall": {"events": 58, "n_pairs": 286, "n_participants": 56, "models": {
        "Persistence": m_ci(0.80, 0.127), "LAD_AR1": m_ci(0.81, 0.125), "LAD_AR1_horizon": m_ci(0.82, 0.124),
        "M1__nested": m_ci(0.8086, 0.1274)}},
        "index_fc_lt_250": {"events": 23, "n_pairs": 225, "n_participants": 50, "models": {
            "Persistence": m_ci(0.70, 0.07), "LAD_AR1": m_ci(0.71, 0.07), "LAD_AR1_horizon": m_ci(0.72, 0.07),
            "M1__nested": m_ci(0.73, 0.07)}}}}
    _w(root, "c1_v2/analysis/c1_rq1b.json", rq1b)
    d_rows = []
    for stratum in ("overall", "index_fc_lt_250"):
        for thr in (0.3, 0.18):
            for mid in ("Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1__nested", "M2__nested"):
                d_rows.append({"population": "ibd", "stratum": stratum, "threshold": thr, "model_id": mid,
                               "n_pairs": 286, "n_participants": 56, "n_true_rise": 32, "n_pred_rise": 5,
                               "ci_allowed": True, "balanced_accuracy": 0.351, "balanced_accuracy_ci_low": 0.33,
                               "balanced_accuracy_ci_high": 0.38, "rise_sensitivity": 0.0625,
                               "rise_sensitivity_ci_low": 0.0, "rise_sensitivity_ci_high": 0.15})
    _w(root, "c1_v2/analysis/c1_rq1d.csv", pd.DataFrame(d_rows))
    _w(root, "c1_v2/analysis/c1_mde.csv", pd.DataFrame([
        {"set": "primary_ibd", "population": "ibd", "claim_family": "microbiome", "contrast": "M2 vs M1",
         "delta_mae_dev": 0.01, "sd_bootstrap_delta_mae": 0.006, "z_sum": 2.8, "g_dev": 56, "g_test": 13,
         "mde_test": 0.0379}]))

    # ---- test (post hoc) ----------------------------------------------------------------------
    def tm(v):
        return {"mae": v, "mae_ci": _ci(v, v - 0.07, v + 0.07), "mae_participant_weighted_ci": _ci(v - 0.01, v - 0.08, v + 0.06),
                "mae_weighted_1_over_mp": v - 0.01, "n_pairs": 55, "n_participants": 13, "r2": 0.6, "rmse": 0.3,
                "median_ae_ugg": 23.7, "ci_reported": True}
    blk = {"models": {m: tm(v) for m, v in (("Persistence", 0.1950), ("LAD_AR1", 0.1900), ("LAD_AR1_horizon", 0.1912),
                                             ("M1", 0.1943), ("M2", 0.1916))},
           "n_test_pairs": 55, "n_test_participants": 13}
    blk2 = json.loads(json.dumps(blk))
    blk2["n_test_pairs"], blk2["n_test_participants"] = 74, 18
    _w(root, "test_v2/post_hoc/test_metrics.json",
       {"blocks": {"primary_ibd": blk, "sensitivity_all": blk2}, "post_hoc": True, "manifest_sha256": "abc"})

    def tcon(block, contrast, td, dd, same):
        return {"block": block, "contrast": contrast, "candidate": "x", "reference": "y",
                "claim_family": "confirmatory_clinical", "weighted_1_over_mp": False, "n_participants": 13,
                "n_pairs": 55, "test_delta_mae": td, "dev_delta_mae": dd, "ci_low": td - 0.01, "ci_high": td + 0.01,
                "p_unadjusted_descriptive": 0.141, "same_sign_as_dev": same, "replication_note": "n", "post_hoc": True}
    _w(root, "test_v2/post_hoc/test_contrasts.csv", pd.DataFrame([
        tcon("primary_ibd", "M2 vs M1", -0.0027, 0.01, False), tcon("primary_ibd", "M1 vs LAD_AR1", 0.0038, -0.0133, False),
        {**tcon("primary_ibd", "M2 vs M1", 9.9, 9.9, True), "weighted_1_over_mp": True},
        tcon("sensitivity_all", "M2 vs M1", -0.0009, -0.0016, True)]))
    t_rq = {"brier": _ci(0.047, 0.0, 0.0), "brier_constant_prevalence": 0.0586, "brier_participant_weighted": _ci(0.064, 0.0, 0.0),
            "auroc": None, "ci_reported": False, "n_events": 3, "n_pairs": 48, "n_participants": 11, "note": "<10 rule"}
    _w(root, "test_v2/post_hoc/test_rq1b.json", {"blocks": {
        "primary_ibd": {"LAD_AR1_horizon": {"fc_ge_250": {"index_fc_lt_250": t_rq, "overall": t_rq}}},
        "sensitivity_all": {"LAD_AR1_horizon": {"fc_ge_250": {"index_fc_lt_250": t_rq, "overall": t_rq}}}},
        "post_hoc": True})
    sub = lambda name, cov: {"subgroup": name, "system": "U0", "model": "final", "label": "primary", "n_pairs": 20,
                             "n_participants": 5, "ci_reported": True, "coverage_visit": cov, "coverage_pw": cov,
                             "coverage_pw_ci_low": cov - 0.05, "coverage_pw_ci_high": 1.0, "mean_width_log10_pw": 1.8,
                             "mean_width_ug_pw": 1093.0, "mae_pw": 0.18, "note": "", "population": "primary_ibd"}
    tc3 = {"conformal_method": "U0", "frozen": {"spearman_gate": GATE},
           "subgroups": [sub("overall", 0.9654), sub("diagnosis=CD", 0.95), sub("diagnosis=UC", 0.97),
                         sub("index_fc_stratum=<50", 0.99), sub("age_group=<18", 0.5)],
           "systems": {"U0|final": _system("primary", 0.9636), "U0|Persistence": _system("reference", 0.9818)}}
    _w(root, "test_v2/post_hoc/test_c3.json", {"blocks": {"primary_ibd": tc3, "sensitivity_all": tc3}, "post_hoc": True})
    fitted = replication_fitted
    feats = [{"family": "species", "feature": SP, "beta_dev": -0.0863, "fdr_dev": 0.0355, "dev_hit": True,
              "beta_test": -0.0612 if fitted else None, "se_test": 0.03 if fitted else None,
              "status_test": "estimate_only" if fitted else "insufficient_data"},
             {"family": "pathway", "feature": PW, "beta_dev": 0.07, "fdr_dev": 0.06, "dev_hit": False,
              "beta_test": None, "se_test": None, "status_test": "insufficient_data"}]
    n_fit = 1 if fitted else 0
    _w(root, bma.T_C2, {
        "dev_hits": [{"family": "species", "feature": SP, "beta_dev": -0.0863, "beta_test": -0.0612 if fitted else None,
                      "sign_concordant": True if fitted else None, "status_test": "estimate_only" if fitted else "insufficient_data"}],
        "dev_hits_sign_concordance": {"n_hits": 1, "n_testable": n_fit, "n_concordant": n_fit},
        "families": {"species": {"n_dev_tested": 2, "n_test_fitted": n_fit, "n_test_not_fitted": 2 - n_fit,
                                  "pearson_r_beta_within": 0.4321 if fitted else None,
                                  "spearman_r_beta_within": 0.2468 if fitted else None,
                                  "sign_concordance_all_features": 0.5 if fitted else None},
                     "pathway": {"n_dev_tested": 1, "n_test_fitted": 0, "n_test_not_fitted": 1,
                                 "pearson_r_beta_within": None, "spearman_r_beta_within": None,
                                 "sign_concordance_all_features": None}},
        "features": feats, "n_test_participants": 13, "n_test_visits": 62, "post_hoc": True,
        "scope": "primary_ibd only; one-shot directional replication; no test-set FDR (N = 13)"})
    _w(root, "test_v2/post_hoc/test_run_log.json", {"completed": True, "post_hoc": True,
                                                      "git_commit": "c8fa81c9b78f1365e7dd09b1af75feb10624ea05"})
    _w(root, "freeze_manifest_post_hoc.json", {"git_commit": "c8fa81c9b78f1365e7dd09b1af75feb10624ea05",
                                                "manifest_sha256": "abc", "artifact_root": "reports/freeze_post_hoc"})

    # ---- C2 ----------------------------------------------------------------------------------
    allrows = [_c2_row("species", SP, -0.0863, 0.0355), _c2_row("species", SP2, 0.01, 0.50),
               _c2_row("pathway", PW, 0.07, 0.0624, "bacterial"), _c2_row("guild", GD, 0.013, 0.96)]
    _w(root, "c2_v2/c2_lme_all.csv", pd.DataFrame(allrows))
    _w(root, "c2_v2/c2_summary.json", {"families": {
        "species": {"n_tested": 2, "hits_fdr_0.05": 1, "hits_fdr_0.10": 1},
        "pathway": {"n_tested": 1, "hits_fdr_0.05": 0, "hits_fdr_0.10": 1},
        "guild": {"n_tested": 1, "hits_fdr_0.05": 0, "hits_fdr_0.10": 0}}})
    _w(root, "c2_v2/robustness/c2_lme_lloq.csv", pd.DataFrame([_c2_row("species", SP, -0.0833, 0.0311),
                                                              _c2_row("species", SP2, 0.01, 0.4)]))
    r75 = [_c2_row("species", SP, -0.071, 0.058), _c2_row("species", SP2, 0.01, 0.4)]
    for r in r75:
        r["population"] = "all"
    _w(root, "c2_v2/robustness/c2_lme_all75.csv", pd.DataFrame(r75))
    _w(root, "c2_v2/robustness/c2_halfsample_frequency.csv", pd.DataFrame([
        {"family": "species", "feature": SP, "n_retained": 100, "n_converged": 100, "n_selected": 1, "frequency": 0.01},
        {"family": "species", "feature": SP2, "n_retained": 100, "n_converged": 100, "n_selected": 2, "frequency": 0.02}]))
    _w(root, "c2_v2/robustness/c2_robustness_summary.json", {"labels": [{
        "family": "species", "feature": SP, "label": "method_sensitive", "failing_checks": "pc_1e-5;log10;loo",
        "loo_min_abs_beta": 0.0752, "loo_max_fdr": 0.1465, "loo_n_supported": 46, "loo_n_drops": 56,
        "beta_within": -0.0863, "fdr_bh": 0.0355}]})
    _w(root, "c2_v2/robustness/c2_loo_primary_hits.csv", pd.DataFrame([
        {"dropped_participant": f"P{i}", "family": "species", "feature": SP, "beta_within": -0.08 - 0.001 * i,
         "p_within": 0.001, "fdr_bh": 0.02 if i % 5 else 0.14} for i in range(8)]))
    _w(root, "c2_v2/rq2b/c2_rq2b_summary.json", {"alpha": 0.05, "n_rq2a_pathway_hits": 0, "n_rq2a_pathways_tested": 1,
                                                  "status": "not_run_no_qualifying_pathways"})
    fam = lambda a, b, c: {"hits_fdr_0.05": a, "hits_fdr_0.10": b, "n_features": c}
    _w(root, "c2_v2/rq2c/c2_rq2c_summary.json", {
        "main": {"species": fam(0, 0, 119), "pathway": fam(0, 0, 361), "guild": fam(0, 0, 7)},
        "interaction": {"species": fam(2, 3, 119), "pathway": fam(0, 0, 361), "guild": fam(0, 0, 7)},
        "cross_subtype": {"B": 2000, "p_perm": 0.3033, "r_obs": -0.2064, "n_features": 487},
        "status": "exploratory"})

    # ---- C3 ----------------------------------------------------------------------------------
    rq3c = {"status": "dropped_by_gate", "aurc_final": {"value": 0.1398, "ci": [0.096, 0.193]},
            "aurc_persistence": {"value": 0.1440, "ci": [0.0986, 0.1996]},
            "aurc_persistence_minus_final": {"value": 0.0042, "ci": [-0.0003, 0.0094]},
            "acceptance_range_observed": [0.458, 1.0]}
    pop = {"n_pairs": 286, "n_participants": 56, "reported_method": "U0", "spearman_gate": GATE,
           "u2_status": "dropped_by_gate", "u3_status": "dropped_by_gate", "rq3c": rq3c,
           "systems": {"U0|final": _system("primary", 0.9164), "U0|Persistence": _system("reference", 0.9191),
                       "U2|final": _system("dropped", 0.89), "U1|final": _system("x", 0.9)}}
    _w(root, "c3_v2/c3_metrics.json", {"ibd": pop, "all": pop})
    sg = []
    for popn in ("ibd", "all"):
        for s in ("overall", "diagnosis=CD", "diagnosis=UC", "index_fc_stratum=<50", "index_fc_stratum=50_to_<250",
                  "index_fc_stratum=>=250", "age_group=<18"):
            for sysn in ("U0", "U2"):
                sg.append({"population": popn, "system": sysn, "model": "final", "label": "primary", "subgroup": s,
                           "note": None, "n_pairs": 30, "n_participants": 8, "ci_reported": True, "coverage_visit": 0.94,
                           "coverage_pw": 0.927, "coverage_pw_ci_low": 0.878, "coverage_pw_ci_high": 0.966,
                           "mean_width_log10_pw": 1.85, "mean_width_ug_pw": 1108.2, "mae_pw": 0.266})
    _w(root, "c3_v2/c3_subgroup_audit.csv", pd.DataFrame(sg))
    rc = [{"population": "ibd", "u3_status": "dropped_by_gate", "group": "overall", "target_acceptance": t,
           "n_pairs": 286, "n_participants": 56, "n_accepted": int(286 * o), "observed_acceptance": o,
           "observed_acceptance_pw": o, "abstention_rate": 1 - o, "abstention_rate_pw": 1 - o,
           "mae_final": 0.25 + 0.01 * (1 - o), "mae_persistence": 0.26 + 0.01 * (1 - o),
           "mae_final_ci_low": 0.2, "mae_final_ci_high": 0.3, "mae_persistence_ci_low": 0.21,
           "mae_persistence_ci_high": 0.31} for t, o in ((1.0, 1.0), (0.8, 0.85), (0.6, 0.56))]
    rc += [dict(rc[0], population="all")]
    _w(root, "c3_v2/c3_risk_coverage.csv", pd.DataFrame(rc))
    _w(root, "c3_v2/c3_rq3b.json", {"ibd": {"LAD_AR1_horizon": _rq3b_block(0.108), "Persistence": _rq3b_block(0.103)},
                                    "all": {"LAD_AR1_horizon": _rq3b_block(0.108), "Persistence": _rq3b_block(0.103)}})


@pytest.fixture()
def reports(tmp_path):
    root = tmp_path / "reports"
    write_inputs(root)
    return root


def _build(reports, out):
    return bma.build_all(reports_dir=reports, out_dir=out)


def _read_csv(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def test_all_assets_are_written(reports, tmp_path):
    out = tmp_path / "ms"
    _build(reports, out)
    for t in ("table1", "table2", "table3", "table4"):
        assert (out / "tables" / f"{t}.csv").is_file()
        assert (out / "tables" / f"{t}.md").is_file()
    for f in ("fig1", "fig2", "fig3", "fig4"):
        assert (out / "figures" / f"{f}.png").is_file()
        assert (out / "figures" / f"{f}.pdf").is_file()
    assert (out / "assets_provenance.json").is_file()


def test_figures_are_300_dpi(reports, tmp_path):
    from PIL import Image
    out = tmp_path / "ms"
    _build(reports, out)
    with Image.open(out / "figures" / "fig2.png") as im:
        assert round(im.info["dpi"][0]) == 300


def test_values_come_from_inputs(reports, tmp_path):
    out1 = tmp_path / "a"
    _build(reports, out1)
    t2 = (out1 / "tables" / "table2.csv").read_text(encoding="utf-8")
    assert "0.5000" in t2  # B0 MAE from the synthetic metrics file
    assert "0.0379" in t2  # MDE
    t4 = (out1 / "tables" / "table4.csv").read_text(encoding="utf-8")
    assert "-0.0894" in t4  # Spearman gate value
    # change inputs -> tables change
    m = pd.read_csv(reports / "c1_v2/analysis/c1_metrics.csv")
    m.loc[m.model_id == "B0", "mae"] = 0.4321
    m.to_csv(reports / "c1_v2/analysis/c1_metrics.csv", index=False)
    f = json.loads((reports / "c1/cohort_demographics_and_flow.json").read_text())
    f["demographics"]["dev"]["ibd"]["n_participants"] = 57
    (reports / "c1/cohort_demographics_and_flow.json").write_text(json.dumps(f))
    g = json.loads((reports / "c3_v2/c3_metrics.json").read_text())
    g["ibd"]["spearman_gate"]["spearman"] = -0.1234
    (reports / "c3_v2/c3_metrics.json").write_text(json.dumps(g))
    out2 = tmp_path / "b"
    _build(reports, out2)
    t2b = (out2 / "tables" / "table2.csv").read_text(encoding="utf-8")
    assert "0.4321" in t2b and "0.5000" not in t2b
    assert "57" in (out2 / "tables" / "table1.csv").read_text(encoding="utf-8")
    assert "-0.1234" in (out2 / "tables" / "table4.csv").read_text(encoding="utf-8")


@pytest.mark.parametrize("rel", [
    "c1/cohort_demographics_and_flow.json", "c1_v2/analysis/c1_contrasts.csv", "c2_v2/c2_lme_all.csv",
    "c2_v2/robustness/c2_robustness_summary.json", "c3_v2/c3_rq3b.json", "test_v2/post_hoc/test_c3.json",
    bma.T_C2, "freeze_manifest_post_hoc.json"])
def test_missing_input_raises(reports, tmp_path, rel):
    (reports / rel).unlink()
    with pytest.raises(bma.MissingInputError):
        _build(reports, tmp_path / "ms")


def test_non_post_hoc_test_run_is_rejected(reports, tmp_path):
    p = reports / "test_v2/post_hoc/test_run_log.json"
    d = json.loads(p.read_text())
    d["post_hoc"] = False
    p.write_text(json.dumps(d))
    with pytest.raises(bma.InputContractError):
        _build(reports, tmp_path / "ms")


def test_contrast_sign_convention_mismatch_raises(reports, tmp_path):
    c = pd.read_csv(reports / "c1_v2/analysis/c1_contrasts.csv")
    idx = (c.set == "primary_ibd") & (c.contrast == "M2 vs M1") & (~c.weighted_1_over_mp)
    c.loc[idx, "delta_mae"] = -0.01
    c.to_csv(reports / "c1_v2/analysis/c1_contrasts.csv", index=False)
    with pytest.raises(bma.InputContractError):
        _build(reports, tmp_path / "ms")


def test_c2_replication_pending_shows_status_and_no_number(reports, tmp_path):
    out = tmp_path / "ms"
    _build(reports, out)
    df = _read_csv(out / "tables" / "table3.csv")
    rep = df[df.section.str.contains("replication", case=False)]
    assert len(rep) >= 1
    blob = " ".join(rep.astype(str).values.ravel())
    assert "pending" in blob.lower()
    assert "insufficient_data" in blob
    assert "-0.0612" not in blob and "0.0612" not in blob
    # the number never appears elsewhere in the table either
    assert "0.0612" not in (out / "tables" / "table3.csv").read_text(encoding="utf-8")
    assert "pending" in (out / "tables" / "table3.md").read_text(encoding="utf-8").lower()


def test_c2_replication_fitted_shows_estimate(tmp_path):
    root = tmp_path / "reports"
    write_inputs(root, replication_fitted=True)
    out = tmp_path / "ms"
    _build(root, out)
    text = (out / "tables" / "table3.csv").read_text(encoding="utf-8")
    assert "-0.0612" in text and "estimate_only" in text and "0.432" in text
    assert "run 3" in text and "beta only, no test inference" in text


def test_every_test_value_is_labelled_post_hoc(reports, tmp_path):
    out = tmp_path / "ms"
    _build(reports, out)
    n_test_rows = 0
    for t in ("table2", "table3", "table4"):
        df = _read_csv(out / "tables" / f"{t}.csv")
        assert "partition" in df.columns
        for _, r in df.iterrows():
            if r["partition"].lower().startswith("test"):
                n_test_rows += 1
                assert "post hoc" in r["partition"]
        md = (out / "tables" / f"{t}.md").read_text(encoding="utf-8")
        for line in md.splitlines():
            if line.startswith("###") and "test" in line.lower():
                assert "post hoc" in line.lower()
        assert "post hoc" in md.lower()
    assert n_test_rows > 0
    t1 = _read_csv(out / "tables" / "table1.csv")
    for c in t1.columns:
        if "test" in c:
            assert "post_hoc" in c
    t4 = _read_csv(out / "tables" / "table4.csv")
    # age_group strata are not part of Table 4 (diagnosis and index-FC strata only)
    assert not t4.apply(lambda r: "age_group" in " ".join(r.astype(str)), axis=1).any()


def test_u2_u3_dropped_with_spearman(reports, tmp_path):
    out = tmp_path / "ms"
    _build(reports, out)
    t4 = _read_csv(out / "tables" / "table4.csv")
    blob = " ".join(t4.astype(str).values.ravel())
    assert "dropped_by_gate" in blob and "U3" in blob and "U2" in blob and "-0.0894" in blob


def test_provenance_lists_sources_with_correct_sha(reports, tmp_path):
    out = tmp_path / "ms"
    _build(reports, out)
    prov = json.loads((out / "assets_provenance.json").read_text(encoding="utf-8"))
    assets = prov["assets"]
    for k in ("table1", "table2", "table3", "table4", "fig1", "fig2", "fig3", "fig4"):
        assert k in assets and assets[k]["sources"]
    seen = set()
    for a in assets.values():
        groups = list(a.get("sections", {}).values()) + [a]
        for g in groups:
            for s in g["sources"]:
                rel = s["path"]
                assert rel.startswith("reports/")
                p = reports / rel[len("reports/"):]
                assert hashlib.sha256(p.read_bytes()).hexdigest() == s["sha256"]
                seen.add(rel)
    assert "reports/c1/cohort_demographics_and_flow.json" in seen
    assert "reports/test_v2/post_hoc/test_c3.json" in seen
    assert "reports/freeze_manifest_post_hoc.json" in seen
    # no volatile fields
    assert "created" not in json.dumps(prov).lower()


def test_determinism(reports, tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _build(reports, a)
    _build(reports, b)
    for rel in sorted(p.relative_to(a) for p in a.rglob("*") if p.is_file()):
        assert (a / rel).read_bytes() == (b / rel).read_bytes(), rel


def test_cli_main_exit_code(reports, tmp_path):
    out = tmp_path / "ms"
    rc = bma.main(["--reports-dir", str(reports), "--out-dir", str(out)])
    assert rc == 0 and (out / "tables" / "table1.csv").is_file()


def test_table1_has_no_test_outcomes(reports, tmp_path):
    out = tmp_path / "ms"
    _build(reports, out)
    t1 = (out / "tables" / "table1.csv").read_text(encoding="utf-8").lower()
    assert "mae" not in t1 and "coverage" not in t1
    rows = list(csv.reader(t1.splitlines()))
    assert any("149.2" in c for r in rows for c in r)  # dev FC median


def test_flow_inconsistency_raises(reports, tmp_path):
    f = json.loads((reports / "c1/cohort_demographics_and_flow.json").read_text())
    f["flow"]["test_participants"] = 19
    (reports / "c1/cohort_demographics_and_flow.json").write_text(json.dumps(f))
    with pytest.raises(bma.InputContractError):
        _build(reports, tmp_path / "ms")


def test_cohort_facts_counts_and_floor():
    from micro_trace.reporting.cohort_facts import compute_cohort_facts
    store = pd.DataFrame({
        "participant_id": ["A", "A", "B", "C", "C"],
        "diagnosis": ["CD", "CD", "UC", "nonIBD", "nonIBD"],
        "fc_value": [10.0, 300.0, None, 15.0, 40.0],
    })
    audit = pd.DataFrame({"participant_id": ["A", "B", "C"], "partition": ["dev", "dev", "test"]})
    f = compute_cohort_facts(store, audit, pd.Index(["s1", "s2"]))
    assert f["participants"] == 3 and f["participants_by_diagnosis"] == {"CD": 1, "UC": 1, "nonIBD": 1}
    assert f["mgx_samples"] == 2 and f["test_participants_excluded"] == 1
    assert f["non_test"] == {"participants": 2, "participants_with_fc": 1, "fc_events": 2,
                             "fc_events_le_15_ug_g": 1, "fc_max_ug_g": 300.0}
