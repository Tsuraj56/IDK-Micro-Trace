"""T-2.6: causal trajectory transforms (Amendment 1 s.4.3; plan s.5.6 item 8).

Covers the visit store (`build_visit_trajectory_store`), the pure per-variable helper, and the
`M1_traj` / `M5` extraction (training-median imputation + explicit missingness indicators).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from micro_trace.c1.features import (
    C1FeaturePipeline,
    build_visit_trajectory_store,
    compute_causal_variable_trajectory,
    default_guilds_cfg,
    dynamic_trajectory_vars,
)
from test_arm_isolation import SCHEMA_CFG, make_data

GUILDS = default_guilds_cfg()
DYN = dynamic_trajectory_vars(GUILDS)
LOGRATIO_VARS = {"hbi", "sccai", "shannon_species"}
EIGHT = ["prev", "delta", "velocity", "roll_mean", "roll_std", "roll_min", "roll_max", "roll_slope"]


def _hand_example_store() -> pd.DataFrame:
    """One participant, irregular dates (days 0, 10, 30, 41) and gaps (FC missing at day 10,
    HBI missing at day 30)."""
    dates = pd.to_datetime(["2020-01-01", "2020-01-11", "2020-01-31", "2020-02-11"])
    fc = [9.0, np.nan, 99.0, 999.0]  # log10(fc + 1) = 1, NaN, 2, 3
    hbi = [4.0, 6.0, np.nan, 2.0]
    rows = [
        {
            "collection_event_id": f"C{k}", "participant_id": "P", "diagnosis": "CD", "visit_num": k + 1,
            "week_num": 0.0, "event_date": d, "fc_value": fc[k], "hbi": hbi[k],
            "clean_mgx_sample_id": f"S{k}", "data_type": "metagenomics",
        }
        for k, d in enumerate(dates)
    ]
    return build_visit_trajectory_store(pd.DataFrame(rows), {}, SCHEMA_CFG)


# ------------------------------------------------------------------ hand-computed example
def test_hand_computed_hbi_trajectory():
    s = _hand_example_store().set_index("collection_event_id")
    # visit 0: a single observation -> everything that needs two observations is NaN (never 0)
    assert s.loc["C0", "hbi_curr"] == 4.0 and s.loc["C0", "hbi_roll_mean"] == 4.0
    for suf in ("prev", "delta", "logratio", "velocity", "roll_std", "roll_slope"):
        assert np.isnan(s.loc["C0", f"hbi_{suf}"]), suf
    # visit 1 (day 10): last 6, prev 4 (10 days earlier)
    assert s.loc["C1", "hbi_prev"] == 4.0 and s.loc["C1", "hbi_delta"] == 2.0
    assert np.isclose(s.loc["C1", "hbi_velocity"], 2.0 / 10.0)
    assert np.isclose(s.loc["C1", "hbi_logratio"], np.log10(7.0 / 5.0))
    assert np.isclose(s.loc["C1", "hbi_roll_mean"], 5.0)
    assert np.isclose(s.loc["C1", "hbi_roll_std"], np.sqrt(2.0))
    assert s.loc["C1", "hbi_roll_min"] == 4.0 and s.loc["C1", "hbi_roll_max"] == 6.0
    assert np.isclose(s.loc["C1", "hbi_roll_slope"], 0.2)
    # visit 2 (day 30): HBI missing -> as-of state of the last observation (day 10), no delta=0
    # carry-forward and no silent value
    assert s.loc["C2", "hbi_curr"] == 6.0 and s.loc["C2", "hbi_delta"] == 2.0
    assert np.isclose(s.loc["C2", "hbi_velocity"], 0.2)
    # visit 3 (day 41): last 2, prev 6 observed 31 days earlier
    assert s.loc["C3", "hbi_prev"] == 6.0 and s.loc["C3", "hbi_delta"] == -4.0
    assert np.isclose(s.loc["C3", "hbi_velocity"], -4.0 / 31.0)
    assert np.isclose(s.loc["C3", "hbi_logratio"], np.log10(3.0 / 7.0))
    assert np.isclose(s.loc["C3", "hbi_roll_mean"], 4.0)
    assert np.isclose(s.loc["C3", "hbi_roll_std"], 2.0)
    assert s.loc["C3", "hbi_roll_min"] == 2.0 and s.loc["C3", "hbi_roll_max"] == 6.0
    assert np.isclose(s.loc["C3", "hbi_roll_slope"], -62.0 / 914.0)


def test_hand_computed_fc_trajectory_has_no_logratio_and_no_carry_forward():
    s = _hand_example_store().set_index("collection_event_id")
    assert "fc_log10_logratio" not in s.columns
    # visit 1: FC missing, only one earlier observation -> prev NaN (not 0, not carried forward)
    assert s.loc["C1", "fc_log10_curr"] == 1.0
    for suf in ("prev", "delta", "velocity", "roll_std", "roll_slope"):
        assert np.isnan(s.loc["C1", f"fc_log10_{suf}"]), suf
    # visit 2 (day 30): prev is the day-0 observation (30 days earlier)
    assert np.isclose(s.loc["C2", "fc_log10_prev"], 1.0) and np.isclose(s.loc["C2", "fc_log10_delta"], 1.0)
    assert np.isclose(s.loc["C2", "fc_log10_velocity"], 1.0 / 30.0)
    # visit 3 (day 41): prev observed 11 days earlier
    assert np.isclose(s.loc["C3", "fc_log10_velocity"], 1.0 / 11.0)


def test_logratio_columns_only_for_hbi_sccai_shannon():
    s = _hand_example_store()
    present = {v for v in DYN if f"{v}_logratio" in s.columns}
    assert present == LOGRATIO_VARS
    assert "guild_protective_vs_pathobiont_logratio_logratio" not in s.columns
    for v in DYN:
        for suf in EIGHT:
            assert f"{v}_{suf}" in s.columns


# ------------------------------------------------------------------ pure helper
def test_signed_variable_has_no_abs_and_no_logratio():
    d = pd.to_datetime(["2020-01-01", "2020-01-05"])
    out = compute_causal_variable_trajectory(d, np.array([-1.0, -3.0]), include_logratio=False)
    assert out["delta"][1] == -2.0 and out["prev"][1] == -1.0 and out["curr"][1] == -3.0
    assert np.isclose(out["velocity"][1], -2.0 / 4.0)
    assert "logratio" not in out


def test_logratio_without_abs_for_nonnegative_variable():
    d = pd.to_datetime(["2020-01-01", "2020-01-05"])
    out = compute_causal_variable_trajectory(d, np.array([3.0, 1.0]), include_logratio=True)
    assert np.isclose(out["logratio"][1], np.log10(2.0 / 4.0))


def test_logratio_rejects_values_below_minus_one():
    d = pd.to_datetime(["2020-01-01", "2020-01-05"])
    with pytest.raises(ValueError, match="logratio"):
        compute_causal_variable_trajectory(d, np.array([-2.0, 1.0]), include_logratio=True)


def test_no_observation_yields_nan_not_zero():
    d = pd.to_datetime(["2020-01-01", "2020-01-05"])
    out = compute_causal_variable_trajectory(d, np.array([np.nan, np.nan]), include_logratio=True)
    assert all(np.isnan(v).all() for v in out.values())


def test_slope_needs_two_distinct_dates_but_std_needs_two_values():
    d = pd.to_datetime(["2020-01-01", "2020-01-01"])  # same-day collection events
    out = compute_causal_variable_trajectory(d, np.array([1.0, 3.0]), include_logratio=False)
    assert np.isnan(out["roll_slope"][1])
    assert np.isclose(out["roll_std"][1], np.sqrt(2.0))
    assert np.isnan(out["prev"][1])  # no observation strictly before the last observation's date


def test_causal_prefix_invariance():
    d = pd.to_datetime(["2020-01-01", "2020-01-08", "2020-01-20", "2020-02-10"])
    v = np.array([1.0, 2.0, 4.0, 8.0])
    full = compute_causal_variable_trajectory(d, v, include_logratio=True)
    pre = compute_causal_variable_trajectory(d[:3], v[:3], include_logratio=True)
    for key in pre:
        np.testing.assert_array_equal(full[key][:3], pre[key])


def test_velocity_never_uses_elapsed_days():
    """The store has no horizon input; extraction output for trajectory columns is independent
    of the pair's `elapsed_days`."""
    pairs, store, omics = make_data()
    dev = pairs[pairs["partition"] == "dev"].copy()
    pipe = C1FeaturePipeline(arm="M1_traj", prevalence_threshold=0.0).fit(dev, store, omics)
    X_a, names = pipe.transform(dev, store, omics)
    other = dev.copy()
    other["elapsed_days"] = other["elapsed_days"] * 7.0 + 3.0
    X_b, _ = pipe.transform(other, store, omics)
    keep = [i for i, n in enumerate(names) if n != "elapsed_days"]
    np.testing.assert_array_equal(X_a[:, keep], X_b[:, keep])
    assert not np.array_equal(X_a, X_b)


# ------------------------------------------------------------------ MGX-derived store columns
def test_bray_curtis_and_days_since_prev_mgx_nan_without_previous_mgx():
    pairs, store, omics = make_data()
    first = store.sort_values(["participant_id", "event_date"]).groupby("participant_id").head(1)
    assert first["bray_curtis_from_prev_mgx"].isna().all() and first["days_since_prev_mgx"].isna().all()
    later = store.drop(first.index)
    assert later["bray_curtis_from_prev_mgx"].notna().all()


# ------------------------------------------------------------------ extraction: imputation + flags
@pytest.fixture(scope="module")
def data():
    pairs, store, omics = make_data()
    return pairs[pairs["partition"] == "dev"].copy(), pairs[pairs["partition"] == "test"].copy(), store, omics


def _fit(arm, data):
    dev, _, store, omics = data
    return C1FeaturePipeline(arm=arm, prevalence_threshold=0.0).fit(dev, store, omics)


def test_m1_traj_feature_list_and_indicators(data):
    names = _fit("M1_traj", data).feature_names_
    for v in ("fc_log10", "hbi", "sccai"):
        assert names.count(f"{v}_traj_is_missing") == 1
        assert not any(n == f"{v}_logratio" for n in names)  # Amendment s.4.3 M1_traj: no log-ratio
        assert [n for n in names if n.startswith(f"{v}_") and n[len(v) + 1:] in EIGHT] == [f"{v}_{s}" for s in EIGHT]
    assert not any(n.startswith("bray_curtis") or n == "days_since_prev_mgx" for n in names)


def test_m5_feature_list_logratio_and_indicators(data):
    names = _fit("M5", data).feature_names_
    assert {n[: -len("_logratio")] for n in names if n.endswith("_logratio") and n[: -len("_logratio")] in DYN} == LOGRATIO_VARS
    for v in DYN:
        assert names.count(f"{v}_traj_is_missing") == 1, v
    assert names.count("bray_curtis_is_missing") == 1
    assert "guild_protective_vs_pathobiont_logratio_logratio" not in names


def test_missing_trajectory_is_median_imputed_and_flagged(data):
    dev, _, store, omics = data
    pipe = _fit("M1_traj", data)
    X, names = pipe.transform(dev, store, omics)
    col = {n: i for i, n in enumerate(names)}
    first_visit = (dev["index_collection_event"].str.endswith("_C0")).to_numpy()
    assert first_visit.any() and (~first_visit).any()
    assert np.isfinite(X).all()
    # at the first visit every FC trajectory value is missing: flagged and set to the train median
    flag = X[:, col["fc_log10_traj_is_missing"]]
    assert (flag[first_visit] == 1.0).all() and (flag[~first_visit] == 0.0).all()
    for suf in ("prev", "delta", "velocity", "roll_std", "roll_slope"):
        med = pipe.traj_medians_[f"fc_log10_{suf}"]
        assert (X[first_visit, col[f"fc_log10_{suf}"]] == med).all()
    # UC participants never have HBI: flagged and imputed
    uc = (dev["diagnosis"] == "UC").to_numpy()
    assert (X[uc, col["hbi_traj_is_missing"]] == 1.0).all()


def test_trajectory_medians_are_train_only(data):
    dev, test, store, omics = data
    pipe = _fit("M5", data)
    # corrupt only evaluation-participant rows of the store: fitted medians must not move
    corrupt = store.copy()
    rows = corrupt["participant_id"].isin(set(test["participant_id"]))
    for c in corrupt.columns:
        if c.endswith(("_prev", "_delta", "_velocity", "_roll_mean")) or c.startswith("bray_curtis"):
            corrupt.loc[rows, c] = 1.0e6
    pipe2 = C1FeaturePipeline(arm="M5", prevalence_threshold=0.0).fit(dev, corrupt, omics)
    assert pipe.traj_medians_ == pipe2.traj_medians_
    # and a train-fitted median equals the median over the training pairs' own index rows
    by_event = store.set_index("collection_event_id")
    vals = by_event.loc[dev["index_collection_event"], "fc_log10_roll_mean"].astype(float)
    assert np.isclose(pipe.traj_medians_["fc_log10_roll_mean"], vals.median())


def test_m5_bray_curtis_imputed_with_indicator(data):
    dev, _, store, omics = data
    pipe = _fit("M5", data)
    X, names = pipe.transform(dev, store, omics)
    col = {n: i for i, n in enumerate(names)}
    first_visit = (dev["index_collection_event"].str.endswith("_C0")).to_numpy()
    flag = X[:, col["bray_curtis_is_missing"]]
    assert (flag[first_visit] == 1.0).all() and (flag[~first_visit] == 0.0).all()
    assert (X[first_visit, col["bray_curtis_from_prev_mgx"]] == pipe.traj_medians_["bray_curtis_from_prev_mgx"]).all()
    assert (X[first_visit, col["days_since_prev_mgx"]] == pipe.traj_medians_["days_since_prev_mgx"]).all()
    assert np.isfinite(X).all()


def test_m5_top_taxa_delta_has_no_silent_zero(data):
    dev, _, store, omics = data
    pipe = _fit("M5", data)
    X, names = pipe.transform(dev, store, omics)
    col = {n: i for i, n in enumerate(names)}
    first_visit = (dev["index_collection_event"].str.endswith("_C0")).to_numpy()
    assert names.count("delta_species_is_missing") == 1 and names.count("delta_pathways_is_missing") == 1
    assert (X[first_visit, col["delta_species_is_missing"]] == 1.0).all()
    assert (X[~first_visit, col["delta_species_is_missing"]] == 0.0).all()
    sp = pipe.top_species_for_delta_[0]
    assert (X[first_visit, col[f"delta_{sp}"]] == pipe.traj_medians_[f"delta_{sp}"]).all()


def test_fit_raises_when_a_trajectory_column_has_no_training_observation():
    """No training pair has any prior observation -> no median exists; never default to 0."""
    pairs, store, omics = make_data()
    dev = pairs[(pairs["partition"] == "dev") & pairs["index_collection_event"].str.endswith("_C0")]
    with pytest.raises(ValueError, match="no observed"):
        C1FeaturePipeline(arm="M1_traj", prevalence_threshold=0.0).fit(dev, store, omics)
