"""T-2.5: arm isolation (Amendment 1 s.4.3) and arm-gated MicroTrace-Attn inputs (s.4.5).

Every test runs on synthetic data in which every column type is present (clinical, symptoms,
medications, site, sequencing QC, CLR omics, guilds, trajectories).
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd
import pytest

from micro_trace.c1.features import (
    C1FeaturePipeline,
    build_visit_trajectory_store,
    default_guilds_cfg,
    functional_guild_columns,
    guild_feature_columns,
    taxonomic_guild_columns,
)

ACTIVE_ARMS = ["M1", "M1+seq", "M1_traj", "M2", "M3", "M4", "M5"]
CROSS_SECTIONAL_ARMS = ["M1", "M1+seq", "M2", "M3", "M4"]
RETIRED_ARMS = ["M0", "B3", "B4", "M_guild", "M_guild_delta"]

SEQ_QC = ["reads_filtered_log10", "reads_filtered_is_missing", "reads_human_frac", "reads_human_is_missing"]
COUNTERS = ["has_prior_visit", "n_visits_up_to_index", "days_since_first_visit", "days_since_prev_visit"]
EIGHT = ["prev", "delta", "velocity", "roll_mean", "roll_std", "roll_min", "roll_max", "roll_slope"]
LOGRATIO_VARS = ("hbi", "sccai", "shannon_species")  # the only variables with a log-ratio (s.4.3)
SUFFIXES = EIGHT + ["logratio", "traj_is_missing"]  # every suffix a trajectory name may carry
BC_NAMES = ["bray_curtis_from_prev_mgx", "days_since_prev_mgx", "bray_curtis_is_missing"]
DIVERSITY = ["shannon_species", "simpson_species", "species_richness"]
CLINICAL_TRAJ_VARS = ["fc_log10", "hbi", "sccai"]

SPECIES = [
    "k__Bacteria|p__Firmicutes|c__Clostridia|o__Clostridiales|f__Ruminococcaceae|g__Faecalibacterium|s__Faecalibacterium_prausnitzii",
    "k__Bacteria|p__Firmicutes|c__Clostridia|o__Clostridiales|f__Lachnospiraceae|g__Roseburia|s__Roseburia_intestinalis",
    "k__Bacteria|p__Proteobacteria|c__Gammaproteobacteria|o__Enterobacterales|f__Enterobacteriaceae|g__Escherichia|s__Escherichia_coli",
    "k__Bacteria|p__Bacteroidetes|c__Bacteroidia|o__Bacteroidales|f__Bacteroidaceae|g__Bacteroides|s__Bacteroides_vulgatus",
    "k__Bacteria|p__Firmicutes|c__Bacilli|o__Lactobacillales|f__Enterococcaceae|g__Enterococcus|s__Enterococcus_faecalis",
]
PATHWAYS = [
    "CENTFERM-PWY: pyruvate fermentation to butanoate",
    "PWY-1541: superpathway of taurine degradation",
    "PWY-4041: gamma-glutamyl cycle",
    "GLUCUROCAT-PWY: superpathway of beta-D-glucuronide and D-glucuronate degradation",
    "NAGLIPASYN-PWY: lipid IVA biosynthesis",
    "PWY-7111: glycolysis IV",
]
SCHEMA_CFG = {
    "identifiers": {
        "participant_id": "participant_id",
        "sample_id": "clean_mgx_sample_id",
        "collection_event_id": "collection_event_id",
        "visit_id": "visit_num",
        "week_num": "week_num",
        "data_type": "data_type",
    },
    "dates": {"receipt_date": "event_date"},
    "clinical": {"disease_subtype": "diagnosis", "ibd_subtypes": ["CD", "UC"]},
    "outcomes": {"fc_primary": "fc_value", "fc_secondary": "fc_value"},
}
N_PIDS, N_VISITS, N_DEV = 8, 5, 6


def make_data(include_nonibd: bool = False, seed: int = 7):
    """(pairs_df, store_df, omics): P0..P5 dev, P6..P7 eval; CD/UC alternate (+ one nonIBD eval)."""
    rng = np.random.default_rng(seed)
    n_samples = N_PIDS * N_VISITS
    sids = [f"SMP_{i}" for i in range(n_samples)]
    sp = rng.exponential(size=(n_samples, len(SPECIES)))
    pw = rng.exponential(size=(n_samples, len(PATHWAYS)))
    omics = {
        "species_relab": pd.DataFrame(sp / sp.sum(1, keepdims=True), index=sids, columns=SPECIES),
        "genus_relab": pd.DataFrame(),
        "pathways_unstrat_relab": pd.DataFrame(pw / pw.sum(1, keepdims=True), index=sids, columns=PATHWAYS),
    }
    visit_rows, pair_rows = [], []
    for p in range(N_PIDS):
        pid = f"P{p}"
        diag = "CD" if p % 2 == 0 else "UC"
        if include_nonibd and p == N_PIDS - 1:
            diag = "nonIBD"
        dates = pd.date_range("2015-01-01", periods=N_VISITS, freq="14D")
        for v, dt in enumerate(dates):
            cid, sid = f"{pid}_C{v}", sids[p * N_VISITS + v]
            fc = np.nan if v == 1 else float(20.0 + 30.0 * v + 5.0 * p)  # visit 1 has no FC
            visit_rows.append({
                "collection_event_id": cid, "participant_id": pid, "diagnosis": diag,
                "visit_num": v + 1, "week_num": float(2 * v), "event_date": dt, "fc_value": fc,
                "clean_mgx_sample_id": sid, "data_type": "metagenomics",
                "hbi": 2.0 + v + p if diag == "CD" else np.nan,
                "sccai": 3.0 + v + p if diag == "UC" else np.nan,
            })
            if v in (0, 2, 3):
                pair_rows.append({
                    "pair_id": f"{pid}__{cid}", "participant_id": pid, "diagnosis": diag,
                    "index_collection_event": cid, "index_date": dt, "index_mgx_sample_id": sid,
                    "index_log10_fc": np.log10(fc + 1.0), "index_log10_fc_same_day": np.log10(fc + 1.0),
                    "elapsed_days": 14.0, "consent_age": 30.0 + p, "Age at diagnosis": 20.0 + p,
                    "sex": "Female" if p % 2 == 0 else "Male",
                    "hbi": 2.0 + v + p if diag == "CD" else np.nan,
                    "sccai": 3.0 + v + p if diag == "UC" else np.nan,
                    "Bowel frequency during the day": 3.0,
                    "Abdominal pain": "Mild" if p % 3 else "None",
                    "General wellbeing": "Slightly below par",
                    "site_name": ["Cincinnati", "MGH", "Cedars-Sinai", np.nan][p % 4],
                    "Antibiotics": "No", "Immunosuppressants (e.g. oral corticosteroids)": "Yes",
                    "reads_filtered": 1.0e7 + 1.0e5 * p, "reads_human": 5.0e5,
                    "partition": "dev" if p < N_DEV else "test",
                })
    pairs = pd.DataFrame(pair_rows)
    store = build_visit_trajectory_store(pd.DataFrame(visit_rows), omics, SCHEMA_CFG)
    return pairs, store, omics


@pytest.fixture(scope="module")
def data():
    pairs, store, omics = make_data()
    return pairs[pairs["partition"] == "dev"].copy(), pairs[pairs["partition"] == "test"].copy(), store, omics


def fit(arm, data, **kw):
    dev, _, store, omics = data
    return C1FeaturePipeline(arm=arm, prevalence_threshold=0.0, **kw).fit(dev, store, omics)


GUILDS = default_guilds_cfg()
GUILD_COLS = guild_feature_columns(GUILDS)
MICROBIOME_NAMES = set(DIVERSITY) | set(GUILD_COLS) | {"is_zero_sum_or_missing_omics"}


def is_microbiome(n: str) -> bool:
    return n.startswith(("clr_species_", "clr_pathway_", "delta_")) or n in MICROBIOME_NAMES or any(
        n.startswith(f"{v}_") and n[len(v) + 1:] in SUFFIXES for v in DIVERSITY + GUILD_COLS
    )


def is_trajectory(n: str) -> bool:
    if n in COUNTERS:
        return True
    return any(n == f"{v}_{s}" for v in CLINICAL_TRAJ_VARS + DIVERSITY[:1] + GUILD_COLS for s in SUFFIXES)


def traj_names(vars_, logratio_vars=()):
    """Per variable: eight suffixes (+ logratio after delta for logratio vars) + its missing indicator."""
    out = []
    for v in vars_:
        sufs = list(EIGHT)
        if v in logratio_vars:
            sufs.insert(2, "logratio")
        out += [f"{v}_{s}" for s in sufs] + [f"{v}_traj_is_missing"]
    return out


# ------------------------------------------------------------------ arm registry
def test_valid_arms_are_exactly_the_seven_active_arms():
    assert C1FeaturePipeline.VALID_ARMS == set(ACTIVE_ARMS)


@pytest.mark.parametrize("arm", RETIRED_ARMS)
def test_retired_arms_rejected(arm):
    with pytest.raises(ValueError, match="Unknown model arm"):
        C1FeaturePipeline(arm=arm)


# ------------------------------------------------------------------ exact feature lists
def m1_names(pipe):
    names = [
        "index_log10_fc", "elapsed_days", "diagnosis_CD", "diagnosis_UC",
        "consent_age", "consent_age_is_missing", "age_at_diagnosis", "age_at_diagnosis_is_missing",
        "sex_male", "sex_is_missing", "hbi", "hbi_is_missing", "sccai", "sccai_is_missing",
        "bowel_frequency", "bowel_frequency_is_missing", "abdominal_pain", "abdominal_pain_is_missing",
        "general_wellbeing", "general_wellbeing_is_missing", "antibiotics_yes", "antibiotics_is_missing",
        "immunosuppressants_yes", "immunosuppressants_is_missing",
    ]
    names += [f"site_{c.lower().replace(' ', '_').replace('-', '_')}" for c in pipe.site_categories_]
    return names + ["site_unknown_or_missing"]


def test_exact_feature_lists_per_arm(data):
    dev, _, store, omics = data
    pipes = {a: fit(a, data) for a in ACTIVE_ARMS}
    base = m1_names(pipes["M1"])
    assert pipes["M1"].feature_names_ == base
    assert pipes["M1+seq"].feature_names_ == base + SEQ_QC
    assert pipes["M1_traj"].feature_names_ == base + COUNTERS + traj_names(CLINICAL_TRAJ_VARS)

    p2, p3, p4, p5 = (pipes[a] for a in ("M2", "M3", "M4", "M5"))
    clr_sp = [f"clr_species_{c}" for c in p2.retained_species_]
    clr_pw = [f"clr_pathway_{c}" for c in p2.retained_pathways_]
    tax_block = ["is_zero_sum_or_missing_omics"] + clr_sp + DIVERSITY + taxonomic_guild_columns(GUILDS)
    func_nodup = clr_pw + functional_guild_columns(GUILDS)
    assert p2.feature_names_ == base + tax_block
    assert p3.feature_names_ == base + ["is_zero_sum_or_missing_omics"] + func_nodup
    assert p4.feature_names_ == base + tax_block + func_nodup
    assert p4.feature_names_.count("is_zero_sum_or_missing_omics") == 1
    dyn = CLINICAL_TRAJ_VARS + ["shannon_species"] + taxonomic_guild_columns(GUILDS) + functional_guild_columns(GUILDS)
    expected_m5 = (
        p4.feature_names_ + BC_NAMES + COUNTERS + traj_names(dyn, LOGRATIO_VARS)
        + [f"delta_{s}" for s in p5.top_species_for_delta_] + ["delta_species_is_missing"]
        + [f"delta_{p}" for p in p5.top_pathways_for_delta_] + ["delta_pathways_is_missing"]
    )
    assert p5.feature_names_ == expected_m5
    for pipe in pipes.values():
        assert len(set(pipe.feature_names_)) == len(pipe.feature_names_)


def test_ibd_only_false_adds_nonibd_indicator_to_m1():
    pairs, store, omics = make_data(include_nonibd=True)
    pipe = C1FeaturePipeline(arm="M1", ibd_only=False).fit(pairs, store, omics)
    assert pipe.feature_names_[2:5] == ["diagnosis_CD", "diagnosis_UC", "diagnosis_nonIBD"]


# ------------------------------------------------------------------ zero out-of-arm leakage
@pytest.mark.parametrize("arm", ACTIVE_ARMS)
def test_zero_out_of_arm_leakage(arm, data):
    names = fit(arm, data).feature_names_
    qc = [n for n in names if n in SEQ_QC]
    micro = [n for n in names if is_microbiome(n)]
    bc = [n for n in names if n in BC_NAMES]
    traj = [n for n in names if is_trajectory(n) and not is_microbiome(n)]
    micro_traj = [n for n in names if is_trajectory(n) and is_microbiome(n)]

    assert (qc == SEQ_QC) if arm == "M1+seq" else not qc          # QC only in M1+seq (also not in M5)
    assert (bc == BC_NAMES) if arm == "M5" else not bc            # BC / days_since_prev_mgx only in M5
    if arm in ("M1", "M1+seq", "M1_traj"):
        assert not micro and not micro_traj
    if arm in ("M1", "M1+seq", "M2", "M3", "M4"):
        assert not traj and not micro_traj                        # no trajectory names outside M1_traj/M5
    if arm == "M1_traj":
        assert set(traj) == set(COUNTERS + traj_names(CLINICAL_TRAJ_VARS))
    if arm == "M2":
        assert not any(n.startswith("clr_pathway_") for n in names)
        assert not any(n in functional_guild_columns(GUILDS) for n in names)
    if arm == "M3":
        assert not any(n.startswith("clr_species_") or n in DIVERSITY for n in names)
        assert not any(n in taxonomic_guild_columns(GUILDS) for n in names)


def test_m5_m4_part_equals_separately_fitted_m4(data):
    dev, test, store, omics = data
    p5, p4 = fit("M5", data), fit("M4", data)
    for df in (dev, test):
        X5, n5 = p5.transform(df, store, omics)
        X4, n4 = p4.transform(df, store, omics)
        assert n5[: len(n4)] == n4
        np.testing.assert_array_equal(X5[:, : len(n4)], X4)


def test_fitted_state_copy_carries_every_shared_fitted_attribute():
    pairs, store, omics = make_data(include_nonibd=True)
    p5 = C1FeaturePipeline(arm="M5", prevalence_threshold=0.0, ibd_only=False).fit(pairs, store, omics)
    p4 = p5._fitted_state_copy("M4")
    assert p4.arm == "M4" and p4.ibd_only is False and p4.guilds_cfg is p5.guilds_cfg
    assert p4.site_categories_ == p5.site_categories_ and p4.site_categories_
    for attr in C1FeaturePipeline._SHARED_FITTED_ATTRS:
        assert getattr(p4, attr) == getattr(p5, attr), attr
        assert getattr(p4, attr) is not getattr(p5, attr) or not isinstance(getattr(p5, attr), (list, dict))
    assert p4.is_fitted_


def test_every_fitted_attribute_is_classified(data):
    """A new fitted attribute must be classified as shared (copied) or arm-specific (not copied)."""
    pipe = fit("M5", data)
    fitted = {k for k in vars(pipe) if k.endswith("_") and not k.startswith("_")}
    classified = set(C1FeaturePipeline._SHARED_FITTED_ATTRS) | set(C1FeaturePipeline._ARM_SPECIFIC_FITTED_ATTRS) | set(C1FeaturePipeline._CONFIG_DERIVED_ATTRS) | {"is_fitted_"}
    assert fitted <= classified, f"unclassified fitted attributes: {sorted(fitted - classified)}"


# ------------------------------------------------------------------ no silent defaults
def test_missing_index_fc_or_horizon_raises(data):
    dev, _, store, omics = data
    pipe = fit("M1", data)
    bad = dev.copy()
    bad.loc[bad.index[0], "index_log10_fc_same_day"] = np.nan
    with pytest.raises(ValueError, match="index_log10_fc_same_day"):
        pipe.transform(bad, store, omics)
    bad = dev.copy()
    bad.loc[bad.index[0], "elapsed_days"] = np.nan
    with pytest.raises(ValueError, match="elapsed_days"):
        pipe.transform(bad, store, omics)
    with pytest.raises(ValueError, match="index_log10_fc_same_day"):
        pipe.transform(dev.drop(columns=["index_log10_fc_same_day"]), store, omics)  # no fallback column


def test_fit_raises_on_empty_or_absent_training_clinical_column(data):
    dev, _, store, omics = data
    for col in ("hbi", "sccai", "consent_age", "Age at diagnosis"):
        empty = dev.copy()
        empty[col] = np.nan
        with pytest.raises(ValueError, match=re.escape(col)):
            C1FeaturePipeline(arm="M1").fit(empty, store, omics)
        with pytest.raises(ValueError, match=re.escape(col)):
            C1FeaturePipeline(arm="M1").fit(dev.drop(columns=[col]), store, omics)
    empty = dev.copy()
    empty["reads_filtered"] = np.nan
    with pytest.raises(ValueError, match="reads_filtered"):
        C1FeaturePipeline(arm="M1+seq").fit(empty, store, omics)
    C1FeaturePipeline(arm="M1").fit(empty, store, omics)  # M1 never touches sequencing columns


def test_unfitted_median_key_raises_keyerror_not_zero(data):
    dev, _, store, omics = data
    pipe = fit("M1", data)
    del pipe.train_medians_["hbi"]
    with pytest.raises(KeyError, match="hbi"):
        pipe.transform(dev, store, omics)


@pytest.mark.parametrize("arm", ["M1_traj", "M5"])
def test_trajectory_arms_raise_when_store_lacks_index_visit(arm, data):
    dev, _, store, omics = data
    pipe = fit(arm, data)
    with pytest.raises(ValueError, match="visit_store_df"):
        pipe.transform(dev, store[store["collection_event_id"] != dev["index_collection_event"].iloc[0]], omics)
    with pytest.raises(ValueError, match="visit_store_df"):
        pipe.transform(dev, pd.DataFrame(), omics)


# ------------------------------------------------------------------ sequence gating and channels
@pytest.mark.parametrize("arm", CROSS_SECTIONAL_ARMS)
def test_build_causal_sequences_raises_for_cross_sectional_arms(arm, data):
    dev, _, store, omics = data
    pipe = fit(arm, data)
    with pytest.raises(ValueError, match="M1_traj"):
        pipe.build_causal_sequences(dev, store, omics)


def test_unfitted_sequence_arm_raises_runtimeerror():
    with pytest.raises(RuntimeError, match="must be fitted before calling build_causal_sequences"):
        C1FeaturePipeline(arm="M1_traj").build_causal_sequences(pd.DataFrame([{"a": 1}]), pd.DataFrame(), {})


def test_m1_traj_sequence_channels(data):
    dev, _, store, omics = data
    pipe = fit("M1_traj", data)
    assert pipe.seq_channel_names_ == [
        "fc_log10", "hbi", "sccai", "fc_is_missing", "hbi_is_missing", "sccai_is_missing",
    ]
    seq = pipe.build_causal_sequences(dev, store, omics)
    assert seq["seq_features"].shape == (len(dev), 25, 6)
    assert seq["seq_features"].dtype == np.float32
    assert seq["static_anchor"].shape == (len(dev), 5)
    X, _ = pipe.transform(dev, store, omics, standardize=True)
    np.testing.assert_array_equal(seq["current_omics"], X.astype(np.float32))


def test_m5_sequence_channels_and_current_omics_is_standardised_tabular(data):
    dev, _, store, omics = data
    pipe = fit("M5", data)
    expected = (
        ["fc_log10", "hbi", "sccai", "shannon_species"] + GUILD_COLS
        + ["fc_is_missing", "hbi_is_missing", "sccai_is_missing", "mgx_is_missing"]
    )
    assert pipe.seq_channel_names_ == expected
    seq = pipe.build_causal_sequences(dev, store, omics)
    assert seq["seq_features"].shape == (len(dev), 25, len(expected))
    X, _ = pipe.transform(dev, store, omics, standardize=True)
    np.testing.assert_array_equal(seq["current_omics"], X.astype(np.float32))
    assert seq["current_omics"].shape[1] == len(pipe.feature_names_)
    assert pipe.seq_mean_.shape == (len(expected) - 4,) and pipe.seq_std_.shape == pipe.seq_mean_.shape


def test_static_anchor_five_dims_ibd_only_and_six_with_nonibd():
    pairs_all, store, omics = make_data()
    dev = pairs_all[pairs_all["partition"] == "dev"]
    pipe = C1FeaturePipeline(arm="M1_traj", prevalence_threshold=0.0).fit(dev, store, omics)
    anchor = pipe.build_causal_sequences(dev, store, omics)["static_anchor"]
    assert anchor.shape == (len(dev), 5)
    r = dev.iloc[0]
    np.testing.assert_allclose(
        anchor[0],
        [r["index_log10_fc_same_day"], r["elapsed_days"] / 100.0, r["consent_age"] / 50.0, 1.0, 0.0],
        rtol=1e-6,
    )
    with pytest.raises(ValueError, match="diagnosis"):  # a nonIBD pair is invalid under ibd_only
        nonibd = dev.copy()
        nonibd["diagnosis"] = "nonIBD"
        pipe.build_causal_sequences(nonibd, store, omics)

    pairs, store6, omics6 = make_data(include_nonibd=True)
    pipe6 = C1FeaturePipeline(arm="M1_traj", prevalence_threshold=0.0, ibd_only=False).fit(pairs, store6, omics6)
    anchor6 = pipe6.build_causal_sequences(pairs, store6, omics6)["static_anchor"]
    assert anchor6.shape == (len(pairs), 6)
    nonibd_row = np.flatnonzero((pairs["diagnosis"] == "nonIBD").to_numpy())[0]
    assert anchor6[nonibd_row, 3:].tolist() == [0.0, 0.0, 1.0]


@pytest.mark.parametrize("arm", ["M1_traj", "M5"])
def test_sequence_inputs_raise_instead_of_defaulting(arm, data):
    dev, _, store, omics = data
    pipe = fit(arm, data)
    for col in ("index_log10_fc_same_day", "elapsed_days", "consent_age"):
        bad = dev.copy()
        bad.loc[bad.index[0], col] = np.nan
        with pytest.raises(ValueError, match=col):
            pipe.build_causal_sequences(bad, store, omics)
    with pytest.raises(ValueError, match="visit_store_df"):
        pipe.build_causal_sequences(dev, store[store["participant_id"] != dev["participant_id"].iloc[0]], omics)


@pytest.mark.parametrize("arm", ["M1_traj", "M5"])
def test_sequence_scaling_flags_and_missing_imputation(arm, data):
    dev, _, store, omics = data
    pipe = fit(arm, data)
    seq = pipe.build_causal_sequences(dev, store, omics)
    names, mask = pipe.seq_channel_names_, seq["seq_mask"]
    n_val = len(pipe.seq_mean_)
    feats = seq["seq_features"]
    assert (seq["seq_time_deltas"][mask] >= 0).all()
    flags = feats[..., n_val:]
    assert set(np.unique(flags[mask])) <= {0.0, 1.0}              # flags unscaled
    assert (feats[~mask] == 0).all()                              # padding stays zero
    # observed values are standardised with the fitted train statistics ...
    for c in range(n_val):
        flag_idx = n_val + c if c < 3 else n_val + 3  # fc/hbi/sccai flags; shannon+guilds share mgx_is_missing
        observed = mask & (feats[..., flag_idx] == 0.0)
        assert observed.any(), names[c]
        np.testing.assert_allclose(feats[..., c][observed].mean(), 0.0, atol=1e-4)
        np.testing.assert_allclose(feats[..., c][observed].std(), 1.0, atol=1e-4)
        # ... and a missing value at a valid step is the training mean, i.e. exactly 0 after scaling
        missing = mask & (feats[..., flag_idx] == 1.0)
        assert (feats[..., c][missing] == 0.0).all()
    assert (flags[..., 0][mask] == 1.0).any()                      # fc missing at visit 1 is flagged
    # time deltas are raw days (14-day grid), not scaled
    assert set(np.unique(seq["seq_time_deltas"][mask])) <= {0.0, 14.0, 28.0, 42.0}


def test_sequence_statistics_fitted_on_train_only(data):
    dev, test, store, omics = data
    pipe = fit("M5", data)
    mean0, std0 = pipe.seq_mean_.copy(), pipe.seq_std_.copy()
    pipe.build_causal_sequences(test, store, omics)               # transforming eval data ...
    np.testing.assert_array_equal(pipe.seq_mean_, mean0)          # ... never refits
    np.testing.assert_array_equal(pipe.seq_std_, std0)

    eval_pids = set(test["participant_id"])
    store2 = store.copy()
    rows = store2["participant_id"].isin(eval_pids)
    for col in ["fc_log10", "hbi", "sccai", "shannon_species"] + GUILD_COLS:
        store2.loc[rows, col] = 1.0e6
    pipe2 = C1FeaturePipeline(arm="M5", prevalence_threshold=0.0).fit(dev, store2, omics)
    np.testing.assert_array_equal(pipe2.seq_mean_, mean0)
    np.testing.assert_array_equal(pipe2.seq_std_, std0)


def test_sequence_std_floor_for_constant_channel(data):
    dev, _, store, omics = data
    const = store.copy()
    const["hbi"] = 3.0
    pipe = C1FeaturePipeline(arm="M1_traj", prevalence_threshold=0.0).fit(dev, const, omics)
    assert pipe.seq_std_[1] == 1.0 and pipe.seq_mean_[1] == 3.0


def test_sequences_are_causal(data):
    dev, _, store, omics = data
    pipe = fit("M5", data)
    pair = dev.iloc[[0]]
    base = pipe.build_causal_sequences(pair, store, omics)
    future = store["event_date"] > pd.to_datetime(pair["index_date"].iloc[0])
    corrupted = store.copy()
    for col in ["fc_log10", "hbi", "shannon_species"] + GUILD_COLS:
        corrupted.loc[future, col] = 9999.0
    again = pipe.build_causal_sequences(pair, corrupted, omics)
    for key in ("seq_features", "seq_time_deltas", "seq_mask"):
        np.testing.assert_array_equal(base[key], again[key])


# ------------------------------------------------------------------ perturbation: microbiome never reaches M1* arms
def perturb_microbiome(store, omics):
    omics2 = {k: v.copy() for k, v in omics.items()}
    rng = np.random.default_rng(99)
    for key in ("species_relab", "pathways_unstrat_relab"):
        mat = rng.exponential(size=omics2[key].shape)
        omics2[key].iloc[:, :] = mat / mat.sum(1, keepdims=True)
    store2 = store.copy()
    micro_cols = [
        c for c in store2.columns
        if c in MICROBIOME_NAMES or c in BC_NAMES or c.startswith(tuple(f"{v}_" for v in DIVERSITY + GUILD_COLS))
    ]
    assert micro_cols
    for c in micro_cols:
        store2[c] = rng.normal(size=len(store2)) * 100.0
    return store2, omics2


@pytest.mark.parametrize("arm", ["M1", "M1+seq", "M1_traj"])
def test_perturbing_microbiome_changes_nothing_in_clinical_arms(arm, data):
    dev, test, store, omics = data
    store2, omics2 = perturb_microbiome(store, omics)
    a = C1FeaturePipeline(arm=arm, prevalence_threshold=0.0).fit(dev, store, omics)
    b = C1FeaturePipeline(arm=arm, prevalence_threshold=0.0).fit(dev, store2, omics2)
    for df in (dev, test):
        Xa, na = a.transform(df, store, omics)
        Xb, nb = b.transform(df, store2, omics2)
        assert na == nb
        np.testing.assert_array_equal(Xa, Xb)
        Xa_s, _ = a.transform(df, store, omics, standardize=True)
        Xb_s, _ = b.transform(df, store2, omics2, standardize=True)
        np.testing.assert_array_equal(Xa_s, Xb_s)
    if arm == "M1_traj":
        for df in (dev, test):
            sa = a.build_causal_sequences(df, store, omics)
            sb = b.build_causal_sequences(df, store2, omics2)
            for key in sa:
                np.testing.assert_array_equal(sa[key], sb[key])
        np.testing.assert_array_equal(a.seq_mean_, b.seq_mean_)
        np.testing.assert_array_equal(a.seq_std_, b.seq_std_)


@pytest.mark.parametrize("arm", ["M2", "M3", "M4", "M5"])
def test_perturbation_has_power_microbiome_arms_do_change(arm, data):
    dev, test, store, omics = data
    store2, omics2 = perturb_microbiome(store, omics)
    a = C1FeaturePipeline(arm=arm, prevalence_threshold=0.0).fit(dev, store, omics)
    Xa, _ = a.transform(test, store, omics)
    Xb, _ = a.transform(test, store2, omics2)
    assert not np.array_equal(Xa, Xb)
