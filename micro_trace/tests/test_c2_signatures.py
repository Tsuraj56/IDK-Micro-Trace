"""Unit and leakage tests for Phase P2 (C2: LME, Stability Selection & Cross-Omic Attention)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from micro_trace.c2.lme_signatures import (
    fit_lme_single_feature,
    fit_transform_clr_train_only,
    run_lme_family_scan,
)


def _make_synthetic_c2_data(n_participants: int = 25, visits_per_p: int = 5, seed: int = 42):
    rng = np.random.default_rng(seed)
    rows = []
    sp_rows = []
    pw_rows = []
    sample_ids = []

    for p_idx in range(n_participants):
        pid = f"P{p_idx:03d}"
        diag = ["CD", "UC", "nonIBD"][p_idx % 3]
        fold = p_idx % 5
        p_intercept = rng.normal(0.0, 0.3)
        for v in range(visits_per_p):
            sid = f"{pid}_V{v}"
            sample_ids.append(sid)
            x_true = rng.normal(0.0, 1.0)
            y = 1.8 + p_intercept + 0.45 * x_true + (0.3 if diag == "CD" else 0.0) + rng.normal(0, 0.2)
            rows.append(
                {
                    "participant_id": pid,
                    "clean_mgx_sample_id": sid,
                    "cv_fold": fold,
                    "partition": "dev",
                    "diagnosis": diag,
                    "antibiotics": float(v == 2),
                    "immunosuppressants": float(diag == "CD") if v < 4 else 0.0,
                    "log_read_depth": 7.0 + rng.normal(0, 0.2),
                    "site_name": ["MGH", "Emory", "Cincinnati"][p_idx % 3],
                    "consent_age": 30.0 + p_idx,
                    "sex_male": float(p_idx % 2),
                    "target_fc_log10": y,
                    "guild_scfa_butyrate_log": -x_true + rng.normal(0, 0.1),
                    "guild_pathobiont_log": x_true + rng.normal(0, 0.1),
                    "guild_protective_vs_pathobiont_logratio": -2.0 * x_true,
                    "shannon_species": 2.5 - 0.2 * x_true,
                }
            )
            sp = rng.dirichlet(np.ones(8))
            sp[0] = np.clip(0.25 + 0.15 * np.tanh(x_true), 0.01, 0.8)
            sp = sp / sp.sum()
            sp_rows.append(sp)

            pw = rng.dirichlet(np.ones(10))
            pw[0] = np.clip(0.20 + 0.12 * np.tanh(x_true), 0.01, 0.8)
            pw = pw / pw.sum()
            pw_rows.append(pw)

    cohort_df = pd.DataFrame(rows)
    sp_df = pd.DataFrame(sp_rows, columns=[f"sp_{i}" for i in range(8)])
    sp_df.insert(0, "Unnamed: 0", sample_ids)
    pw_df = pd.DataFrame(pw_rows, columns=[f"pw_{i}" for i in range(10)])
    pw_df.insert(0, "Unnamed: 0", sample_ids)
    return cohort_df, sp_df, pw_df


def test_fit_transform_clr_train_only_no_leakage():
    cohort_df, sp_df, _ = _make_synthetic_c2_data(n_participants=10, visits_per_p=4)
    # Put a rare species that is 0 in train but non-zero in eval
    sp_df["rare_eval_only"] = 0.0
    eval_ids = cohort_df[cohort_df["cv_fold"] == 0]["clean_mgx_sample_id"].tolist()
    train_ids = cohort_df[cohort_df["cv_fold"] != 0]["clean_mgx_sample_id"].tolist()
    sp_df.loc[sp_df["Unnamed: 0"].isin(eval_ids), "rare_eval_only"] = 0.5

    tr_clr, ev_clr, kept, pseudo = fit_transform_clr_train_only(
        sp_df, train_ids, eval_ids, prevalence_threshold=0.10
    )
    assert "rare_eval_only" not in kept
    assert pseudo > 0.0
    assert np.allclose(tr_clr.values.mean(axis=1), 0.0, atol=1e-6)
    assert ev_clr is not None and np.allclose(ev_clr.values.mean(axis=1), 0.0, atol=1e-6)


def test_lme_single_feature_and_bh_fdr():
    cohort_df, _, _ = _make_synthetic_c2_data(n_participants=20, visits_per_p=5)
    feats = cohort_df[["guild_pathobiont_log", "guild_scfa_butyrate_log"]].copy()
    feats["noise_feat"] = np.random.default_rng(123).normal(0, 1, size=len(cohort_df))

    res = run_lme_family_scan(
        cohort_df,
        feats,
        family_name="guild",
        target_name="current_fc",
    )
    assert len(res) == 3
    assert "fdr_bh" in res.columns
    patho_row = res[res["feature"] == "guild_pathobiont_log"].iloc[0]
    scfa_row = res[res["feature"] == "guild_scfa_butyrate_log"].iloc[0]
    assert patho_row["beta"] > 0.2
    assert scfa_row["beta"] < -0.2
    assert patho_row["fdr_bh"] < 0.05
    assert (res["fdr_bh"] >= res["p_within"] - 1e-12).all()
    assert (res["method"] == "reml_1d_profile").all() and (res["df_t"] > 0).all()


def test_lme_handles_constant_or_tiny_input_gracefully():
    cohort_df, _, _ = _make_synthetic_c2_data(n_participants=10, visits_per_p=3)
    res = fit_lme_single_feature(cohort_df, np.ones(len(cohort_df)))
    assert res["converged"] is False
    assert res["status"] == "insufficient_data"
    assert np.isnan(res["p_value"]) and np.isnan(res["beta"])  # never 0 / 1.0


def test_build_c2_future_fc_cohort_uses_cleaned_columns(tmp_path):
    """T-2.3: the future builder reads cleaned covariates from the consecutive cohort table."""
    from micro_trace.c2.lme_signatures import build_c2_future_fc_cohort

    consec = pd.DataFrame({
        "participant_id": ["A", "B", "C"],
        "index_collection_event": ["A_1", "B_1", "C_1"],
        "index_mgx_sample_id": ["S1", "S2", "S3"],
        "index_date": ["2015-01-01"] * 3,
        "index_visit_num": [1, 1, 1],
        "future_log10_fc_plus_1": [1.0, 2.0, 3.0],
        "is_zero_sum_mgx_sample": [False] * 3,
        "partition": ["dev"] * 3,
        "consent_age": [30.0, 40.0, np.nan],
        "consent_age_is_missing": [0.0, 0.0, 1.0],
        "age_at_diagnosis": [20.0, np.nan, np.nan],
        "age_at_diagnosis_is_missing": [0.0, 1.0, 1.0],
        "sex_male": [1.0, 0.0, 1.0],
        "sex_is_missing": [0.0] * 3,
        "site_name": ["MGH", "Emory", np.nan],
        "site_name_is_missing": [0.0, 0.0, 1.0],
        "antibiotics": [1.0, 0.0, np.nan],
        "antibiotics_is_missing": [0.0, 0.0, 1.0],
        "immunosuppressants": [0.0, 1.0, 0.0],
        "immunosuppressants_is_missing": [0.0] * 3,
        "log_read_depth": [7.0, 7.1, np.nan],
        "log_read_depth_is_missing": [0.0, 0.0, 1.0],
    })
    store = pd.DataFrame({
        "collection_event_id": ["A_1", "B_1", "C_1"],
        "clean_mgx_sample_id": ["S1", "S2", "S3"],
    })
    cp, sp = tmp_path / "consec.csv", tmp_path / "store.csv"
    consec.to_csv(cp, index=False)
    store.to_csv(sp, index=False)
    out = build_c2_future_fc_cohort(cp, sp, dev_only=True).sort_values("participant_id")
    assert out["sex_male"].tolist() == [1.0, 0.0, 1.0]
    assert out["antibiotics"].iloc[:2].tolist() == [1.0, 0.0] and np.isnan(out["antibiotics"].iloc[2])
    assert out["antibiotics_is_missing"].tolist() == [0.0, 0.0, 1.0]
    assert np.isnan(out["consent_age"].iloc[2])  # never zero-filled

    consec.drop(columns=["sex_male"]).to_csv(cp, index=False)
    with pytest.raises(KeyError, match="sex_male"):
        build_c2_future_fc_cohort(cp, sp, dev_only=True)
