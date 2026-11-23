"""Tests for single-source cleaned covariates, the C2 current-FC cohort table and the
demographics/flow JSON (T-2.3, plan 5.6 item 2).

Synthetic tests run anywhere; real-data tests are marked requires_raw_data and build into
tmp_path (never into micro_trace/reports/). No test-partition FC statistic is computed here.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from micro_trace.c1.cohort import (
    build_c1_cohorts,
    build_c2_current_fc_table,
    clean_covariates,
    extract_clinical_covariates_per_event,
)

PKG_ROOT = Path(__file__).resolve().parents[1]
IMM = "Immunosuppressants (e.g. oral corticosteroids)"

SCHEMA = {
    "identifiers": {
        "collection_event_id": "site_sub_coll",
        "data_type": "data_type",
        "sample_id": "External ID",
    }
}

CLEANED_COLS = [
    "consent_age", "consent_age_is_missing",
    "age_at_diagnosis", "age_at_diagnosis_is_missing",
    "sex_male", "sex_is_missing",
    "site_name", "site_name_is_missing",
    "antibiotics", "antibiotics_is_missing",
    "immunosuppressants", "immunosuppressants_is_missing",
    "reads_filtered", "reads_human",
    "log_read_depth", "log_read_depth_is_missing",
]


CLEANED_C2 = [c for c in CLEANED_COLS if c not in ("reads_filtered", "reads_human")]


def _meta(rows: list[dict]) -> pd.DataFrame:
    base = {
        "consent_age": np.nan, "Age at diagnosis": np.nan, "sex": np.nan, "race": np.nan,
        "site_name": np.nan, "hbi": np.nan, "sccai": np.nan,
        "Bowel frequency during the day": np.nan, "Abdominal pain": np.nan,
        "General wellbeing": np.nan, "Antibiotics": np.nan, IMM: np.nan,
        "reads_filtered": np.nan, "reads_human": np.nan,
    }
    return pd.DataFrame([{**base, **r} for r in rows])


# ------------------------------------------------------------------ _TR-safe reads
def test_reads_come_from_primary_sample_not_tr_replicate():
    meta = _meta([
        # the _TR replicate row comes FIRST in the frame with different reads
        {"site_sub_coll": "E1", "data_type": "metagenomics", "External ID": "S1_TR",
         "reads_filtered": 111.0, "reads_human": 11.0},
        {"site_sub_coll": "E1", "data_type": "metagenomics", "External ID": "S1",
         "reads_filtered": 222.0, "reads_human": 22.0},
    ])
    cov = extract_clinical_covariates_per_event(meta, SCHEMA)
    assert cov["E1"]["reads_filtered"] == 222.0
    assert cov["E1"]["reads_human"] == 22.0


def test_primary_sample_with_missing_reads_is_not_backfilled_from_tr():
    meta = _meta([
        {"site_sub_coll": "E1", "data_type": "metagenomics", "External ID": "S1_TR",
         "reads_filtered": 111.0, "reads_human": 11.0},
        {"site_sub_coll": "E1", "data_type": "metagenomics", "External ID": "S1"},
    ])
    cov = extract_clinical_covariates_per_event(meta, SCHEMA)
    assert np.isnan(cov["E1"]["reads_filtered"])
    assert cov["E1"]["log_read_depth_is_missing"] == 1.0
    assert np.isnan(cov["E1"]["log_read_depth"])


def test_event_with_only_tr_sample_uses_that_sample():
    meta = _meta([
        {"site_sub_coll": "E1", "data_type": "metagenomics", "External ID": "S1_TR",
         "reads_filtered": 111.0, "reads_human": 11.0},
    ])
    cov = extract_clinical_covariates_per_event(meta, SCHEMA)
    assert cov["E1"]["reads_filtered"] == 111.0


def test_reads_ignore_non_mgx_rows():
    meta = _meta([
        {"site_sub_coll": "E1", "data_type": "metatranscriptomics", "External ID": "T1",
         "reads_filtered": 999.0, "reads_human": 99.0},
        {"site_sub_coll": "E1", "data_type": "metagenomics", "External ID": "S1",
         "reads_filtered": 222.0, "reads_human": 22.0},
    ])
    cov = extract_clinical_covariates_per_event(meta, SCHEMA)
    assert cov["E1"]["reads_filtered"] == 222.0


# ------------------------------------------------------------------ cleaned covariates + flags
def test_cleaned_covariates_values_and_missing_flags():
    meta = _meta([
        {"site_sub_coll": "E1", "data_type": "metagenomics", "External ID": "S1",
         "consent_age": 30.0, "Age at diagnosis": 25.0, "sex": 1.0, "site_name": "MGH",
         "Antibiotics": 1.0, IMM: 0.0, "reads_filtered": 999.0, "reads_human": 5.0},
        {"site_sub_coll": "E2", "data_type": "metagenomics", "External ID": "S2",
         "sex": 0.0, "site_name": "  ", "Antibiotics": 0.0},
    ])
    cov = extract_clinical_covariates_per_event(meta, SCHEMA)
    a, b = cov["E1"], cov["E2"]
    for col in CLEANED_COLS:
        assert col in a and col in b, col
    assert a["consent_age"] == 30.0 and a["consent_age_is_missing"] == 0.0
    assert a["age_at_diagnosis"] == 25.0 and a["age_at_diagnosis_is_missing"] == 0.0
    assert a["Age at diagnosis"] == 25.0  # original column kept
    assert a["sex_male"] == 1.0 and a["sex_is_missing"] == 0.0
    assert a["site_name"] == "MGH" and a["site_name_is_missing"] == 0.0
    assert a["antibiotics"] == 1.0 and a["immunosuppressants"] == 0.0
    assert a["antibiotics_is_missing"] == 0.0 and a["immunosuppressants_is_missing"] == 0.0
    assert a["log_read_depth"] == pytest.approx(np.log10(1000.0))
    assert a["log_read_depth_is_missing"] == 0.0

    assert b["sex_male"] == 0.0 and b["sex_is_missing"] == 0.0
    # missing values stay NaN (never zero-filled) and are flagged 1.0
    for v, f in [("consent_age", "consent_age_is_missing"),
                 ("age_at_diagnosis", "age_at_diagnosis_is_missing"),
                 ("site_name", "site_name_is_missing"),
                 ("immunosuppressants", "immunosuppressants_is_missing"),
                 ("reads_filtered", "log_read_depth_is_missing"),
                 ("log_read_depth", "log_read_depth_is_missing")]:
        assert pd.isna(b[v]), v
        assert b[f] == 1.0, f
    assert b["antibiotics_is_missing"] == 0.0


# ------------------------------------------------------------------ c2 current table (synthetic)
def test_c2_current_table_assembly_synthetic():
    events = pd.DataFrame({
        "collection_event_id": ["E1", "E2", "E3"],
        "participant_id": ["A", "B", "C"],
        "diagnosis": ["CD", "UC", "nonIBD"],
        "is_ibd": [True, True, False],
        "visit_num": [1, 2, 3],
        "event_date": pd.to_datetime(["2015-01-01", "2015-02-01", "2015-03-01"]),
        "fc_value": [10.0, 99.0, 5.0],
        "mgx_sample_id": ["S1_P", "MSM5LLDM_P", "S3"],
    })
    cov = {
        "E1": {**clean_covariates({"consent_age": 30.0, "sex": 1.0}), "hbi": 4.0, "sccai": np.nan},
        "E2": {**clean_covariates({"consent_age": 40.0, "sex": 0.0}), "hbi": np.nan, "sccai": 2.0},
        "E3": {**clean_covariates({"consent_age": 50.0, "sex": 1.0}), "hbi": np.nan, "sccai": np.nan},
    }
    part_map = {"A": {"partition": "dev", "cv_fold": 3}, "B": {"partition": "test", "cv_fold": -1}}
    out = build_c2_current_fc_table(
        events, ["E1", "E2", "E3"], cov, part_map, excluded_zero_sum=["MSM5LLDM"]
    )
    assert len(out) == 3
    r = out.set_index("collection_event_id")
    assert r.loc["E2", "is_zero_sum_mgx_sample"] and not r.loc["E1", "is_zero_sum_mgx_sample"]
    assert r.loc["E1", "partition"] == "dev" and r.loc["E1", "cv_fold"] == 3
    assert r.loc["E3", "partition"] == "unassigned" and r.loc["E3", "cv_fold"] == -2
    assert r.loc["E1", "fc_log10"] == pytest.approx(np.log10(11.0))
    assert r.loc["E1", "clean_mgx_sample_id"] == "S1_P"
    assert r.loc["E1", "consent_age"] == 30.0
    assert pd.isna(r.loc["E3", "hbi"])  # no zero fill
    for c in ("collection_event_id participant_id diagnosis is_ibd partition cv_fold event_date "
              "visit_num mgx_sample_id clean_mgx_sample_id is_zero_sum_mgx_sample fc_value "
              "fc_log10 hbi sccai").split():
        assert c in out.columns, c


# ------------------------------------------------------------------ C2 builders read cleaned tables only
def test_c2_builders_take_no_metadata_path_and_reject_missing_inputs(tmp_path):
    import inspect
    from micro_trace.c2 import lme_signatures as ls

    assert "metadata_path" not in inspect.signature(ls.build_c2_current_fc_cohort).parameters
    assert not hasattr(ls, "_extract_metadata_covariates")
    with pytest.raises(FileNotFoundError):
        ls.build_c2_current_fc_cohort(tmp_path / "does_not_exist.csv")


def test_c2_current_builder_reads_cleaned_table(tmp_path):
    from micro_trace.c2.lme_signatures import build_c2_current_fc_cohort

    df = pd.DataFrame({
        "collection_event_id": ["E1", "E2", "E3", "E4"],
        "participant_id": ["A", "A", "B", "C"],
        "diagnosis": ["CD", "CD", "UC", "nonIBD"],
        "is_ibd": [True, True, True, False],
        "partition": ["dev", "dev", "dev", "test"],
        "cv_fold": [0, 0, 1, -1],
        "event_date": ["2015-02-01", "2015-01-01", "2015-01-01", "2015-01-01"],
        "visit_num": [2, 1, 1, 1],
        "is_zero_sum_mgx_sample": [False, False, True, False],
        "fc_log10": [1.0, 2.0, 3.0, 4.0],
        **{c: [0.0, 0.0, 0.0, 0.0] for c in CLEANED_C2 if c != "consent_age"},
        "consent_age": [30.0, 30.0, np.nan, 50.0],
        "consent_age_is_missing": [0.0, 0.0, 1.0, 0.0],
    })
    p = tmp_path / "c2_current_fc_cohort.csv"
    df.to_csv(p, index=False)
    out = build_c2_current_fc_cohort(p, dev_only=True)
    assert out["collection_event_id"].tolist() == ["E2", "E1"]  # sorted, zero-sum + test dropped
    assert out["target_fc_log10"].tolist() == [2.0, 1.0]
    assert build_c2_current_fc_cohort(p, dev_only=False)["participant_id"].nunique() == 2
    assert build_c2_current_fc_cohort(p, dev_only=False, ibd_only=True)["participant_id"].nunique() == 1
    # missing covariate stays NaN (no imputation in the builder)
    full = build_c2_current_fc_cohort(p, dev_only=False)
    assert full["consent_age"].isna().sum() == 0  # the NaN row was the zero-sum one (dropped)


def test_c2_future_builder_reads_cleaned_columns_only(tmp_path):
    from micro_trace.c2.lme_signatures import build_c2_future_fc_cohort

    consec = pd.DataFrame({
        "participant_id": ["A", "B"],
        "diagnosis": ["CD", "UC"],
        "is_ibd": [True, True],
        "index_collection_event": ["A_1", "B_1"],
        "index_mgx_sample_id": ["S1", "S2"],
        "index_date": ["2015-01-01"] * 2,
        "index_visit_num": [1, 1],
        "future_log10_fc_plus_1": [1.0, 2.0],
        "is_zero_sum_mgx_sample": [False, False],
        "partition": ["dev", "dev"],
        "consent_age": [30.0, np.nan],
        "consent_age_is_missing": [0.0, 1.0],
        "sex_male": [1.0, 0.0],
        "sex_is_missing": [0.0, 0.0],
        "antibiotics": [1.0, np.nan],
        "antibiotics_is_missing": [0.0, 1.0],
        "immunosuppressants": [0.0, 1.0],
        "immunosuppressants_is_missing": [0.0, 0.0],
        "age_at_diagnosis": [20.0, np.nan],
        "age_at_diagnosis_is_missing": [0.0, 1.0],
        "site_name": ["MGH", np.nan],
        "site_name_is_missing": [0.0, 1.0],
        "log_read_depth": [7.0, np.nan],
        "log_read_depth_is_missing": [0.0, 1.0],
    })
    store = pd.DataFrame({"collection_event_id": ["A_1", "B_1"], "clean_mgx_sample_id": ["S1", "S2"]})
    cp, sp = tmp_path / "consec.csv", tmp_path / "store.csv"
    consec.to_csv(cp, index=False)
    store.to_csv(sp, index=False)
    out = build_c2_future_fc_cohort(cp, sp, dev_only=True).sort_values("participant_id")
    assert out["sex_male"].tolist() == [1.0, 0.0]
    assert out["antibiotics"].iloc[0] == 1.0 and np.isnan(out["antibiotics"].iloc[1])
    assert out["antibiotics_is_missing"].tolist() == [0.0, 1.0]
    assert np.isnan(out["consent_age"].iloc[1])  # no zero imputation

    bad = consec.drop(columns=["sex_male"])
    bad.to_csv(cp, index=False)
    with pytest.raises(KeyError, match="sex_male"):
        build_c2_future_fc_cohort(cp, sp, dev_only=True)


# ------------------------------------------------------------------ real data (tmp_path build)
@pytest.fixture(scope="module")
def built(tmp_path_factory):
    out = tmp_path_factory.mktemp("t23_reports")
    summary = build_c1_cohorts(PKG_ROOT / "configs" / "c1_config.yaml", reports_dir=out)
    return out, summary


@pytest.mark.requires_raw_data
def test_real_cohort_has_cleaned_covariate_columns_and_flags(built):
    out, _ = built
    consec = pd.read_csv(out / "c1_cohort_consecutive_0d.csv", low_memory=False)
    for col in CLEANED_COLS + ["Age at diagnosis", "Antibiotics", IMM]:
        assert col in consec.columns, col
    for flag in [c for c in CLEANED_COLS if c.endswith("_is_missing")]:
        assert set(consec[flag].unique()) <= {0.0, 1.0}
    # flags agree with NaN-ness of the value
    assert (consec["consent_age_is_missing"] == consec["consent_age"].isna().astype(float)).all()
    assert (consec["log_read_depth_is_missing"] == consec["reads_filtered"].isna().astype(float)).all()
    ok = consec["reads_filtered"].notna()
    assert np.allclose(consec.loc[ok, "log_read_depth"], np.log10(consec.loc[ok, "reads_filtered"] + 1.0))


@pytest.mark.requires_raw_data
def test_real_c2_current_fc_cohort_counts(built):
    out, _ = built
    cur = pd.read_csv(out / "c2_current_fc_cohort.csv", low_memory=False)
    assert len(cur) == 503 and cur["participant_id"].nunique() == 95
    assert cur["collection_event_id"].is_unique
    for col in CLEANED_COLS + ["hbi", "sccai", "partition", "cv_fold", "fc_log10",
                               "is_zero_sum_mgx_sample", "clean_mgx_sample_id"]:
        assert col in cur.columns, col
    sel = cur[cur["is_ibd"] & (cur["partition"] == "dev") & ~cur["is_zero_sum_mgx_sample"]]
    assert len(sel) == 317 and sel["participant_id"].nunique() == 56
    assert sel[sel["diagnosis"] == "CD"].shape[0] == 196
    assert sel[sel["diagnosis"] == "UC"].shape[0] == 121


@pytest.mark.requires_raw_data
def test_real_demographics_json_schema_and_seal(built):
    out, summary = built
    path = out / "cohort_demographics_and_flow.json"
    assert Path(summary["paths"]["cohort_demographics_and_flow"]) == path
    text = path.read_text(encoding="utf-8")
    assert "NaN" not in text and "Infinity" not in text

    def _no_constants(c):
        raise ValueError(f"non-finite constant {c}")

    d = json.loads(text, parse_constant=_no_constants)
    assert d["created_by"] == "micro_trace.c1.cohort"
    assert d["fc_stats_partition"] == "dev"
    f = d["flow"]
    assert f["metadata_participants"] == 131
    assert f["participants_with_0d_mgx_fc_visit"] == 95
    assert f["participants_with_consecutive_pair"] == 93
    assert (f["dev_participants"], f["test_participants"]) == (75, 18)
    assert (f["ibd_dev_participants"], f["ibd_test_participants"]) == (56, 13)
    assert (f["pairs_total"], f["pairs_dev"], f["pairs_test"]) == (445, 371, 74)
    assert (f["ibd_dev_pairs"], f["ibd_test_pairs"]) == (286, 55)

    demo = d["demographics"]
    assert set(demo) == {"dev", "test"}
    for part in ("dev", "test"):
        assert set(demo[part]) == {"ibd", "all"}
        for pop in ("ibd", "all"):
            blk = demo[part][pop]
            for k in ("n_participants", "n_pairs", "by_diagnosis", "by_age_group", "by_sex", "by_site"):
                assert k in blk, (part, pop, k)
            assert sum(blk["by_age_group"].values()) == blk["n_participants"]
            assert sum(blk["by_sex"].values()) == blk["n_participants"]
            assert sum(blk["by_site"].values()) == blk["n_participants"]
    assert demo["dev"]["ibd"]["n_participants"] == 56 and demo["dev"]["ibd"]["n_pairs"] == 286

    # FC statistics exist for the development partition only
    assert set(d["fc_dev"]) == {"ibd", "all"}
    assert set(d["horizon_days_dev"]) == {"ibd", "all"}
    assert d["fc_dev"]["ibd"]["n_pairs"] == 286
    assert d["fc_dev"]["all"]["n_pairs"] == 371
    forbidden = [k for k in d if "test" in k and ("fc" in k or "median" in k or "iqr" in k)]
    assert forbidden == []
    for pop in ("ibd", "all"):
        assert not any(("fc" in k or "median" in k or "iqr" in k) for k in demo["test"][pop])
