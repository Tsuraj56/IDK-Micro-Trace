"""T-2.3b: strict repo-root path helper, M1 study-site one-hot, ibd_only switch, visit-store covariates."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from micro_trace.c1.cohort import clean_covariates
from micro_trace.c1.features import C1FeaturePipeline, build_visit_trajectory_store
from micro_trace.loading import REPO_ROOT, ProjectPaths, resolve_project_paths, resolve_repo_path

PKG_ROOT = Path(__file__).resolve().parents[1]


# ------------------------------------------------------------------ path helper
def _write_cfg(tmp_path: Path, **overrides) -> Path:
    raw, proc, rep = tmp_path / "raw", tmp_path / "proc", tmp_path / "rep"
    for d in (raw, proc, rep):
        d.mkdir(exist_ok=True)
    schema = tmp_path / "schema.yaml"
    schema.write_text("identifiers: {}\n", encoding="utf-8")
    paths = {
        "raw_data_dir": str(raw),
        "processed_c1_dir": str(proc),
        "c1_reports_dir": str(rep),
        "schema_mapping_path": str(schema),
    }
    paths.update(overrides)
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml.safe_dump({"paths": paths}), encoding="utf-8")
    return cfg


def test_repo_root_is_package_derived():
    assert REPO_ROOT == PKG_ROOT.parent
    assert (REPO_ROOT / "micro_trace").is_dir()


@pytest.mark.requires_raw_data
def test_project_paths_resolve_from_any_cwd(tmp_path, monkeypatch):
    here = resolve_project_paths()
    monkeypatch.chdir(tmp_path)
    elsewhere = resolve_project_paths()
    assert isinstance(elsewhere, ProjectPaths)
    assert elsewhere == here
    assert here.config_path == PKG_ROOT / "configs" / "c1_config.yaml"
    assert here.raw_data_dir == REPO_ROOT / "DataSet" / "hmp2"
    assert here.c1_reports_dir == PKG_ROOT / "reports" / "c1"
    assert here.data_quality_dir == PKG_ROOT / "reports" / "data_quality"
    assert here.repo_root == REPO_ROOT


@pytest.mark.requires_raw_data
def test_relative_config_path_is_relative_to_repo_root_not_cwd(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    p = resolve_project_paths("micro_trace/configs/c1_config.yaml")
    assert p.config_path == PKG_ROOT / "configs" / "c1_config.yaml"
    with pytest.raises(FileNotFoundError):
        resolve_repo_path("configs/c1_config.yaml")  # would only exist relative to micro_trace/


def test_missing_config_raises(tmp_path):
    with pytest.raises(FileNotFoundError, match="nope.yaml"):
        resolve_project_paths(tmp_path / "nope.yaml")


@pytest.mark.parametrize("key", ["raw_data_dir", "processed_c1_dir", "c1_reports_dir", "schema_mapping_path"])
def test_missing_required_input_raises_strict_only(tmp_path, key):
    cfg = _write_cfg(tmp_path, **{key: str(tmp_path / "does_not_exist")})
    with pytest.raises(FileNotFoundError, match="does_not_exist"):
        resolve_project_paths(cfg)
    lenient = resolve_project_paths(cfg, strict=False)
    assert isinstance(lenient, ProjectPaths)


def test_missing_paths_key_raises(tmp_path):
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(yaml.safe_dump({"paths": {"raw_data_dir": str(tmp_path)}}), encoding="utf-8")
    with pytest.raises(KeyError, match="processed_c1_dir"):
        resolve_project_paths(cfg)


def test_resolve_existing_path_is_gone():
    import micro_trace.c1.cohort as cohort

    assert not hasattr(cohort, "resolve_existing_path")


# ------------------------------------------------------------------ M1 site one-hot / ibd_only
def _pairs(diagnoses, sites):
    n = len(diagnoses)
    return pd.DataFrame({
        "participant_id": [f"P{i}" for i in range(n)],
        "diagnosis": diagnoses,
        "site_name": sites,
        "index_log10_fc_same_day": np.linspace(1.0, 2.0, n),
        "elapsed_days": 14,
        "consent_age": 30.0,
        "Age at diagnosis": 20.0,
        "sex": "Male",
        "hbi": 3.0,
        "sccai": 2.0,
        "Bowel frequency during the day": 3.0,
        "Abdominal pain": "Mild",
        "General wellbeing": "Generally well",
        "Antibiotics": "No",
        "Immunosuppressants (e.g. oral corticosteroids)": "No",
        "reads_filtered": 1e7,
        "reads_human": 1e5,
    })


def _fit_m1(train, **kw):
    pipe = C1FeaturePipeline(arm="M1", **kw)
    pipe.fit(train, pd.DataFrame(), {})
    return pipe


def _col(X, names, name):
    return X[:, names.index(name)]


def test_site_onehot_fitted_on_train_only():
    train = _pairs(["CD", "UC", "CD"], ["Cedars-Sinai", "MGH Pediatrics", "Cedars-Sinai"])
    pipe = _fit_m1(train)
    assert pipe.site_categories_ == ["Cedars-Sinai", "MGH Pediatrics"]

    ev = _pairs(["CD", "UC", "CD"], ["Cedars-Sinai", "Emory", "MGH Pediatrics"])
    X, names = pipe.transform(ev, pd.DataFrame(), {})
    _, tr_names = pipe.transform(train, pd.DataFrame(), {})
    assert names == tr_names
    site_names = [n for n in names if n.startswith("site_")]
    assert site_names == ["site_cedars_sinai", "site_mgh_pediatrics", "site_unknown_or_missing"]
    assert names[-3:] == site_names  # site block closes the M1 block
    assert not any("emory" in n for n in names)  # eval-only site adds no column
    np.testing.assert_array_equal(_col(X, names, "site_unknown_or_missing"), [0.0, 1.0, 0.0])
    np.testing.assert_array_equal(_col(X, names, "site_cedars_sinai"), [1.0, 0.0, 0.0])
    np.testing.assert_array_equal(_col(X, names, "site_mgh_pediatrics"), [0.0, 0.0, 1.0])


def test_missing_site_maps_to_unknown_flag():
    pipe = _fit_m1(_pairs(["CD", "UC"], ["Cedars-Sinai", "Cedars-Sinai"]))
    ev = _pairs(["CD", "UC", "CD"], [np.nan, "  ", "Cedars-Sinai"])
    X, names = pipe.transform(ev, pd.DataFrame(), {})
    np.testing.assert_array_equal(_col(X, names, "site_unknown_or_missing"), [1.0, 1.0, 0.0])
    np.testing.assert_array_equal(_col(X, names, "site_cedars_sinai"), [0.0, 0.0, 1.0])


def test_site_categories_change_only_with_training_rows():
    a = _fit_m1(_pairs(["CD", "UC"], ["Cedars-Sinai", "MGH"]))
    b = _fit_m1(_pairs(["CD", "UC", "CD"], ["Cedars-Sinai", "MGH", "Emory"]))
    assert a.site_categories_ == ["Cedars-Sinai", "MGH"]
    assert b.site_categories_ == ["Cedars-Sinai", "Emory", "MGH"]


def test_ibd_only_drops_nonibd_indicator_and_rejects_nonibd_training():
    train = _pairs(["CD", "UC"], ["A", "B"])
    pipe = _fit_m1(train)  # default ibd_only=True
    assert pipe.ibd_only is True
    _, names = pipe.transform(train, pd.DataFrame(), {})
    assert "diagnosis_CD" in names and "diagnosis_UC" in names
    assert "diagnosis_nonIBD" not in names

    with pytest.raises(ValueError, match="non-IBD"):
        _fit_m1(_pairs(["CD", "nonIBD"], ["A", "B"]))


def test_ibd_only_false_keeps_nonibd_indicator():
    train = _pairs(["CD", "nonIBD", "UC"], ["A", "B", "A"])
    pipe = _fit_m1(train, ibd_only=False)
    X, names = pipe.transform(train, pd.DataFrame(), {})
    assert names.index("diagnosis_nonIBD") == names.index("diagnosis_UC") + 1
    np.testing.assert_array_equal(_col(X, names, "diagnosis_nonIBD"), [0.0, 1.0, 0.0])


# ------------------------------------------------------------------ visit store covariates
def test_visit_store_carries_cleaned_covariates():
    schema_cfg = {
        "identifiers": {
            "participant_id": "participant_id",
            "sample_id": "External ID",
            "collection_event_id": "site_sub_coll",
            "visit_id": "visit_num",
            "week_num": "week_num",
            "data_type": "data_type",
        },
        "dates": {"receipt_date": "date_of_receipt"},
        "clinical": {"disease_subtype": "diagnosis", "ibd_subtypes": ["CD", "UC"]},
        "outcomes": {"fc_primary": "fecalcal", "fc_secondary": "fecalcal"},
    }
    imm = "Immunosuppressants (e.g. oral corticosteroids)"
    base = {"participant_id": "P1", "data_type": "metagenomics", "diagnosis": "CD"}
    meta = pd.DataFrame([
        # event E1: primary + technical replicate with different read counts
        {**base, "site_sub_coll": "E1", "External ID": "S1", "visit_num": 1, "week_num": 0,
         "date_of_receipt": "2015-01-01", "fecalcal": 50.0, "consent_age": 30.0, "Age at diagnosis": 20.0,
         "sex": "Male", "site_name": " Cedars-Sinai ", "Antibiotics": "No", imm: "Yes",
         "reads_filtered": 1e7, "reads_human": 1e5},
        {**base, "site_sub_coll": "E1", "External ID": "S1_TR", "visit_num": 1, "week_num": 0,
         "date_of_receipt": "2015-01-01", "fecalcal": 50.0, "consent_age": 30.0, "Age at diagnosis": 20.0,
         "sex": "Male", "site_name": " Cedars-Sinai ", "Antibiotics": "No", imm: "Yes",
         "reads_filtered": 5.0, "reads_human": 1.0},
        # event E2: every covariate missing
        {**base, "site_sub_coll": "E2", "External ID": "S2", "visit_num": 2, "week_num": 2,
         "date_of_receipt": "2015-01-15", "fecalcal": 80.0, "consent_age": np.nan, "Age at diagnosis": np.nan,
         "sex": np.nan, "site_name": np.nan, "Antibiotics": np.nan, imm: np.nan,
         "reads_filtered": np.nan, "reads_human": np.nan},
    ])
    store = build_visit_trajectory_store(meta, {}, schema_cfg).set_index("collection_event_id")

    expected_e1 = clean_covariates({
        "consent_age": 30.0, "Age at diagnosis": 20.0, "sex": 1.0, "site_name": "Cedars-Sinai",
        "Antibiotics": 0.0, imm: 1.0, "reads_filtered": 1e7, "reads_human": 1e5,
    })
    expected_e2 = clean_covariates({})
    assert set(expected_e1) <= set(store.columns)
    for name, val in expected_e1.items():
        got = store.loc["E1", name]
        assert (got == val) or (pd.isna(got) and pd.isna(val)), name
    for name, val in expected_e2.items():
        got = store.loc["E2", name]
        assert (got == val) or (pd.isna(got) and pd.isna(val)), name
    assert store.loc["E1", "reads_filtered"] == 1e7  # primary sample, not the _TR replicate
    assert store.loc["E2", "log_read_depth_is_missing"] == 1.0
    assert pd.isna(store.loc["E2", "log_read_depth"])  # never imputed


def test_fit_without_site_name_column_raises():
    train = _pairs(["CD", "UC"], ["A", "B"]).drop(columns=["site_name"])
    with pytest.raises(ValueError, match="site_name"):
        _fit_m1(train)
