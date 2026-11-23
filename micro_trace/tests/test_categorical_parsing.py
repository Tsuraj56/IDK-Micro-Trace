"""Tests for the shared schema_mapping.yaml-driven categorical parser (T-2.2, ledger I-016).

Never writes into micro_trace/reports/.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from micro_trace.c1.cohort import (
    build_c1_cohorts,
    build_categorical_parse_audit,
    load_categorical_maps,
    parse_categorical_series,
    read_categorical_raw_strings,
)

PKG_ROOT = Path(__file__).resolve().parents[1]
SCHEMA_PATH = PKG_ROOT / "configs" / "schema_mapping.yaml"
ABD = "Abdominal pain"
WELL = "General wellbeing"
BOWEL = "Bowel frequency during the day"
IMM = "Immunosuppressants (e.g. oral corticosteroids)"


@pytest.fixture(scope="module")
def maps():
    with open(SCHEMA_PATH, "r", encoding="utf-8") as f:
        return load_categorical_maps(yaml.safe_load(f))


# ---------------------------------------------------------------- load maps
def test_load_categorical_maps_missing_section_raises_keyerror():
    with pytest.raises(KeyError, match="categorical_maps"):
        load_categorical_maps({"identifiers": {}})


def test_load_categorical_maps_frozen_contract(maps):
    assert maps[BOWEL] == {
        "0 - 3": 0.0, "4 - 6": 1.0, "6-apr": 1.0, "7 - 9": 2.0, "9-jul": 2.0, ">9": 3.0,
    }
    assert maps[ABD] == {"none": 0.0, "mild": 1.0, "moderate": 2.0, "severe": 3.0}
    assert maps[WELL]["very well"] == 0.0 and maps[WELL]["terrible"] == 4.0
    assert maps[WELL]["slightly below par"] == 1.0 and maps[WELL]["very poor"] == 3.0
    assert maps["sex"] == {"male": 1.0, "female": 0.0}
    assert maps["Antibiotics"] == {"yes": 1.0, "no": 0.0}
    assert maps[IMM] == {"yes": 1.0, "no": 0.0}
    for m in maps.values():
        assert all(isinstance(v, float) for v in m.values())


# ---------------------------------------------------------------- parser
def test_parse_case_insensitive_trim_and_excel_dates(maps):
    s = pd.Series(["0 - 3", " 6-Apr ", "9-JUL", ">9", "7 - 9", "4 - 6"])
    out = parse_categorical_series(s, maps[BOWEL], BOWEL)
    assert out.dtype == np.float64
    assert out.tolist() == [0.0, 1.0, 2.0, 3.0, 2.0, 1.0]


def test_parse_none_is_a_real_answer_not_missing(maps):
    out = parse_categorical_series(pd.Series(["None", "none", "Mild", "SEVERE"]), maps[ABD], ABD)
    assert out.tolist() == [0.0, 0.0, 1.0, 3.0]


def test_parse_empty_and_whitespace_and_nan_become_nan(maps):
    s = pd.Series(["Mild", "", "   ", np.nan, None])
    out = parse_categorical_series(s, maps[ABD], ABD)
    assert out.iloc[0] == 1.0
    assert out.iloc[1:].isna().all()
    assert out.dtype == np.float64


def test_parse_numeric_passthrough_unchanged(maps):
    s = pd.Series([0.0, 2.0, np.nan, 3.0])
    out = parse_categorical_series(s, maps[ABD], ABD)
    pd.testing.assert_series_equal(out, s.astype(np.float64))
    ints = parse_categorical_series(pd.Series([1, 0, 1]), maps["sex"], "sex")
    assert ints.tolist() == [1.0, 0.0, 1.0] and ints.dtype == np.float64


def test_parse_mixed_object_bool_numeric_and_string(maps):
    s = pd.Series([True, "YES", 0.0, np.nan, "no"], dtype=object)
    out = parse_categorical_series(s, maps["Antibiotics"], "Antibiotics")
    assert out.iloc[:3].tolist() == [1.0, 1.0, 0.0]
    assert np.isnan(out.iloc[3])
    assert out.iloc[4] == 0.0


def test_parse_unmapped_value_raises_naming_column_and_values(maps):
    s = pd.Series(["Mild", "Crippling", "unknown"])
    with pytest.raises(ValueError) as exc:
        parse_categorical_series(s, maps[ABD], ABD)
    msg = str(exc.value)
    assert ABD in msg and "crippling" in msg and "unknown" in msg


def test_parse_preserves_index(maps):
    s = pd.Series(["Male", "Female"], index=[10, 20])
    out = parse_categorical_series(s, maps["sex"], "sex")
    assert out.index.tolist() == [10, 20]


# ---------------------------------------------------------------- raw read (I-016)
def _write_meta(tmp_path) -> Path:
    p = tmp_path / "meta.csv"
    p.write_text(
        "data_type,Abdominal pain,sex,fecalcal\n"
        "metagenomics,None,Male,10\n"
        "metagenomics,Mild,Female,NA\n"
        "serology,,Male,3.5\n"
        "metagenomics,None,Female,\n",
        encoding="utf-8",
    )
    return p


def test_default_pandas_read_loses_none_but_raw_read_does_not(tmp_path):
    p = _write_meta(tmp_path)
    default = pd.read_csv(p)
    assert default["Abdominal pain"].notna().sum() == 1  # the bug: "None" -> NaN
    raw = read_categorical_raw_strings(p, ["Abdominal pain", "sex"], extra_cols=["data_type"])
    assert raw["Abdominal pain"].tolist() == ["None", "Mild", "", "None"]
    assert all(isinstance(v, str) for c in raw.columns for v in raw[c])


def test_raw_read_missing_column_raises(tmp_path):
    p = _write_meta(tmp_path)
    with pytest.raises(KeyError, match="Not A Column"):
        read_categorical_raw_strings(p, ["Not A Column"], extra_cols=["data_type"])


# ---------------------------------------------------------------- audit
def test_audit_counts_scopes_unmapped_and_collisions(maps):
    raw = pd.DataFrame({
        "data_type": ["metagenomics", "metagenomics", "serology", "metagenomics", "metagenomics"],
        ABD: ["None", "Mild", "", "Weird", "None"],
        "sex": ["Male", "Female", "Male", "", "Female"],
    })
    sub = {ABD: maps[ABD], "sex": maps["sex"]}
    scopes = {
        "all_rows": pd.Series(True, index=raw.index),
        "metagenomics_rows": raw["data_type"] == "metagenomics",
    }
    audit = build_categorical_parse_audit(raw, sub, scopes)
    assert list(audit.columns) == [
        "column", "scope", "n_total", "n_non_null", "n_parsed", "n_nan",
        "n_unmapped", "unmapped_values", "n_default_na_collisions",
    ]
    assert len(audit) == 4
    a = audit[(audit["column"] == ABD) & (audit["scope"] == "all_rows")].iloc[0]
    assert (a.n_total, a.n_non_null, a.n_parsed, a.n_nan, a.n_unmapped) == (5, 4, 3, 1, 1)
    assert a.unmapped_values == "weird"
    assert a.n_default_na_collisions == 2  # the two "None" answers
    m = audit[(audit["column"] == ABD) & (audit["scope"] == "metagenomics_rows")].iloc[0]
    assert (m.n_total, m.n_non_null, m.n_parsed, m.n_nan, m.n_unmapped) == (4, 4, 3, 0, 1)
    s = audit[(audit["column"] == "sex") & (audit["scope"] == "all_rows")].iloc[0]
    assert (s.n_non_null, s.n_unmapped, s.n_default_na_collisions) == (4, 0, 0)


def test_audit_missing_column_raises(maps):
    raw = pd.DataFrame({"data_type": ["metagenomics"]})
    with pytest.raises(KeyError, match="Abdominal pain"):
        build_categorical_parse_audit(raw, {ABD: maps[ABD]}, {"all_rows": pd.Series(True, index=raw.index)})


# ---------------------------------------------------------------- full build (real data)
@pytest.mark.requires_raw_data
def test_cohort_build_writes_audit_and_numeric_codes(tmp_path):
    summary = build_c1_cohorts(PKG_ROOT / "configs" / "c1_config.yaml", reports_dir=tmp_path)
    assert summary["c1_cohort_consecutive_0d"]["n_pairs"] == 445

    audit_path = tmp_path / "data_quality" / "categorical_parse_audit.csv"
    assert audit_path.exists()
    audit = pd.read_csv(audit_path, keep_default_na=False)
    assert (audit["n_unmapped"] == 0).all()
    assert set(audit["scope"]) == {"all_rows", "metagenomics_rows"}

    def row(col, scope):
        return audit[(audit["column"] == col) & (audit["scope"] == scope)].iloc[0]

    assert row(ABD, "metagenomics_rows")["n_parsed"] == 719
    assert row(ABD, "all_rows")["n_parsed"] == 1044 + 895 + 250 + 35
    assert row(ABD, "all_rows")["n_default_na_collisions"] == 1044
    assert row(WELL, "all_rows")["n_parsed"] == 2224
    assert row(BOWEL, "all_rows")["n_parsed"] == 1338

    cohort = pd.read_csv(tmp_path / "c1_cohort_consecutive_0d.csv")
    for col in ("sex", BOWEL, ABD, WELL, "Antibiotics", IMM):
        assert pd.api.types.is_numeric_dtype(cohort[col]), col
    assert (cohort[ABD] == 0.0).any(), "'None' answers must survive as code 0"
