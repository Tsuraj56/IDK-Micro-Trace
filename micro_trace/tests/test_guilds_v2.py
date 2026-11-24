"""Tests for the frozen v2 guild allowlist (Protocol Amendment 1 section 7, ADR-017)."""

from __future__ import annotations

import copy
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from micro_trace.c1 import features as F
from micro_trace.c1.features import (
    compute_guilds,
    guild_feature_columns,
    load_guilds_v2,
    match_guild_members,
    pathway_token,
    species_token,
)
from micro_trace.loading import DEFAULT_C1_CONFIG, REPO_ROOT, resolve_project_paths, resolve_repo_path

AMENDMENT = REPO_ROOT / "docs" / "MICRO_TRACE_Protocol_Amendment_1.md"
GUILD_ORDER = [
    "guild_scfa_butyrate",
    "guild_pathobiont",
    "fguild_scfa_butanoate",
    "fguild_sulfur_h2s",
    "fguild_oxidative_stress",
    "fguild_mucin_hexuronide",
    "fguild_lps_enterobacterial",
]
GUILD_SIZES = [16, 13, 7, 1, 1, 6, 4]


def _config_guild_path() -> Path:
    cfg = yaml.safe_load(DEFAULT_C1_CONFIG.read_text(encoding="utf-8"))
    return resolve_repo_path(cfg["paths"]["guilds_v2_path"], strict=True)


@pytest.fixture(scope="module")
def guilds() -> dict:
    return load_guilds_v2(_config_guild_path())


def _amendment_members() -> dict[str, list[str]]:
    """Parse the member IDs per guild out of Amendment 1 section 7.2 (guild order preserved)."""
    text = AMENDMENT.read_text(encoding="utf-8")
    sec = text[text.index("### 7.2"): text.index("### 7.3")]
    out: dict[str, list[str]] = {}
    cur = None
    for line in sec.splitlines():
        m = re.match(r"#### `(\w+)`", line)
        if m and not m.group(1).startswith("Derived"):
            cur = m.group(1)
            out[cur] = []
            continue
        m = re.match(r"  - `([^`]+)`;", line)
        if m and cur is not None:
            out[cur].append(m.group(1))
    return out


# ---------------------------------------------------------------- YAML == Amendment
def test_yaml_equals_amendment_section_7_2(guilds):
    amend = _amendment_members()
    assert list(amend) == GUILD_ORDER
    assert [len(v) for v in amend.values()] == GUILD_SIZES
    assert sum(len(v) for v in amend.values()) == 48
    assert list(guilds["guilds"]) == GUILD_ORDER
    got = {gid: [m["id"] for m in g["members"]] for gid, g in guilds["guilds"].items()}
    assert got == amend


def test_yaml_schema_fields(guilds):
    assert guilds["schema_version"] == 2
    for gid, g in guilds["guilds"].items():
        assert g["aggregation"] == "sum_then_log10"
        assert g["type"] == ("taxonomic" if not gid.startswith("fguild") else "functional")
        assert g["name"]
        assert all(m["citation"] for m in g["members"])
    ratio = guilds["derived_ratios"]["guild_protective_vs_pathobiont_logratio"]
    assert ratio == {"numerator": "guild_scfa_butyrate", "denominator": "guild_pathobiont", "pseudocount": 1.0e-5}


def test_config_points_at_guild_yaml():
    cfg = yaml.safe_load(DEFAULT_C1_CONFIG.read_text(encoding="utf-8"))
    assert cfg["paths"]["guilds_v2_path"] == "micro_trace/configs/guilds_v2.yaml"
    assert cfg["analysis"]["ibd_only_primary"] is True
    assert _config_guild_path().is_file()


def test_guild_feature_columns_order(guilds):
    assert guild_feature_columns(guilds) == [f"{g}_log" for g in GUILD_ORDER] + [
        "guild_protective_vs_pathobiont_logratio"
    ]


def test_no_hardcoded_guild_lists_left():
    assert not hasattr(F, "TAXONOMIC_GUILDS")
    assert not hasattr(F, "FUNCTIONAL_GUILDS")
    assert not hasattr(F, "match_guild_features")


def test_c2_guild_cols_derived_from_yaml(guilds):
    from micro_trace.c2.lme_signatures import GUILD_FEATURE_COLS

    assert GUILD_FEATURE_COLS == guild_feature_columns(guilds) + ["shannon_species", "simpson_species", "species_richness"]


# ---------------------------------------------------------------- validation
def _write(tmp_path, cfg) -> Path:
    p = tmp_path / "g.yaml"
    p.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    return p


def test_load_rejects_unknown_top_level_key(guilds, tmp_path):
    bad = copy.deepcopy(guilds)
    bad["extra"] = 1
    with pytest.raises(ValueError, match="extra"):
        load_guilds_v2(_write(tmp_path, bad))


def test_load_rejects_unknown_guild_key(guilds, tmp_path):
    bad = copy.deepcopy(guilds)
    bad["guilds"]["guild_pathobiont"]["keywords"] = ["x"]
    with pytest.raises(ValueError, match="keywords"):
        load_guilds_v2(_write(tmp_path, bad))


def test_load_rejects_duplicate_member(guilds, tmp_path):
    bad = copy.deepcopy(guilds)
    bad["guilds"]["guild_pathobiont"]["members"].append(dict(bad["guilds"]["guild_pathobiont"]["members"][0]))
    with pytest.raises(ValueError, match="uplicate"):
        load_guilds_v2(_write(tmp_path, bad))


def test_load_rejects_other_aggregation(guilds, tmp_path):
    bad = copy.deepcopy(guilds)
    bad["guilds"]["guild_pathobiont"]["aggregation"] = "mean"
    with pytest.raises(ValueError, match="sum_then_log10"):
        load_guilds_v2(_write(tmp_path, bad))


def test_load_rejects_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_guilds_v2(tmp_path / "nope.yaml")


def test_load_rejects_ratio_with_unknown_guild(guilds, tmp_path):
    bad = copy.deepcopy(guilds)
    bad["derived_ratios"]["guild_protective_vs_pathobiont_logratio"]["numerator"] = "nope"
    with pytest.raises(ValueError, match="nope"):
        load_guilds_v2(_write(tmp_path, bad))


# ---------------------------------------------------------------- token parsers
def test_species_token_real_format():
    col = "k__Bacteria|p__Firmicutes|c__Clostridia|o__Clostridiales|f__Ruminococcaceae|g__Faecalibacterium|s__Faecalibacterium_prausnitzii"
    assert species_token(col) == "Faecalibacterium_prausnitzii"
    assert species_token(" k__Bacteria|s__Roseburia_intestinalis  ") == "Roseburia_intestinalis"


def test_pathway_token_real_format():
    assert pathway_token("PWY-5676: acetyl-CoA fermentation to butanoate II") == "PWY-5676"
    assert pathway_token("  PWY-4041: γ-glutamyl cycle: x") == "PWY-4041"
    assert pathway_token("UNMAPPED") == "UNMAPPED"


# ---------------------------------------------------------------- exact matching
def _tiny_guilds():
    return {
        "schema_version": 2,
        "aggregation_definition": "sum_then_log10 = log10(sum_relab_0_to_1 + 1e-6)",
        "guilds": {
            "guild_scfa_butyrate": {
                "type": "taxonomic", "name": "P", "aggregation": "sum_then_log10",
                "members": [{"id": "Roseburia_intestinalis", "citation": "c"},
                            {"id": "Eubacterium_rectale", "citation": "c"}],
            },
            "guild_pathobiont": {
                "type": "taxonomic", "name": "B", "aggregation": "sum_then_log10",
                "members": [{"id": "Escherichia_coli", "citation": "c"}],
            },
            "fguild_x": {
                "type": "functional", "name": "X", "aggregation": "sum_then_log10",
                "members": [{"id": "PWY-5676", "citation": "c"}],
            },
        },
        "derived_ratios": {
            "guild_protective_vs_pathobiont_logratio": {
                "numerator": "guild_scfa_butyrate", "denominator": "guild_pathobiont", "pseudocount": 1.0e-5,
            }
        },
    }


def _sp(name: str) -> str:
    return f"k__Bacteria|g__X|s__{name}"


def test_exact_matching_rejects_longer_names():
    g = _tiny_guilds()["guilds"]["guild_scfa_butyrate"]
    cols = [_sp("Roseburia_intestinalis_CAG_123"), _sp("Roseburia_intestinalis"), _sp("Roseburia_hominis")]
    assert match_guild_members(cols, g, "species") == [_sp("Roseburia_intestinalis")]


def test_pathway_matching_is_exact_id():
    g = _tiny_guilds()["guilds"]["fguild_x"]
    cols = ["PWY-5676: acetyl-CoA fermentation to butanoate II", "PWY-56760: other", "XPWY-5676: other"]
    assert match_guild_members(cols, g, "pathway") == [cols[0]]


def test_zero_match_gate_raises():
    g = _tiny_guilds()["guilds"]["guild_pathobiont"]
    with pytest.raises(ValueError, match="guild_pathobiont|0 matched|no match"):
        match_guild_members([_sp("Roseburia_hominis")], g, "species")


def test_bad_kind_raises():
    g = _tiny_guilds()["guilds"]["guild_pathobiont"]
    with pytest.raises(ValueError, match="kind"):
        match_guild_members([_sp("Escherichia_coli")], g, "genus")


# ---------------------------------------------------------------- arithmetic
def test_aggregation_and_ratio_arithmetic():
    cfg = _tiny_guilds()
    sp = pd.DataFrame(
        {
            _sp("Roseburia_intestinalis"): [0.30, 0.0],
            _sp("Eubacterium_rectale"): [0.10, 0.0],
            _sp("Escherichia_coli"): [0.05, 0.2],
            _sp("Other_species"): [0.55, 0.8],
        },
        index=["S1", "S2"],
    )
    pw = pd.DataFrame(
        {"PWY-5676: acetyl-CoA fermentation to butanoate II": [0.002, 0.0], "PWY-1: z": [0.9, 1.0]},
        index=["S1", "S2"],
    )
    out = compute_guilds(sp, pw, cfg)
    assert np.isclose(out.loc["S1", "guild_scfa_butyrate_relab"], 0.40)
    assert np.isclose(out.loc["S1", "guild_scfa_butyrate_log"], np.log10(0.40 + 1e-6))
    assert np.isclose(out.loc["S2", "guild_scfa_butyrate_log"], np.log10(1e-6))
    assert np.isclose(out.loc["S1", "guild_pathobiont_log"], np.log10(0.05 + 1e-6))
    assert np.isclose(out.loc["S1", "fguild_x_log"], np.log10(0.002 + 1e-6))
    assert np.isclose(
        out.loc["S1", "guild_protective_vs_pathobiont_logratio"], np.log10((0.40 + 1e-5) / (0.05 + 1e-5))
    )
    assert np.isclose(
        out.loc["S2", "guild_protective_vs_pathobiont_logratio"], np.log10((0.0 + 1e-5) / (0.2 + 1e-5))
    )
    assert list(out.columns) == [
        "guild_scfa_butyrate_relab", "guild_scfa_butyrate_log",
        "guild_pathobiont_relab", "guild_pathobiont_log",
        "fguild_x_relab", "fguild_x_log",
        "guild_protective_vs_pathobiont_logratio",
    ]


def test_compute_guilds_empty_table_with_unmatched_guild_raises():
    cfg = _tiny_guilds()
    with pytest.raises(ValueError):
        compute_guilds(pd.DataFrame(index=["S1"]), pd.DataFrame(index=["S1"]), cfg)


# ---------------------------------------------------------------- real HMP2 tables
@pytest.mark.requires_raw_data
def test_real_hmp2_every_member_matches_exactly_one_feature(guilds):
    paths = resolve_project_paths(strict=True)
    sp_cols = list(pd.read_csv(paths.processed_c1_dir / "species_relab.csv.gz", index_col=0, nrows=0).columns)
    pw_cols = list(pd.read_csv(paths.processed_c1_dir / "pathways_unstrat_relab.csv.gz", index_col=0, nrows=0).columns)
    n_members = 0
    for gid, g in guilds["guilds"].items():
        kind = "species" if g["type"] == "taxonomic" else "pathway"
        cols = sp_cols if kind == "species" else pw_cols
        matched = match_guild_members(cols, g, kind)  # raises when the guild has 0 matches
        assert len(matched) >= 1, gid
        tok = species_token if kind == "species" else pathway_token
        for m in g["members"]:
            hits = [c for c in cols if tok(c) == m["id"]]
            assert len(hits) == 1, f"{gid}:{m['id']} matched {len(hits)} features"
            n_members += 1
        assert len(matched) == len(g["members"]), gid
    assert n_members == 48


def test_guild_config_path_needs_no_raw_data(monkeypatch):
    """A clean clone has no DataSet/ folder; the guild config lookup must not require it (Phase 9, I-048)."""
    from micro_trace.c1 import features as F
    real = F.resolve_project_paths

    def guarded(cfg_path=None, strict=True):
        if strict:
            raise FileNotFoundError("raw data is absent in a clean clone")
        return real(cfg_path, strict=False)

    monkeypatch.setattr(F, "resolve_project_paths", guarded)
    assert F.guilds_v2_path_from_config(None).name == "guilds_v2.yaml"
