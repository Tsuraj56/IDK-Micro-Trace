"""T-4.1: RQ2a runner (Amendment 1 sections 5.1, 7 G-1, 11.2 P-2, 12 O-5) on synthetic data."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from micro_trace.c2.lme_signatures import benjamini_hochberg, fit_transform_clr_train_only
from micro_trace.c2.run_c2_v2 import OUTPUT_COLUMNS, attach_pathway_labels, run_rq2a_tables

N_P, N_V = 30, 4
SP = [f"k__Bacteria|g__G{i}|s__Sp{i}" for i in range(12)]
PW = [f"PWY-{c}: pathway {c}" for c in "ABCDEFGHIJ"]
GUILDS = {
    "guilds": {
        "guild_a": {"type": "taxonomic", "name": "A", "aggregation": "x", "members": [{"id": "Sp0"}, {"id": "Sp1"}]},
        "guild_b": {"type": "taxonomic", "name": "B", "aggregation": "x", "members": [{"id": "Sp2"}]},
        "fguild_rare": {"type": "functional", "name": "R", "aggregation": "x", "members": [{"id": "PWY-J"}]},
    },
    "derived_ratios": {"ratio_ab": {"numerator": "guild_a", "denominator": "guild_b", "pseudocount": 1e-5}},
}


def _synthetic(seed: int = 7):
    rng = np.random.default_rng(seed)
    n = N_P * N_V
    pid = np.repeat([f"P{i:02d}" for i in range(N_P)], N_V)
    ids = [f"S{i:03d}" for i in range(n)]
    dx = np.where(np.repeat(np.arange(N_P), N_V) % 2 == 0, "CD", "UC")
    cohort = pd.DataFrame({
        "participant_id": pid, KEY: ids, "diagnosis": dx,
        "site_name": np.repeat(np.where(np.arange(N_P) % 3 == 0, "Boston", "Cedars"), N_V),
        "consent_age": np.repeat(rng.uniform(20, 60, N_P), N_V),
        "sex_male": np.repeat((np.arange(N_P) % 2).astype(float), N_V),
        "log_read_depth": rng.normal(7, 0.3, n),
        "antibiotics": rng.integers(0, 2, n).astype(float),
        "immunosuppressants": rng.integers(0, 2, n).astype(float),
    })
    sp = rng.dirichlet(np.ones(12), n)
    sp[:, 11] = 0.0
    sp[: n // 2, 10] = 0.0  # prevalence 0.5
    sp[np.arange(n) % 40 != 0, 9] = 0.0  # prevalence 0.025 -> dropped
    sp = sp / sp.sum(axis=1, keepdims=True)
    pw = rng.dirichlet(np.ones(10), n)
    pw[np.arange(n) % 50 != 0, 9] = 0.0  # PWY-J rare -> dropped, guild rare dropped
    pw = pw / pw.sum(axis=1, keepdims=True)
    y = 0.8 * np.log(sp[:, 0] + 1e-6) + rng.normal(0, 0.5, n)
    cohort["target_fc_log10"] = y
    species = pd.DataFrame(sp, index=ids, columns=SP)
    pathways = pd.DataFrame(pw, index=ids, columns=PW)
    labels = pd.DataFrame({
        "pathway_id": [p.split(":")[0] for p in PW],
        "label": ["bacterial"] * 8 + ["non_bacterial_or_engineered", "range_unavailable"],
    })
    return cohort, species, pathways, labels


KEY = "clean_mgx_sample_id"


def test_retention_rule_and_half_min_pseudocount():
    ids = [f"s{i}" for i in range(10)]
    mat = pd.DataFrame(0.0, index=ids, columns=["a", "b", "c", "d"])
    mat["a"] = 0.25
    mat.loc[ids[:1], "b"] = 0.02  # prevalence 0.1 -> kept (>= 10%)
    mat.loc[ids[:3], "c"] = 0.4  # 0.3 kept
    mat["d"] = 0.0  # prevalence 0 dropped
    mat.loc[ids[5], "d"] = 0.0
    clr, _, kept, pc = fit_transform_clr_train_only(mat, ids, None, prevalence_threshold=0.10)
    assert kept == ["a", "b", "c"]
    assert pc == pytest.approx(0.5 * 0.02)
    np.testing.assert_allclose(clr.sum(axis=1).to_numpy(), 0.0, atol=1e-12)
    mat2 = mat.copy()
    mat2.loc[ids[0], "b"] = 0.0  # prevalence 0 now: dropped
    _, _, kept2, pc2 = fit_transform_clr_train_only(mat2, ids, None, prevalence_threshold=0.10)
    assert kept2 == ["a", "c"] and pc2 == pytest.approx(0.125)


def test_bh_is_per_family_and_runner_outputs(tmp_path):
    cohort, species, pathways, labels = _synthetic()
    out = tmp_path / "o"
    summary = run_rq2a_tables(cohort, species, pathways, labels, GUILDS, "ibd", out, n_jobs=1)
    df = pd.read_csv(out / "c2_lme_all.csv")
    assert list(df.columns) == OUTPUT_COLUMNS
    order = df["family"].map({"guild": 0, "species": 1, "pathway": 2}).to_list()
    assert order == sorted(order)
    for _, g in df.groupby("family"):
        assert g["feature"].is_monotonic_increasing
    assert set(df["family"]) == {"guild", "species", "pathway"}
    sm = json.loads((out / "c2_summary.json").read_text(encoding="utf-8"))
    assert sm == json.loads(json.dumps(sm))
    # dropped features: species Sp9 (rare), Sp11 (all zero); pathway PWY-J; guild fguild_rare
    tested = set(df["feature"])
    assert SP[9] not in tested and SP[11] not in tested and PW[9] not in tested
    assert "fguild_rare_log" not in tested
    assert sm["families"]["species"]["n_candidates"] == 12 and sm["families"]["species"]["n_retained"] == 10
    assert sm["families"]["pathway"]["n_retained"] == 9
    assert sm["families"]["guild"]["n_candidates"] == 4 and sm["families"]["guild"]["n_retained"] == 3
    assert {d["feature"] for d in sm["dropped_features"]["species"]} == {SP[9], SP[11]}
    # BH recomputed within each family on the tested rows only
    for fam, g in df.groupby("family"):
        usable = g["p_within"].notna()
        p = np.where(usable, g["p_within"], 1.0)
        q = benjamini_hochberg(p)
        np.testing.assert_allclose(g.loc[usable, "fdr_bh"], q[usable.to_numpy()], rtol=1e-12)
        assert sm["families"][fam]["n_tested"] == len(g)
    assert sm["cohort"]["visits"] == 120 and sm["cohort"]["participants"] == 30
    assert sm["sulfur_guild_prevalence"] == {}
    assert sm["pseudocounts"]["species"] > 0 and "created_at" in sm and sm["seed"] == 42


def test_every_pathway_row_labelled(tmp_path):
    cohort, species, pathways, labels = _synthetic()
    out = tmp_path / "o"
    run_rq2a_tables(cohort, species, pathways, labels, GUILDS, "ibd", out, n_jobs=1)
    df = pd.read_csv(out / "c2_lme_all.csv")
    pw = df[df["family"] == "pathway"]
    assert len(pw) == 9 and pw["pathway_label"].notna().all()
    assert pw.set_index("feature").loc[PW[8], "pathway_label"] == "non_bacterial_or_engineered"
    assert df[df["family"] != "pathway"]["pathway_label"].isna().all()
    with pytest.raises(ValueError, match="no frozen label"):
        attach_pathway_labels(pw[["feature"]], labels.iloc[:5])
    with pytest.raises(ValueError, match="no frozen label"):
        run_rq2a_tables(cohort, species, pathways, labels.iloc[:5], GUILDS, "ibd", tmp_path / "bad", n_jobs=1)


def test_sulfur_guild_reported_when_present(tmp_path):
    cohort, species, pathways, labels = _synthetic()
    guilds = json.loads(json.dumps(GUILDS))
    guilds["guilds"]["fguild_sulfur_h2s"] = guilds["guilds"].pop("fguild_rare")
    out = tmp_path / "o"
    sm = run_rq2a_tables(cohort, species, pathways, labels, guilds, "ibd", out, n_jobs=1)
    s = sm["sulfur_guild_prevalence"]["fguild_sulfur_h2s"]
    assert s["retained"] is False and s["prevalence"] < 0.10 and "insufficient prevalence" in s["note"]


def test_determinism_and_parallel_equals_serial(tmp_path):
    cohort, species, pathways, labels = _synthetic()
    sums = []
    for i, nj in enumerate((1, 2)):
        out = tmp_path / f"r{i}"
        sm = run_rq2a_tables(cohort, species, pathways, labels, GUILDS, "ibd", out, n_jobs=nj)
        sm.pop("created_at")
        sums.append(((out / "c2_lme_all.csv").read_bytes(), sm))
    assert sums[0][0] == sums[1][0]
    assert sums[0][1] == sums[1][1]
    j0 = json.loads((tmp_path / "r0" / "c2_summary.json").read_text(encoding="utf-8"))
    j1 = json.loads((tmp_path / "r1" / "c2_summary.json").read_text(encoding="utf-8"))
    j0.pop("created_at"), j1.pop("created_at")
    assert j0 == j1


def test_missing_cohort_sample_raises(tmp_path):
    cohort, species, pathways, labels = _synthetic()
    with pytest.raises(ValueError, match="missing from the species table"):
        run_rq2a_tables(cohort, species.iloc[1:], pathways, labels, GUILDS, "ibd", tmp_path / "x", n_jobs=1)
