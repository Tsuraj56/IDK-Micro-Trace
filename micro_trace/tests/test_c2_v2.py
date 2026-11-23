"""T-4.1: RQ2a runner (Amendment 1 sections 5.1, 7 G-1, 11.2 P-2, 12 O-5) on synthetic data."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from micro_trace.c2.lme_signatures import benjamini_hochberg, fit_transform_clr_train_only
from micro_trace.c2.run_c2_v2 import (
    FC_FLOOR,
    OUTPUT_COLUMNS,
    apply_fc_floor,
    attach_pathway_labels,
    fit_rq2a,
    label_primary_hits,
    make_halfsample_splits,
    multiplicative_replacement,
    run_loo,
    run_rq2a_tables,
    transform_family,
)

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


# ----------------------------------------------------------------------------- T-4.2 robustness


def test_multiplicative_replacement_toy():
    comp = pd.DataFrame([[0.5, 0.5, 0.0, 0.0], [0.2, 0.3, 0.1, 0.4], [0.7, 0.0, 0.3, 0.0]], columns=list("abcd"))
    out, delta = multiplicative_replacement(comp)
    assert delta == pytest.approx(0.65 * 0.1)
    np.testing.assert_allclose(out.sum(axis=1).to_numpy(), 1.0, atol=1e-12)
    assert (out.to_numpy()[comp.to_numpy() == 0.0] == delta).all()
    np.testing.assert_allclose(out.iloc[0, :2].to_numpy(), 0.5 * (1 - 2 * delta))
    np.testing.assert_allclose(out.iloc[1].to_numpy(), comp.iloc[1].to_numpy())  # no zeros: unchanged


def test_multiplicative_replacement_subcomposition_keeps_row_totals():
    # Retained matrix rows sum to < 1: scaling uses the row's closure constant c (Martin-Fernandez 2003).
    comp = pd.DataFrame([[0.3, 0.3, 0.0], [0.1, 0.2, 0.5]], columns=list("abc"))
    out, delta = multiplicative_replacement(comp)
    assert delta == pytest.approx(0.065)
    np.testing.assert_allclose(out.sum(axis=1).to_numpy(), comp.sum(axis=1).to_numpy(), atol=1e-12)
    np.testing.assert_allclose(out.iloc[0, :2].to_numpy(), 0.3 * (1 - delta / 0.6))


def test_transform_variants():
    cohort, species, _, _ = _synthetic()
    ids = cohort[KEY].tolist()
    t_pc, _, kept_pc, pc = transform_family(species, ids, "pc_1e-5")
    t_h, _, kept_h, _ = transform_family(species, ids, "half_min_clr")
    assert kept_pc == kept_h and pc == 1e-5
    np.testing.assert_allclose(t_pc.sum(axis=1).to_numpy(), 0.0, atol=1e-10)
    t_l, _, kept_l, _ = transform_family(species, ids, "log10")
    assert kept_l == kept_h
    np.testing.assert_allclose(t_l.to_numpy(), np.log10(species.loc[ids, kept_l].to_numpy() + 1e-6))
    t_m, _, _, _ = transform_family(species, ids, "mult_repl")
    np.testing.assert_allclose(t_m.sum(axis=1).to_numpy(), 0.0, atol=1e-10)
    with pytest.raises(ValueError, match="zero_handling"):
        transform_family(species, ids, "nope")


def test_fc_floor():
    cohort, _, _, _ = _synthetic()
    c = cohort.copy()
    lo = np.log10(15.6 + 1)
    c["target_fc_log10"] = np.where(np.arange(len(c)) % 2 == 0, np.log10(5.0 + 1), np.log10(100.0 + 1))
    out = apply_fc_floor(c)
    assert FC_FLOOR == 15.6
    np.testing.assert_allclose(out["target_fc_log10"][::2], lo)
    np.testing.assert_allclose(out["target_fc_log10"][1::2], np.log10(101.0))
    assert c["target_fc_log10"].iloc[0] == pytest.approx(np.log10(6.0))  # input untouched


def test_loo_refits_retention_on_reduced_cohort():
    cohort, species, pathways, labels = _synthetic()
    sp = species.copy()
    drop = cohort["participant_id"].iloc[0]
    # feature present only in the dropped participant's visits (4/120 = 3.3% -> dropped anyway) so use
    # a feature at exactly 12/120 = 10%: three participants' visits; dropping one makes it 8/116 < 10%
    first3 = cohort["participant_id"].isin(sorted(cohort["participant_id"].unique())[:3])
    sp[SP[5]] = np.where(sp.index.isin(cohort.loc[first3, KEY]), sp[SP[5]], 0.0)
    full, _, _ = fit_rq2a(cohort, sp, pathways, labels, GUILDS, "ibd", n_jobs=1)[:3]
    assert SP[5] in set(full["feature"])
    loo = run_loo(cohort, sp, pathways, labels, GUILDS, [drop], n_jobs=1)
    assert loo["dropped_participant"].eq(drop).all()
    assert SP[5] not in set(loo["feature"])  # retention refitted on the 29-participant cohort


def test_halfsample_splits_complementary_stratified():
    cohort, _, _, _ = _synthetic()
    sp = make_halfsample_splits(cohort, n_pairs=50, seed=42)
    assert set(sp.columns) >= {"pair", "half", "participant_id", "diagnosis"}
    parts = cohort.drop_duplicates("participant_id").set_index("participant_id")["diagnosis"]
    assert sp["pair"].nunique() == 50 and len(sp) == 50 * len(parts)
    for _, g in sp.groupby("pair"):
        a, b = g[g["half"] == "A"], g[g["half"] == "B"]
        assert set(a["participant_id"]).isdisjoint(b["participant_id"])
        assert set(a["participant_id"]) | set(b["participant_id"]) == set(parts.index)
        for dx in ("CD", "UC"):
            assert abs((a["diagnosis"] == dx).sum() - (b["diagnosis"] == dx).sum()) <= 1
    again = make_halfsample_splits(cohort, n_pairs=50, seed=42)
    pd.testing.assert_frame_equal(sp, again)
    assert not sp.equals(make_halfsample_splits(cohort, n_pairs=50, seed=1))


def _variant(rows):
    return pd.DataFrame(rows, columns=["family", "feature", "beta_within", "p_within", "fdr_bh"])


def _loo_grid(beta, fdr, n=3):
    return pd.DataFrame({
        "dropped_participant": [f"P{i}" for i in range(n)], "family": "species", "feature": "f",
        "beta_within": beta, "fdr_bh": fdr,
    })


def test_label_rule():
    primary = pd.DataFrame({"family": ["species"], "feature": ["f"], "beta_within": [0.5], "fdr_bh": [0.01]})
    good = _variant([("species", "f", 0.4, 0.001, 0.02)])
    ok = {"pc_1e-5": good, "mult_repl": good, "log10": good}
    lab = label_primary_hits(primary, ok, _loo_grid([0.4, 0.5, 0.45], [0.01, 0.02, 0.04]), 3)
    assert lab.loc[0, "label"] == "robust" and lab.loc[0, "failing_checks"] == ""
    # one variant fails FDR but passes unadjusted p
    weak = _variant([("species", "f", 0.4, 0.02, 0.2)])
    lab = label_primary_hits(primary, {**ok, "log10": weak}, _loo_grid([0.4] * 3, [0.01] * 3), 3)
    assert lab.loc[0, "label"] == "method_sensitive" and lab.loc[0, "failing_checks"] == "log10"
    assert bool(lab.loc[0, "p05_log10"]) is True and bool(lab.loc[0, "supported_log10"]) is False
    # LOO fails in one drop
    lab = label_primary_hits(primary, ok, _loo_grid([0.4, 0.5, 0.45], [0.01, 0.06, 0.01]), 3)
    assert lab.loc[0, "label"] == "method_sensitive" and lab.loc[0, "failing_checks"] == "loo"
    assert lab.loc[0, "loo_max_fdr"] == pytest.approx(0.06)
    # sign flip in a variant, and a missing variant row
    flip = _variant([("species", "f", -0.4, 0.001, 0.01)])
    lab = label_primary_hits(primary, {**ok, "mult_repl": flip, "pc_1e-5": _variant([])}, _loo_grid([0.4] * 3, [0.01] * 3), 3)
    assert lab.loc[0, "failing_checks"] == "pc_1e-5;mult_repl"
    # a drop in which the feature is not retained counts as failing
    lab = label_primary_hits(primary, ok, _loo_grid([0.4, 0.5, np.nan], [0.01, 0.01, np.nan]), 3)
    assert lab.loc[0, "failing_checks"] == "loo"


def test_primary_unchanged_by_refactor(tmp_path):
    cohort, species, pathways, labels = _synthetic()
    run_rq2a_tables(cohort, species, pathways, labels, GUILDS, "ibd", tmp_path / "a", n_jobs=1)
    res, _, _ = fit_rq2a(cohort, species, pathways, labels, GUILDS, "ibd", n_jobs=1)[:3]
    res.to_csv(tmp_path / "b.csv", index=False, lineterminator="\n")
    assert (tmp_path / "a" / "c2_lme_all.csv").read_bytes() == (tmp_path / "b.csv").read_bytes()


def test_failed_profile_excluded_from_its_family_only():
    cohort, species, pathways, labels = _synthetic()
    ids = cohort[KEY].tolist()
    sp = species.copy()
    pw = pathways.copy()
    sp.loc[ids[0]] = 0.0  # failed species profile only
    pw.loc[ids[1]] = 0.0  # failed pathway profile only
    pw.loc[ids[2]] = 0.0
    cohort = cohort.assign(is_zero_sum_mgx_sample=False)
    cohort.loc[cohort.index[5], "is_zero_sum_mgx_sample"] = True  # flagged but valid: stays
    res, fam, _, _ = fit_rq2a(cohort, sp, pw, labels, GUILDS, "ibd", n_jobs=1)
    assert fam["species"]["n_obs"] == 119 and fam["pathway"]["n_obs"] == 118
    assert fam["species"]["excluded_failed_profile_samples"] == [ids[0]]
    assert fam["pathway"]["excluded_failed_profile_samples"] == sorted([ids[1], ids[2]])
    assert fam["guild"]["n_obs_by_basis"] == {"species": 119, "pathway": 118}
    assert fam["species"]["n_participants"] == 30
    by = res.groupby("family")["n_obs"]
    assert by.max()["species"] == 119 and by.max()["pathway"] == 118
    g = res[res["family"] == "guild"].set_index("feature")
    assert g.loc["guild_a_log", "n_obs"] == 119 and g.loc["ratio_ab", "n_obs"] == 119
    assert fam["species"]["n_retained"] == 10  # prevalence recomputed on valid visits, same set here


def test_all_zero_profile_never_enters_retention():
    cohort, species, pathways, labels = _synthetic()
    ids = cohort[KEY].tolist()
    sp = species.copy()
    sp[SP[5]] = 0.0
    sp.loc[ids[:12], SP[5]] = 0.1  # 12/120 = 0.10 kept
    sp.loc[ids[0], SP[:]] = 0.0  # failed visit removes one positive: 11/119 < ... still >= 0.10? 11/119=0.092
    _, fam, dropped, _ = fit_rq2a(cohort, sp, pathways, labels, GUILDS, "ibd", n_jobs=1)
    assert SP[5] in {d["feature"] for d in dropped["species"]}


# ---------------------------------------------------------------------------------------------
# T-4.4: RQ2b scope record and RQ2c (Amendment 1 sections 5.3, 5.4, 11.2 P-5(c))
# ---------------------------------------------------------------------------------------------

import statsmodels.api as sm  # noqa: E402

from micro_trace.c2 import run_c2_v2 as r2  # noqa: E402


def _pairs(seed: int = 3, n_p: int = 24, shuffle: bool = False) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n_p):
        k = int(rng.integers(1, 6))
        for j in range(k):
            rows.append({
                "participant_id": f"P{i:02d}", "diagnosis": "CD" if i % 3 else "UC",
                "index_mgx_sample_id": f"S{i:02d}_{j}",
                "index_log10_fc_same_day": rng.normal(2.0, 0.5), "future_log10_fc_plus_1": rng.normal(2.0, 0.5),
                "elapsed_days": float(rng.integers(10, 120)),
                "site_name": ["Boston", "Cedars", "Emory"][i % 3] if i < n_p - 2 else "Rare",
                "log_read_depth": rng.normal(7, 0.3), "consent_age": 20.0 + i,
                "antibiotics": float(rng.integers(0, 2)), "immunosuppressants": float(rng.integers(0, 2)),
                "sex_male": float(i % 2),
            })
    df = pd.DataFrame(rows)
    if shuffle:
        df = df.sample(frac=1.0, random_state=1).reset_index(drop=True)
    return df


def _xy(df: pd.DataFrame, seed: int = 5):
    rng = np.random.default_rng(seed)
    return rng.normal(size=len(df)), (df["future_log10_fc_plus_1"] - df["index_log10_fc_same_day"]).to_numpy()


def test_rows_sorted_and_contiguous_even_for_unsorted_input():
    df = _pairs(shuffle=True)
    with pytest.raises(AssertionError):
        r2.assert_contiguous_clusters(df["participant_id"].to_numpy())
    out = r2.sort_pairs_by_participant(df)
    r2.assert_contiguous_clusters(out["participant_id"].to_numpy())
    assert out["participant_id"].is_monotonic_increasing and len(out) == len(df)
    with pytest.raises(AssertionError):
        r2.fit_gee_independence(np.zeros(len(df)), np.ones((len(df), 1)), df["participant_id"].to_numpy(), ["a"], "a")


def test_design_terms_standardisation_and_binary_floor():
    df = r2.sort_pairs_by_participant(_pairs())
    x, _ = _xy(df)
    X, names, dropped = r2.build_rq2c_design(df, x * 3.0 + 10.0, interaction=True)
    assert names[:5] == ["intercept", "feature_t", "y_index", "log1p_elapsed_days", "diagnosis_UC"]
    for c in ("log_read_depth", "antibiotics", "immunosuppressants", "consent_age", "sex_male", "feature_t:diagnosis_UC"):
        assert c in names
    xs = X[:, names.index("feature_t")]
    assert np.allclose(xs, (x * 3.0 + 10.0) / np.std(x * 3.0 + 10.0, ddof=1))  # divided by SD, not centred
    assert xs.mean() > 1.0
    assert np.allclose(X[:, names.index("feature_t:diagnosis_UC")], xs * X[:, names.index("diagnosis_UC")])
    # 'Rare' site: the last 2 participants only (< 3 non-zero participants) -> dropped and logged
    assert "site_Rare" not in names
    assert {"column": "site_Rare", "reason": "fewer_than_3_nonzero_participants"} in dropped
    assert "site_Cedars" in names and "site_Emory" in names  # drop_first: Boston is the reference


def test_missing_covariate_gets_indicator_not_zero():
    df = r2.sort_pairs_by_participant(_pairs())
    rows = [0, 3, 7, 11, 15]
    df.loc[rows, "log_read_depth"] = np.nan
    assert df.loc[rows, "participant_id"].nunique() >= 3
    x, _ = _xy(df)
    X, names, _ = r2.build_rq2c_design(df, x)
    assert "log_read_depth_is_missing" in names
    col = X[:, names.index("log_read_depth")]
    assert np.isfinite(col).all() and not (col[rows] == 0.0).any()
    df2 = df.copy()
    df2["log_read_depth"] = df2["log_read_depth"].fillna(7.0)
    assert "log_read_depth_is_missing" not in r2.build_rq2c_design(df2, x)[1]


def test_sparse_missing_indicator_dropped():
    df = r2.sort_pairs_by_participant(_pairs())
    first = df["participant_id"].iloc[0]
    df.loc[df["participant_id"] == first, "antibiotics"] = np.nan  # one participant only
    x, _ = _xy(df)
    _, names, dropped = r2.build_rq2c_design(df, x)
    assert "antibiotics_is_missing" not in names
    assert any(d["column"] == "antibiotics_is_missing" for d in dropped)


def test_bias_reduced_falls_back_to_robust_on_singular(monkeypatch):
    df = r2.sort_pairs_by_participant(_pairs())
    x, delta = _xy(df)
    X, names, _ = r2.build_rq2c_design(df, x)
    groups = df["participant_id"].to_numpy()
    ok = r2.fit_gee_independence(delta, X, groups, names, "feature_t")
    assert ok["cov_type_used"] == "bias_reduced" and ok["fallback_reason"] == ""

    def _singular(self, cov_naive):
        np.linalg.solve(np.zeros((2, 2)), np.ones(2))  # raises numpy.linalg.LinAlgError: Singular matrix

    monkeypatch.setattr(sm.GEE, "_bc_covmat", _singular)
    fb = r2.fit_gee_independence(delta, X, groups, names, "feature_t")
    assert fb["cov_type_used"] == "robust" and "singular" in fb["fallback_reason"]
    robust = sm.GEE(delta, X, groups=groups, family=sm.families.Gaussian(),
                    cov_struct=sm.cov_struct.Independence()).fit(cov_type="robust")
    assert fb["se"] == pytest.approx(float(robust.bse[names.index("feature_t")]))
    assert fb["coef"] == pytest.approx(ok["coef"])

    def _other(self, cov_naive):
        raise ValueError("not a singularity")

    monkeypatch.setattr(sm.GEE, "_bc_covmat", _other)
    with pytest.raises(ValueError):  # only LinAlgError is caught
        r2.fit_gee_independence(delta, X, groups, names, "feature_t")


def test_ols_equals_independence_gee_point_estimates():
    df = r2.sort_pairs_by_participant(_pairs())
    x, delta = _xy(df)
    for inter in (False, True):
        X, names, _ = r2.build_rq2c_design(df, x, interaction=inter)
        gee = sm.GEE(delta, X, groups=df["participant_id"].to_numpy(), family=sm.families.Gaussian(),
                     cov_struct=sm.cov_struct.Independence()).fit(cov_type="bias_reduced")
        np.testing.assert_allclose(r2.ols_coefficients(delta, X), np.asarray(gee.params), rtol=1e-8, atol=1e-10)
    f = r2._fit_rq2c_feature(df, x, delta)
    assert f["slope_cd"] == pytest.approx(f["gee_slope_cd"], abs=1e-10)
    assert f["slope_uc"] == pytest.approx(f["gee_slope_uc"], abs=1e-10)


def test_permutation_p_formula_and_participant_level_shuffle():
    r_perm = np.array([0.5, -0.9, 0.1, 0.9, -0.2])
    assert r2.permutation_pvalue(0.9, r_perm) == pytest.approx((1 + 2) / 6)  # |r| >= 0.9 counts ties
    assert r2.permutation_pvalue(-0.95, r_perm) == pytest.approx(1 / 6)
    assert r2.permutation_pvalue(0.0, r_perm) == pytest.approx(1.0)
    labels = np.array([0] * 7 + [1] * 5)
    perms = r2.permute_participant_labels(labels, 50, seed=42)
    assert perms.shape == (50, 12) and (perms.sum(axis=1) == 5).all()  # counts preserved
    assert not (perms == labels).all(axis=1).all()
    np.testing.assert_array_equal(perms, r2.permute_participant_labels(labels, 50, seed=42))
    df = r2.sort_pairs_by_participant(_pairs())  # all rows of a participant share the permuted label
    parts = df.drop_duplicates("participant_id")
    pidx = pd.Index(parts["participant_id"]).get_indexer(df["participant_id"])
    dx = r2.permute_participant_labels((parts["diagnosis"] == "UC").to_numpy(dtype=int), 3, seed=1)[:, pidx]
    for b in range(3):
        assert df.assign(d=dx[b]).groupby("participant_id")["d"].nunique().eq(1).all()


def test_cross_subtype_permutation_matches_direct_refit():
    df = r2.sort_pairs_by_participant(_pairs())
    parts = df.drop_duplicates("participant_id")
    pidx = pd.Index(parts["participant_id"]).get_indexer(df["participant_id"])
    dx0 = (parts["diagnosis"] == "UC").to_numpy(dtype=int)
    perms = r2.permute_participant_labels(dx0, 4, seed=9)
    designs = []
    for s in range(6):
        x, delta = _xy(df, seed=20 + s)
        f = r2._fit_rq2c_feature(df, x, delta)
        f["design"]["pidx"] = pidx
        designs.append(f["design"])
    r = r2.cross_subtype_permutation(designs, perms, chunk=3)
    direct = []
    for b in range(4):
        cd, uc = [], []
        for s in range(6):
            x, delta = _xy(df, seed=20 + s)
            d2 = df.assign(diagnosis=np.where(perms[b][pidx] == 1, "UC", "CD"))
            g = r2._fit_rq2c_feature(d2, x, delta)
            cd.append(g["slope_cd"])
            uc.append(g["slope_uc"])
        direct.append(np.corrcoef(cd, uc)[0, 1])
    np.testing.assert_allclose(r, direct, atol=1e-8)


def test_fit_rq2c_end_to_end_small():
    _, _, _, labels = _synthetic()
    df = r2.sort_pairs_by_participant(_pairs(n_p=30))
    ids = [f"S{i:03d}" for i in range(len(df))]
    df["index_mgx_sample_id"] = ids
    rng = np.random.default_rng(0)
    sp = pd.DataFrame(rng.dirichlet(np.ones(12), len(df)), index=ids, columns=SP)
    pw = pd.DataFrame(rng.dirichlet(np.ones(10), len(df)), index=ids, columns=PW)
    tables, _ = r2.build_rq2c_features(df, sp, pw, GUILDS)
    res = r2.fit_rq2c(df, tables, labels, n_jobs=1, n_perm=50)
    assert set(res["main"]["family"]) == {"species", "pathway", "guild"}
    assert res["main"]["fdr_bh"].between(0, 1).all() and res["interaction"]["fdr_bh"].between(0, 1).all()
    assert res["max_abs_ols_gee_diff"] < 1e-8
    assert 1 / 51 <= res["p_perm"] <= 1.0
    again = r2.fit_rq2c(df, tables, labels, n_jobs=1, n_perm=50)
    assert res["p_perm"] == again["p_perm"] and res["r_obs"] == again["r_obs"]
    pd.testing.assert_frame_equal(res["main"], again["main"])
    with pytest.raises(ValueError):
        r2.fit_rq2c(df, tables, labels, n_jobs=3, n_perm=5)


def test_rq2b_records_scope_and_raises_on_pathway_hits(tmp_path, monkeypatch):
    lme = pd.DataFrame({
        "family": ["pathway"] * 3 + ["species"], "feature": list("abcd"), "fdr_bh": [0.4, 0.9, 0.06, 0.001],
    })
    src = tmp_path / "c2_lme_all.csv"
    lme.to_csv(src, index=False)
    monkeypatch.setattr(r2, "resolve_project_paths", lambda cfg, strict=True: type("P", (), {"repo_root": tmp_path})())
    out = r2.run_rq2b(None, tmp_path / "rq2b", src)
    assert out["status"] == "not_run_no_qualifying_pathways" and out["n_rq2a_pathway_hits"] == 0
    saved = json.loads((tmp_path / "rq2b" / "c2_rq2b_summary.json").read_text(encoding="utf-8"))
    assert saved["stratified_data_read"] is False and saved["n_rq2a_pathway_hits"] == 0
    lme.loc[0, "fdr_bh"] = 0.01
    lme.to_csv(src, index=False)
    with pytest.raises(ValueError, match="pathway hit"):
        r2.run_rq2b(None, tmp_path / "rq2b2", src)
    lme[lme["family"] == "species"].to_csv(src, index=False)
    with pytest.raises(ValueError, match="no pathway rows"):
        r2.run_rq2b(None, tmp_path / "rq2b3", src)


# ---------------------------------------------------------------------------------------------
# T-4.5a: supplementary subgroup RQ2a (Amendment 1 section 5.5, P-5(c))
# ---------------------------------------------------------------------------------------------


def _three_group_cohort():
    cohort, species, pathways, labels = _synthetic()
    pids = sorted(cohort["participant_id"].unique())
    dx = {p: ("CD" if i % 3 == 0 else "UC" if i % 3 == 1 else "nonIBD") for i, p in enumerate(pids)}
    cohort["diagnosis"] = cohort["participant_id"].map(dx)
    nonibd = [p for p in pids if dx[p] == "nonIBD"]
    cohort["participant_id"] = cohort["participant_id"].replace({nonibd[0]: "H4009"})
    return cohort, species, pathways, labels


def test_subgroup_filter_and_h4009_exclusion():
    cohort, *_ = _three_group_cohort()
    cd = r2.subgroup_cohort(cohort, "CD")
    assert set(cd["diagnosis"]) == {"CD"} and len(cd) == int((cohort["diagnosis"] == "CD").sum())
    full = r2.subgroup_cohort(cohort, "nonIBD")
    sub = r2.subgroup_cohort(cohort, "nonIBD", ("H4009",))
    assert "H4009" in set(full["participant_id"]) and "H4009" not in set(sub["participant_id"])
    assert len(full) - len(sub) == int((full["participant_id"] == "H4009").sum())
    with pytest.raises(ValueError):
        r2.subgroup_cohort(cohort, "CD", ("H4009",))  # not a CD participant
    with pytest.raises(ValueError):
        r2.subgroup_cohort(cohort, "other")


def test_constant_diagnosis_dropped_and_supplement_outputs(tmp_path):
    cohort, species, pathways, labels = _three_group_cohort()
    prim = pd.DataFrame({"family": ["species"], "feature": [SP[0]]})
    out = tmp_path / "supp"
    s = r2.run_supplement_tables(cohort, species, pathways, labels, GUILDS, prim, out, n_jobs=1)
    assert s["status"] == "supplementary, no FDR-based claims" and s["seed"] == 42
    for stem in ("cd", "uc", "nonibd", "nonibd_minus_H4009"):
        assert (out / f"c2_lme_{stem}.csv").exists()
        assert "constant" in s["subgroups"][stem]["diagnosis_covariate"]
        res = pd.read_csv(out / f"c2_lme_{stem}.csv")
        assert not res["dropped_columns"].astype(str).str.contains("diagnosis").any()
        assert (res["population"] == stem).all()
    a, b = s["subgroups"]["nonibd"]["cohort"], s["subgroups"]["nonibd_minus_H4009"]["cohort"]
    assert a["participants"] - b["participants"] == 1 and a["visits"] - b["visits"] == N_V
    assert s["subgroups"]["cd"]["cohort"]["participants"] == 10
    assert s["subgroups"]["cd"]["primary_hits"][SP[0]]["retained"] is True
    again = r2.run_supplement_tables(cohort, species, pathways, labels, GUILDS, prim, tmp_path / "supp2", n_jobs=1)
    for stem in ("cd", "uc", "nonibd", "nonibd_minus_H4009"):
        assert (out / f"c2_lme_{stem}.csv").read_bytes() == (tmp_path / "supp2" / f"c2_lme_{stem}.csv").read_bytes()
    assert again["created_at"]
    with pytest.raises(ValueError):
        r2.run_supplement_tables(cohort, species, pathways, labels, GUILDS, prim, out, n_jobs=3)
