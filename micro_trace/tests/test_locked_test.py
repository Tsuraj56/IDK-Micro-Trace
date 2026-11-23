"""Synthetic-only tests of the Phase 6 locked scorer (no real cohort data, no test outcomes).

A fake repository layout is built in `tmp_path`; every loader that could touch the cohort is monkeypatched.
The approval file written here lives in the synthetic tree only.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import pytest
from sklearn.linear_model import LinearRegression

from micro_trace.c1.run_c1_v2 import fit_predict_baseline
from micro_trace.c2.lme_signatures import fit_lme_single_feature
from micro_trace.evaluation import freeze, run_locked_test as rlt
from micro_trace.evaluation.freeze import FittedMember, SigmaArtifact

SEED = 42


class StubPipe:
    """Stands in for a fitted C1FeaturePipeline: one feature = the index FC."""

    def transform(self, pairs, visit_store, omics, standardize=False):
        return pairs[["index_log10_fc_same_day"]].to_numpy(dtype=float), ["index_fc"]


# ------------------------------------------------------------------------------
# synthetic data
# ------------------------------------------------------------------------------

def make_pairs(prefix: str, n_part: int, per: int, seed: int, dx: tuple[str, ...] = ("CD", "UC")) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(n_part):
        pid = f"{prefix}{p:02d}"
        for k in range(per):
            yi = rng.uniform(0.5, 2.5)
            yn = 0.6 * yi + 0.5 + rng.normal(0, 0.3)
            rows.append({
                "pair_id": f"{pid}__{k}", "participant_id": pid, "index_log10_fc_same_day": yi,
                "future_log10_fc_plus_1": yn, "elapsed_days": int(rng.integers(20, 90)),
                "diagnosis": dx[p % len(dx)], "consent_age": 20.0 + p, "site_name": f"S{p % 2}",
                "index_fc_same_day": 10 ** yi - 1, "future_fc": 10 ** yn - 1,
            })
    return pd.DataFrame(rows)


def platt_rows(dev: pd.DataFrame, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    parts = []
    for model in freeze.PLATT_MODELS:
        for t in freeze.PLATT_TARGETS:
            p = rng.uniform(0.02, 0.98, len(dev))
            parts.append(pd.DataFrame({"model_id": model, "target": t, "pair_id": dev["pair_id"].to_numpy(),
                                       "p_raw": p, "y_binary": (rng.uniform(size=len(dev)) < p).astype(int)}))
    return pd.concat(parts, ignore_index=True)


C2_SPEC = {
    "population": "ibd", "n_dev_participants": 56, "transform": "half_min_positive_clr",
    "families": {
        "guild": {"retained_features": ["g1_log"], "pseudocount": None,
                  "dev": {"g1_log": {"beta_within": 0.1, "fdr_bh": 0.5, "status": "ok"}}},
        "species": {"retained_features": ["S1", "S2", "S3"], "pseudocount": 0.01,
                    "dev": {"S1": {"beta_within": 0.2, "fdr_bh": 0.01, "status": "ok"},
                            "S2": {"beta_within": -0.1, "fdr_bh": 0.4, "status": "ok"},
                            "S3": {"beta_within": 0.05, "fdr_bh": 0.9, "status": "ok"}}},
        "pathway": {"retained_features": ["P1", "P2"], "pseudocount": 0.01,
                    "dev": {"P1": {"beta_within": 0.3, "fdr_bh": 0.3, "status": "ok"},
                            "P2": {"beta_within": -0.2, "fdr_bh": 0.8, "status": "ok"}}},
    },
    "hits": [{"family": "species", "feature": "S1", "beta_within": 0.2, "fdr_bh": 0.01}],
}


def make_c2_test(n_part: int = 12, per: int = 4, seed: int = 3):
    rng = np.random.default_rng(seed)
    rows = []
    for p in range(n_part):
        for k in range(per):
            rows.append({
                KEY: f"smp{p:02d}_{k}", "participant_id": f"T{p:02d}", "target_fc_log10": rng.normal(1.5, 0.5),
                "log_read_depth": rng.normal(7, 0.3), "antibiotics": float(rng.integers(0, 2)),
                "immunosuppressants": float(rng.integers(0, 2)), "consent_age": 20.0 + p, "sex_male": float(p % 2),
                "diagnosis": "CD" if p % 3 else "UC", "site_name": f"S{p % 2}",
            })
    cohort = pd.DataFrame(rows)
    ids = cohort[KEY].tolist()
    sp = pd.DataFrame(np.abs(rng.normal(0.1, 0.1, (len(ids), 3))), index=ids, columns=["S1", "S2", "S3"])
    sp.loc[rng.random(len(ids)) < 0.5, "S3"] = 0.0  # S3 would fail a 10% prevalence refit only if rare; kept anyway
    sp["S4"] = 0.01
    pw = pd.DataFrame(np.abs(rng.normal(0.1, 0.1, (len(ids), 2))), index=ids, columns=["P1", "P2"])
    return cohort, sp, pw


KEY = "clean_mgx_sample_id"


# ------------------------------------------------------------------------------
# fake repository
# ------------------------------------------------------------------------------

class Repo:
    def __init__(self, root: Path, conformal_method: str = "U0", leaky_participant: str | None = None):
        self.root = root
        self.proj = root / "micro_trace"
        self.conformal_method = conformal_method
        self.leaky = leaky_participant
        self.manifest_path = self.proj / "reports" / "freeze_manifest.json"
        self._write_code()
        self.record = self._build_record()
        self.manifest = freeze.write_freeze_manifest(self.record, self.manifest_path, "deadbeef", self.proj,
                                                     "reports/freeze", created_at_utc="2026-01-01T00:00:00+00:00")

    def _write_code(self) -> None:
        for sub in freeze.CODE_SUBDIRS:
            d = self.proj / sub
            d.mkdir(parents=True, exist_ok=True)
            (d / "mod.txt").write_text(f"frozen {sub}\n", encoding="utf-8")
        (self.proj / "uv.lock").write_text("lock-v1\n", encoding="utf-8")

    def _member(self, name: str, dev: pd.DataFrame, pop: str, shift: float) -> FittedMember:
        if name in ("M1", "M2"):
            delta = (dev["future_log10_fc_plus_1"] - dev["index_log10_fc_same_day"]).to_numpy()
            X = dev[["index_log10_fc_same_day"]].to_numpy()
            model = LinearRegression().fit(X, delta + shift)
            m = FittedMember(name, "arm", pop, sorted(dev["participant_id"].unique().tolist()), family="Stub",
                             hyperparameters={}, arm=name, model=model, feature_pipeline=StubPipe(),
                             scaler="passthrough", n_features=1)
        else:
            m = freeze.fit_baseline_member(name, dev, pop)
        if self.leaky and name == "LAD_AR1":
            m.training_participants = sorted(set(m.training_participants) | {self.leaky})
        return m

    def _build_record(self) -> dict:
        out = self.proj / "reports" / "freeze"
        record = {"blocks": {}}
        for bi, (block, pop) in enumerate(freeze.BLOCKS.items()):
            dev = make_pairs("D", 15 + 3 * bi, 4, seed=10 + bi)
            suite = []
            for name, shift in (("Persistence", 0), ("LAD_AR1", 0), ("LAD_AR1_horizon", 0), ("M1", 0.0), ("M2", 0.05)):
                m = self._member(name, dev, pop, shift)
                rel = f"artifacts/{block}/{name}.joblib"
                suite.append({"name": name, "model_id": name, "kind": m.kind, "arm": m.arm, "family": m.family,
                              "hyperparameters": m.hyperparameters, "roles": ["comparator"],
                              "n_training_participants": len(m.training_participants),
                              "artifact": {"path": rel, "sha256": freeze._dump(m, out / rel)}})
            platt = {}
            prow = platt_rows(dev, 5 + bi)
            for name in freeze.PLATT_MODELS:
                art = freeze.build_probability_artifact(name, dev, prow)
                rel = f"artifacts/{block}/platt_{name}.joblib"
                platt[name] = {"artifact": {"path": rel, "sha256": freeze._dump(art, out / rel)},
                               "coefficients": {t: {"coef": c, "intercept": i} for t, (c, i) in art.platt.items()}}
            sig = SigmaArtifact(StubPipe(), LinearRegression().fit(dev[["index_log10_fc_same_day"]].to_numpy(),
                                                                 np.full(len(dev), 0.3)), 0.18, 1.0,
                                sorted(dev["participant_id"].unique().tolist()))
            srel = f"artifacts/{block}/sigma_dev.joblib"
            kept = self.conformal_method == "U2"
            n_test, n_pairs = freeze.EXPECTED_TEST[block]
            record["blocks"][block] = {
                "population": pop, "n_dev_participants": int(dev["participant_id"].nunique()), "n_dev_pairs": len(dev),
                "expected_n_test_participants": n_test, "expected_n_test_pairs": n_pairs,
                "final_model": {"model_id": "LAD_AR1_horizon"}, "best_microbiome_arm": "M2", "suite": suite,
                "conformal_method": self.conformal_method, "q_u0": 0.9 + 0.1 * bi, "q_u0_persistence": 1.0,
                "sigma_floor": 0.18, "q_u2": 3.9, "tau_grid": {"0.5": 1.8, "0.6": 1.9, "0.7": 2.0, "0.8": 2.1,
                                                              "0.9": 2.2, "1.0": 4.0},
                "spearman_gate": {"spearman": 0.3 if kept else -0.1, "threshold": 0.2, "u2_kept": kept,
                                  "u3_kept": kept},
                "sigma_artifact": {"path": srel, "sha256": freeze._dump(sig, out / srel)}, "platt": platt,
                "dev_contrasts": [{**c, "dev_delta_mae": 0.01} for c in freeze.contrast_specs("M2")],
            }
        spec_path = out / freeze.C2_SPEC_NAME
        spec_path.write_text(json.dumps(C2_SPEC), encoding="utf-8")
        record["c2_replication_spec"] = {"path": freeze.C2_SPEC_NAME, "sha256": freeze.sha256_file(spec_path)}
        record["c2_replication_hits"] = C2_SPEC["hits"]
        record["mde_table"] = []
        return record

    def approve(self, sha: str | None = None) -> None:
        (self.proj / "reports" / rlt.APPROVAL_NAME).write_text(
            json.dumps({"manifest_sha256": sha or self.manifest["manifest_sha256"]}), encoding="utf-8")

    @property
    def out(self) -> Path:
        return self.proj / "reports" / "test_v2"


@pytest.fixture
def spies(monkeypatch):
    calls: list[str] = []
    cohort_ibd = make_pairs("T", 12, 4, seed=77)
    all_extra = make_pairs("N", 3, 4, seed=78, dx=("nonIBD",))
    test_all = pd.concat([cohort_ibd, all_extra], ignore_index=True)
    loaded: list[str] = []

    def fake_pairs(population, cfg_path=None):
        calls.append(population)
        return (cohort_ibd if population == "ibd" else test_all).copy()

    c2_cohort, sp, pw = make_c2_test()
    monkeypatch.setattr(rlt, "load_test_pairs", fake_pairs)
    monkeypatch.setattr(rlt, "load_test_current_fc_cohort", lambda cfg_path=None: calls.append("c2") or c2_cohort.copy())
    monkeypatch.setattr(rlt, "load_c2_test_tables", lambda cfg_path=None: (sp.copy(), pw.copy(), {}))
    monkeypatch.setattr(rlt, "_guild_features", lambda species, pathways, cfg, valid, ids: (
        pd.DataFrame({"g1_log": np.random.default_rng(1).normal(size=len(ids))}, index=ids), pd.Series(dtype=float), []))
    orig_load = rlt._load

    def spy_load(project_dir, manifest, rel, cls):
        loaded.append(rel)
        return orig_load(project_dir, manifest, rel, cls)

    monkeypatch.setattr(rlt, "_load", spy_load)
    return {"calls": calls, "loaded": loaded, "ibd_ids": set(cohort_ibd["participant_id"]),
            "all_ids": set(test_all["participant_id"])}


def run(repo: Repo, spies_, **kw):
    return rlt.run_locked_test(repo.manifest_path, feature_inputs=lambda: (pd.DataFrame(), {}), **kw)


# ------------------------------------------------------------------------------
# guards: nothing may be read before they pass
# ------------------------------------------------------------------------------

def _tamper_artifact(repo: Repo) -> None:
    f = repo.proj / "reports" / "freeze" / "artifacts" / "primary_ibd" / "LAD_AR1.joblib"
    b = bytearray(f.read_bytes())
    b[len(b) // 2] ^= 0x01
    f.write_bytes(bytes(b))


def _tamper_code(repo: Repo) -> None:
    f = repo.proj / "src" / "micro_trace" / "c3" / "mod.txt"
    f.write_text(f.read_text(encoding="utf-8") + "x", encoding="utf-8")


def _add_code_file(repo: Repo) -> None:
    (repo.proj / "configs" / "new.yaml").write_text("a: 1\n", encoding="utf-8")


def _tamper_lock(repo: Repo) -> None:
    (repo.proj / "uv.lock").write_text("lock-v2\n", encoding="utf-8")


def _tamper_manifest(repo: Repo) -> None:
    m = json.loads(repo.manifest_path.read_text(encoding="utf-8"))
    m["blocks"]["primary_ibd"]["q_u0"] = 0.1
    repo.manifest_path.write_text(json.dumps(m), encoding="utf-8")


def _tamper_manifest_byte_only_hash(repo: Repo) -> None:
    m = json.loads(repo.manifest_path.read_text(encoding="utf-8"))
    m["git_commit"] = "other"
    repo.manifest_path.write_text(json.dumps(m), encoding="utf-8")


@pytest.mark.parametrize("tamper", [_tamper_artifact, _tamper_code, _add_code_file, _tamper_lock,
                                    _tamper_manifest, _tamper_manifest_byte_only_hash])
def test_tamper_raises_before_any_test_loader(tmp_path, spies, tamper):
    repo = Repo(tmp_path)
    repo.approve()
    tamper(repo)
    with pytest.raises(rlt.LockedTestGuardError):
        run(repo, spies)
    assert spies["calls"] == []
    assert not repo.out.exists()


def test_missing_approval_raises_before_test_read(tmp_path, spies):
    repo = Repo(tmp_path)
    with pytest.raises(rlt.LockedTestGuardError, match="approval"):
        run(repo, spies)
    assert spies["calls"] == [] and not repo.out.exists()


def test_mismatched_approval_raises_before_test_read(tmp_path, spies):
    repo = Repo(tmp_path)
    repo.approve("0" * 64)
    with pytest.raises(rlt.LockedTestGuardError, match="does not match"):
        run(repo, spies)
    assert spies["calls"] == []


def test_manifest_digest_is_stable_and_self_excluding(tmp_path):
    repo = Repo(tmp_path)
    m = dict(repo.manifest)
    assert freeze.manifest_digest(m) == m["manifest_sha256"]
    m["manifest_sha256"] = "x"
    assert freeze.manifest_digest(m) == repo.manifest["manifest_sha256"]


def test_pycache_is_not_hashed(tmp_path):
    repo = Repo(tmp_path)
    (repo.proj / "src" / "micro_trace" / "c1" / "__pycache__").mkdir()
    (repo.proj / "src" / "micro_trace" / "c1" / "__pycache__" / "a.pyc").write_bytes(b"1")
    assert freeze.code_file_hashes(repo.proj) == repo.manifest["code_files"]


# ------------------------------------------------------------------------------
# happy path, dispatch, U0 fallback
# ------------------------------------------------------------------------------

def test_full_run_order_blocks_and_u0_fallback(tmp_path, spies):
    repo = Repo(tmp_path)
    repo.approve()
    log = run(repo, spies)
    assert spies["calls"] == ["ibd", "c2", "all"]  # primary first (with its C2 check), then the sensitivity block
    assert log["completed"] and log["post_hoc"] is False and log["git_commit"] == "deadbeef"
    for name in ("test_predictions.csv.gz", "test_metrics.json", "test_contrasts.csv", "test_rq1b.json",
                 "test_c3.json", "test_c2_replication.json", "test_run_log.json"):
        assert (repo.out / name).is_file(), name
    c3 = json.loads((repo.out / "test_c3.json").read_text(encoding="utf-8"))
    for i, block in enumerate(("primary_ibd", "sensitivity_all")):
        b = c3["blocks"][block]
        assert b["conformal_method"] == "U0"
        assert b["frozen"]["q_u0"] == pytest.approx(0.9 + 0.1 * i)  # each block uses its own frozen quantity
        assert set(b["systems"]) == {"U0|final", "U0|Persistence"}
        assert "u3_abstention" not in b
    assert not any("sigma" in r for r in spies["loaded"])  # U0 path never touches sigma_hat
    metrics = json.loads((repo.out / "test_metrics.json").read_text(encoding="utf-8"))
    assert metrics["blocks"]["primary_ibd"]["n_test_participants"] == 12
    assert metrics["blocks"]["sensitivity_all"]["n_test_participants"] == 15
    con = pd.read_csv(repo.out / "test_contrasts.csv")
    assert set(con["block"]) == {"primary_ibd", "sensitivity_all"}
    assert {"M1 vs LAD_AR1", "M1 vs LAD_AR1_horizon", "M2 vs M1", "final vs LAD_AR1"} <= set(con["contrast"])
    assert con["same_sign_as_dev"].isin([True, False]).all() and (~con["post_hoc"]).all()
    pred = pd.read_csv(repo.out / "test_predictions.csv.gz")
    assert set(pred["model_id"]) == {"Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1", "M2"}


def test_u2_path_selected_only_by_conformal_method(tmp_path, spies):
    repo = Repo(tmp_path, conformal_method="U2")
    repo.approve()
    run(repo, spies)
    c3 = json.loads((repo.out / "test_c3.json").read_text(encoding="utf-8"))["blocks"]["primary_ibd"]
    assert c3["conformal_method"] == "U2" and "U2|final" in c3["systems"]
    assert [r["acceptance_level"] for r in c3["u3_abstention"]] == [1.0, 0.9, 0.8, 0.7, 0.6, 0.5]
    assert any("sigma" in r for r in spies["loaded"])


def test_baseline_member_predictions_equal_fit_predict_baseline():
    dev = make_pairs("D", 15, 4, seed=1)
    test = make_pairs("T", 12, 4, seed=2)
    for name in ("Persistence", "LAD_AR1", "LAD_AR1_horizon"):
        m = freeze.fit_baseline_member(name, dev, "ibd")
        np.testing.assert_allclose(m.predict(test), fit_predict_baseline(name, dev, test), atol=1e-9)


# ------------------------------------------------------------------------------
# one-shot rule and post hoc labelling
# ------------------------------------------------------------------------------

def test_completed_run_blocks_rerun_unless_post_hoc(tmp_path, spies):
    repo = Repo(tmp_path)
    repo.approve()
    run(repo, spies)
    spies["calls"].clear()
    with pytest.raises(rlt.LockedTestGuardError, match="post-hoc"):
        run(repo, spies)
    assert spies["calls"] == []
    log = run(repo, spies, post_hoc=True)
    ph = repo.out / "post_hoc"
    assert log["post_hoc"] is True and (ph / "test_run_log.json").is_file()
    assert json.loads((ph / "test_metrics.json").read_text(encoding="utf-8"))["post_hoc"] is True
    assert json.loads((ph / "test_c3.json").read_text(encoding="utf-8"))["post_hoc"] is True
    assert pd.read_csv(ph / "test_contrasts.csv")["post_hoc"].all()
    assert pd.read_csv(ph / "test_predictions.csv.gz")["post_hoc"].all()
    assert json.loads((repo.out / "test_metrics.json").read_text(encoding="utf-8"))["post_hoc"] is False
    with pytest.raises(rlt.LockedTestGuardError):  # a second post-hoc run is also refused
        run(repo, spies, post_hoc=True)


def test_post_hoc_without_prior_run_is_refused(tmp_path, spies):
    repo = Repo(tmp_path)
    repo.approve()
    with pytest.raises(rlt.LockedTestGuardError):
        run(repo, spies, post_hoc=True)
    assert spies["calls"] == []


def test_interrupted_run_still_counts_as_opened(tmp_path, spies, monkeypatch):
    repo = Repo(tmp_path)
    repo.approve()
    monkeypatch.setattr(rlt, "replicate_rq2a", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("boom")))
    with pytest.raises(RuntimeError):
        run(repo, spies)
    assert json.loads((repo.out / "test_run_log.json").read_text(encoding="utf-8"))["completed"] is False
    with pytest.raises(rlt.LockedTestGuardError):
        run(repo, spies)


# ------------------------------------------------------------------------------
# leakage
# ------------------------------------------------------------------------------

def test_artifact_training_ids_disjoint_from_test_ids(tmp_path, spies):
    repo = Repo(tmp_path)
    repo.approve()
    run(repo, spies)
    root = repo.proj / "reports" / "freeze"
    for block in ("primary_ibd", "sensitivity_all"):
        ids = spies["ibd_ids"] if block == "primary_ibd" else spies["all_ids"]
        for f in (root / "artifacts" / block).glob("*.joblib"):
            obj = joblib.load(f)
            assert obj.training_participants and not (set(obj.training_participants) & ids), f.name


def test_leaky_artifact_raises_before_scoring(tmp_path, spies):
    repo = Repo(tmp_path, leaky_participant="T03")
    repo.approve()
    with pytest.raises(AssertionError, match="T03"):
        run(repo, spies)
    assert not (repo.out / "test_metrics.json").exists()


def test_assert_no_test_training_rows_helper():
    freeze.assert_no_test_training_rows(["a", "b"], {"c"}, "x")
    with pytest.raises(AssertionError):
        freeze.assert_no_test_training_rows(["a", "c"], {"c"}, "x")


# ------------------------------------------------------------------------------
# C2 one-shot replication uses development feature lists and pseudocounts
# ------------------------------------------------------------------------------

def test_c2_replication_uses_dev_pseudocount_and_retained_lists(monkeypatch):
    monkeypatch.setattr(rlt, "_guild_features", lambda species, pathways, cfg, valid, ids: (
        pd.DataFrame({"g1_log": np.random.default_rng(1).normal(size=len(ids))}, index=ids), pd.Series(dtype=float), []))
    cohort, sp, pw = make_c2_test()
    res = rlt.replicate_rq2a(cohort, sp, pw, {}, C2_SPEC)
    feats = pd.DataFrame(res["features"])
    # only the development-retained features are tested (S4 is in the table but was not retained)
    assert set(feats.loc[feats["family"] == "species", "feature"]) == {"S1", "S2", "S3"}
    # S3 is zero in ~half the test visits; it stays tested, i.e. no prevalence refit on the test set
    # manual CLR with the DEV pseudocount over the DEV-retained columns
    ids = cohort[KEY].tolist()
    x = np.log(sp.loc[ids, ["S1", "S2", "S3"]].to_numpy() + 0.01)
    clr = pd.DataFrame(x - x.mean(axis=1, keepdims=True), columns=["S1", "S2", "S3"])
    manual = fit_lme_single_feature(cohort.reset_index(drop=True), clr["S1"].to_numpy())
    got = float(feats[(feats["family"] == "species") & (feats["feature"] == "S1")]["beta_test"].iloc[0])
    assert got == pytest.approx(manual["beta_within"], rel=1e-9)
    # a pseudocount fitted on the test data (half the test minimum positive) would give a different beta
    pc_test = 0.5 * float(sp.loc[ids, ["S1", "S2", "S3"]].to_numpy()[sp.loc[ids, ["S1", "S2", "S3"]].to_numpy() > 0].min())
    x2 = np.log(sp.loc[ids, ["S1", "S2", "S3"]].to_numpy() + pc_test)
    clr2 = x2 - x2.mean(axis=1, keepdims=True)
    alt = fit_lme_single_feature(cohort.reset_index(drop=True), clr2[:, 0])
    assert abs(alt["beta_within"] - got) > 1e-6
    assert res["dev_hits_sign_concordance"]["n_hits"] == 1
    assert res["families"]["species"]["n_dev_tested"] == 3
    assert "fdr" not in " ".join(k for k in feats.columns if "test" in k)  # no test-set FDR


def test_c2_missing_dev_feature_raises():
    cohort, sp, pw = make_c2_test()
    with pytest.raises(ValueError, match="absent"):
        rlt.replicate_rq2a(cohort, sp.drop(columns=["S2"]), pw, {}, C2_SPEC)


def test_load_test_pairs_asserts_frozen_counts(monkeypatch):
    df = make_pairs("T", 12, 4, seed=1)
    monkeypatch.setattr(rlt, "_read_test_partition", lambda filename, cfg_path=None: df.copy())
    with pytest.raises(AssertionError, match="13 participants"):
        rlt.load_test_pairs("ibd")
    with pytest.raises(ValueError):
        rlt.load_test_pairs("nonsense")


def test_code_hash_ignores_line_endings_but_not_content(tmp_path):
    """A git autocrlf checkout must not break the freeze; a real edit must."""
    a, b, c = tmp_path / "a.py", tmp_path / "b.py", tmp_path / "c.py"
    a.write_bytes(b"x = 1\ny = 2\n")
    b.write_bytes(b"x = 1\r\ny = 2\r\n")
    c.write_bytes(b"x = 1\ny = 3\n")
    assert freeze.sha256_text_file(a) == freeze.sha256_text_file(b)
    assert freeze.sha256_text_file(a) != freeze.sha256_text_file(c)
    assert freeze.sha256_file(a) != freeze.sha256_file(b)  # binary artifacts keep exact-byte hashing
