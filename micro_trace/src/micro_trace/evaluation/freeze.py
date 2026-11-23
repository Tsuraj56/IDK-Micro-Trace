"""Phase 6 freeze: fit the locked comparator suite on the FULL development set and write the frozen record.

Development data only. Nothing here reads a test outcome: the only test-partition information used is the
list of test participant IDs (for leakage assertions) from the frozen split audit.

Outputs (Amendment 1 sections 4.10, 6.3, 8.2):
- one joblib artifact per suite member (`Persistence`, `LAD_AR1`, `LAD_AR1_horizon` = the final model, clean `M1`,
  and the best microbiome arm), fitted once on all development participants of the block;
- the test-scoring residual-scale model sigma_hat_dev and the test-scoring Platt calibrators;
- the frozen conformal quantities copied from the committed development calibration;
- a manifest with SHA-256 hashes of every artifact, of all analysis code, of the configs and of uv.lock.
"""

from __future__ import annotations

import hashlib
import json
import time
import warnings
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

import joblib
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import QuantileRegressor
from sklearn.model_selection import GridSearchCV

from micro_trace.c1.features import C1FeaturePipeline, default_guilds_cfg
from micro_trace.c1.run_c1_v2 import (
    FAMILIES,
    INNER_SPLITS,
    C1ArmTransformer,
    FeatureContext,
    _best_params,
    _finite,
    _horizon_design,
    _targets,
    build_family_search,
    choose_family,
    fit_predict_baseline,
    fit_predict_family,
    grouped_splits,
    inner_pool,
    load_dev_pairs,
    load_feature_context,
    platt_fit,
)
from micro_trace.c3.conformal import (
    _fit_grouped,
    _scale_search,
    participant_cluster_conformal_quantile,
)
from micro_trace.loading import resolve_project_paths, safe_json_dump

SEED = 42
FULL_DEV_FOLD = 0  # HGB random_state = SEED + 0 = 42 on the full-development refit
TEST_SCORING_RULE = "full_dev_refit_with_dev_oof_conformal"
BLOCKS: dict[str, str] = {"primary_ibd": "ibd", "sensitivity_all": "all"}
EXPECTED_TEST: dict[str, tuple[int, int]] = {"primary_ibd": (13, 55), "sensitivity_all": (18, 74)}
FINAL_MODEL_ID = "LAD_AR1_horizon"
PLATT_MODELS: tuple[str, ...] = ("Persistence", "LAD_AR1", "LAD_AR1_horizon")
PLATT_TARGETS: tuple[str, ...] = ("fc_ge_250", "rise_0.30")
MICROBIOME_ARMS: tuple[str, ...] = ("M2", "M3", "M4", "M5")
ARM_NAMES: tuple[str, ...] = ("M1", "M1+seq", "M1_traj") + MICROBIOME_ARMS
BASELINE_SPECS: dict[str, tuple[str, bool]] = {"LAD_AR1": ("LAD", False), "LAD_AR1_horizon": ("LAD", True)}
CODE_SUBDIRS: tuple[str, ...] = (
    "src/micro_trace/c1", "src/micro_trace/c2", "src/micro_trace/c3", "src/micro_trace/evaluation", "configs",
)
C2_SPEC_NAME = "c2_replication.json"
_SKIP_PARTS = {"__pycache__"}
_SKIP_SUFFIXES = {".pyc", ".pyo"}


# ==============================================================================
# 1. Hashing helpers (shared with run_locked_test)
# ==============================================================================

def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text_file(path: str | Path) -> str:
    """SHA-256 of a text file with CRLF normalised to LF.

    Code, config and lock files are hashed this way so that a git checkout's line-ending conversion
    (core.autocrlf) does not change the freeze hash; binary artifacts use `sha256_file`.
    """
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")


def manifest_digest(manifest: dict[str, Any]) -> str:
    """SHA-256 of the canonical JSON of the manifest without its own `manifest_sha256` field."""
    body = {k: v for k, v in manifest.items() if k != "manifest_sha256"}
    return hashlib.sha256(canonical_json_bytes(body)).hexdigest()


def code_file_hashes(project_dir: str | Path) -> dict[str, str]:
    """SHA-256 of every file under the frozen code and config directories and of `uv.lock` (posix keys)."""
    root = Path(project_dir)
    out: dict[str, str] = {}
    for sub in CODE_SUBDIRS:
        base = root / sub
        if not base.is_dir():
            raise FileNotFoundError(f"Frozen code directory missing: {base}")
        for p in sorted(base.rglob("*")):
            if not p.is_file() or _SKIP_PARTS & set(p.relative_to(root).parts) or p.suffix in _SKIP_SUFFIXES:
                continue
            out[p.relative_to(root).as_posix()] = sha256_text_file(p)
    lock = root / "uv.lock"
    if not lock.is_file():
        raise FileNotFoundError(f"uv.lock missing: {lock}")
    out["uv.lock"] = sha256_text_file(lock)
    return out


# ==============================================================================
# 2. Fitted artifacts
# ==============================================================================

@dataclass
class FittedMember:
    """One locked comparator fitted once on the full development set of a block."""

    name: str
    kind: str  # "baseline" | "arm"
    population: str
    training_participants: list[str]
    family: str | None = None
    hyperparameters: dict[str, Any] | None = None
    arm: str | None = None
    model: Any = None  # baselines: LAD model (None for Persistence); arms: the fitted regressor
    feature_pipeline: Any = None  # arms: fitted C1FeaturePipeline
    scaler: Any = None  # arms: fitted StandardScaler or "passthrough"
    n_features: int | None = None
    extra: dict[str, Any] = field(default_factory=dict)

    def predict(self, pairs: pd.DataFrame, visit_store: pd.DataFrame | None = None,
                omics: dict[str, pd.DataFrame] | None = None) -> np.ndarray:
        """Level predictions of log10(FC+1) at the next visit; reads only index-visit inputs."""
        y_index = _finite(pairs, "index_log10_fc_same_day")
        if self.kind == "baseline":
            if self.name == "Persistence":
                return y_index.copy()
            if BASELINE_SPECS[self.name][1]:
                X = _horizon_design(y_index, _finite(pairs, "elapsed_days"))
            else:
                X = y_index.reshape(-1, 1)
            return np.asarray(self.model.predict(X), dtype=np.float64)
        if self.kind != "arm":
            raise ValueError(f"Unknown member kind {self.kind!r}")
        if visit_store is None or omics is None:
            raise ValueError(f"Member {self.name} needs the visit store and omics tables")
        X, _ = self.feature_pipeline.transform(pairs, visit_store, omics, standardize=False)
        X = np.asarray(X, dtype=np.float64)
        if not (isinstance(self.scaler, str) and self.scaler == "passthrough"):
            X = self.scaler.transform(X)
        return y_index + np.asarray(self.model.predict(X), dtype=np.float64)


@dataclass
class ProbabilityArtifact:
    """Residual pool (full-development inner-OOF residuals) and Platt calibrators of one model."""

    model: str
    residuals: np.ndarray
    weights: np.ndarray
    participants: np.ndarray
    platt: dict[str, tuple[float, float]]
    training_participants: list[str]


@dataclass
class SigmaArtifact:
    """sigma_hat_dev: M1 covariates -> standardised Ridge -> log1p(|e|) (Amendment 6.2 and 6.3)."""

    feature_pipeline: Any
    scale_model: Any
    sigma_floor: float
    ridge_alpha: float
    training_participants: list[str]


def fit_baseline_member(name: str, dev: pd.DataFrame, population: str) -> FittedMember:
    """Fit baseline `name` on all rows of `dev` (same estimator as `fit_predict_baseline`)."""
    y_index, y_next, _ = _targets(dev)
    members = sorted(dev["participant_id"].astype(str).unique().tolist())
    if name == "Persistence":
        return FittedMember(name, "baseline", population, members)
    if name not in BASELINE_SPECS:
        raise ValueError(f"Unsupported baseline for the locked suite: {name}")
    horizon = BASELINE_SPECS[name][1]
    X = _horizon_design(y_index, _finite(dev, "elapsed_days")) if horizon else y_index.reshape(-1, 1)
    model = QuantileRegressor(quantile=0.5, alpha=0.0, solver="highs")
    model.fit(X, y_next)
    return FittedMember(name, "baseline", population, members, family=name, model=model)


def fit_arm_member(arm: str, population: str, dev: pd.DataFrame, ctx: FeatureContext) -> FittedMember:
    """Nested-procedure refit of `arm` on the full development set (Amendment 4.10 'Final refit').

    The family is chosen by middle GroupKFold(3) on all development participants (lowest pooled MAE,
    ties within 0.002 to the simpler family), then refitted with its inner grouped hyperparameter search.
    """
    cache: dict = {}

    def make():
        return C1ArmTransformer(arm, ctx.visit_store_df, ctx.omics_dict, dev, ibd_only=population == "ibd",
                                guilds_cfg=ctx.guilds_cfg, cache=cache)

    _, _, delta = _targets(dev)
    groups = dev["participant_id"].to_numpy()
    rows = np.arange(len(dev))
    middle = grouped_splits(groups, INNER_SPLITS, "middle")
    errs: dict[str, list[np.ndarray]] = {f: [] for f in FAMILIES}
    for tr, va in middle:
        for fam in FAMILIES:
            pred, _ = fit_predict_family(fam, rows[tr], rows[va], groups, delta, make, FULL_DEV_FOLD)
            errs[fam].append(np.abs(delta[rows[va]] - pred))
    middle_maes = {f: float(np.mean(np.concatenate(errs[f]))) for f in FAMILIES}
    chosen = choose_family(middle_maes)
    inner = grouped_splits(groups, INNER_SPLITS, "inner")
    est = build_family_search(chosen, make(), inner, FULL_DEV_FOLD)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        est.fit(rows.reshape(-1, 1), delta[rows])
    pipe = est.best_estimator_ if isinstance(est, GridSearchCV) else est
    feats = pipe.named_steps["features"]
    return FittedMember(
        arm, "arm", population, sorted({str(g) for g in groups}), family=chosen,
        hyperparameters=_best_params(est), arm=arm, model=pipe.named_steps["model"],
        feature_pipeline=feats.pipe_, scaler=pipe.named_steps["scaler"],
        n_features=len(feats.feature_names_out_), extra={"middle_oof_mae": middle_maes},
    )


def build_probability_artifact(name: str, dev: pd.DataFrame, platt_rows: pd.DataFrame) -> ProbabilityArtifact:
    """Full-dev inner GroupKFold(3) OOF residual pool (1/m_p weights); Platt fitted on pooled outer-dev OOF."""
    _, y_next, _ = _targets(dev)
    groups = dev["participant_id"].to_numpy()
    inner = grouped_splits(groups, INNER_SPLITS, "inner")
    yhat = np.full(len(dev), np.nan)
    fold = np.full(len(dev), -1, dtype=int)
    for j, (tr, va) in enumerate(inner):
        yhat[va] = fit_predict_baseline(name, dev.iloc[tr], dev.iloc[va])
        fold[va] = j
    if (fold < 0).any() or not np.isfinite(yhat).all():
        raise ValueError("Inner OOF predictions are incomplete or non-finite")
    resid, w = inner_pool(y_next - yhat, groups, fold, exclude_fold=None)
    platt: dict[str, tuple[float, float]] = {}
    for target in PLATT_TARGETS:
        sel = platt_rows[(platt_rows["model_id"] == name) & (platt_rows["target"] == target)]
        if len(sel) != len(dev) or set(sel["pair_id"]) != set(dev["pair_id"]):
            raise ValueError(f"Probability table for {name}/{target} does not match the development pairs")
        platt[target] = platt_fit(sel["p_raw"].to_numpy(dtype=float), sel["y_binary"].to_numpy())
    return ProbabilityArtifact(name, resid, w, groups.astype(str), platt, sorted({str(g) for g in groups}))


def build_sigma_artifact(dev: pd.DataFrame, population: str, e_dev: np.ndarray, sigma_floor: float) -> SigmaArtifact:
    """Ridge scale model on (M1 covariates, log1p(|e_dev|)); `e_dev` are the committed pooled OOF residuals."""
    pipe = C1FeaturePipeline(arm="M1", ibd_only=population == "ibd", guilds_cfg=default_guilds_cfg())
    pipe.fit(dev, pd.DataFrame(), {})
    X, _ = pipe.transform(dev, pd.DataFrame(), {}, standardize=False)
    groups = dev["participant_id"].to_numpy()
    fitted = _fit_grouped(_scale_search(), np.asarray(X, dtype=float), np.log1p(np.abs(e_dev)), groups)
    return SigmaArtifact(pipe, fitted.best_estimator_, float(sigma_floor),
                         float(fitted.best_params_["ridge__alpha"]), sorted({str(g) for g in groups}))


# ==============================================================================
# 3. Contrast definitions and development reference values
# ==============================================================================

def contrast_specs(best_arm: str) -> list[dict[str, str]]:
    """Test contrasts: candidate vs reference, DeltaMAE = MAE_ref - MAE_cand (positive favours the candidate)."""
    specs = [
        ("M1 vs LAD_AR1", "M1", "LAD_AR1", "confirmatory_clinical"),
        ("M1 vs LAD_AR1_horizon", "M1", "LAD_AR1_horizon", "confirmatory_clinical"),
        (f"{best_arm} vs M1", best_arm, "M1", "microbiome" if best_arm != "M5" else "descriptive"),
        ("final vs LAD_AR1", FINAL_MODEL_ID, "LAD_AR1", "secondary"),
    ]
    for cand in ("LAD_AR1", "LAD_AR1_horizon", "M1", best_arm):
        specs.append((f"{cand} vs Persistence", cand, "Persistence", "secondary"))
    return [{"label": a, "candidate": b, "reference": c, "claim_family": d} for a, b, c, d in specs]


def dev_oof_id(name: str) -> str:
    return f"{name}__nested" if name in ARM_NAMES else name


def dev_delta_mae(oof_pop: pd.DataFrame, candidate: str, reference: str) -> float:
    a = oof_pop[oof_pop["model_id"] == dev_oof_id(reference)].sort_values("pair_id")
    b = oof_pop[oof_pop["model_id"] == dev_oof_id(candidate)].sort_values("pair_id")
    if len(a) == 0 or len(a) != len(b) or (a["pair_id"].to_numpy() != b["pair_id"].to_numpy()).any():
        raise ValueError(f"Development OOF pairs differ for {candidate} vs {reference}")
    ea = np.abs(a["y_true"].to_numpy() - a["prediction"].to_numpy())
    eb = np.abs(b["y_true"].to_numpy() - b["prediction"].to_numpy())
    return float(ea.mean() - eb.mean())


def pick_best_arm(oof_pop: pd.DataFrame) -> str:
    """Microbiome arm (M2..M5, nested) with the lowest pooled development OOF MAE."""
    maes = {}
    for arm in MICROBIOME_ARMS:
        sub = oof_pop[oof_pop["model_id"] == dev_oof_id(arm)]
        if len(sub) == 0:
            raise ValueError(f"No development OOF rows for {arm}")
        maes[arm] = float(np.mean(np.abs(sub["y_true"] - sub["prediction"])))
    return min(maes, key=lambda a: (maes[a], a))


# ==============================================================================
# 4. C2 replication spec (development side, hashed side file)
# ==============================================================================

def build_c2_spec(reports_dir: str | Path) -> dict[str, Any]:
    """Development RQ2a retained feature lists, pseudocounts, per-feature beta_within and the FDR hits."""
    rep = Path(reports_dir)
    lme = pd.read_csv(rep / "c2_v2" / "c2_lme_all.csv")
    lme = lme[lme["population"] == "ibd"]
    summary = json.loads((rep / "c2_v2" / "c2_summary.json").read_text(encoding="utf-8"))
    pcs = summary["pseudocounts"]
    families: dict[str, Any] = {}
    hits: list[dict[str, Any]] = []
    for fam in ("guild", "species", "pathway"):
        sub = lme[lme["family"] == fam].sort_values("feature")
        if len(sub) == 0:
            raise ValueError(f"No development RQ2a rows for family {fam}")
        dev = {}
        for r in sub.itertuples(index=False):
            beta = None if pd.isna(r.beta_within) else float(r.beta_within)
            fdr = None if pd.isna(r.fdr_bh) else float(r.fdr_bh)
            dev[r.feature] = {"beta_within": beta, "fdr_bh": fdr, "status": str(r.status)}
            if fdr is not None and fdr < 0.05:
                hits.append({"family": fam, "feature": r.feature, "beta_within": beta, "fdr_bh": fdr})
        families[fam] = {"retained_features": sub["feature"].tolist(), "dev": dev,
                         "pseudocount": pcs[fam] if fam in pcs else None}
    return {"population": "ibd", "n_dev_participants": 56, "transform": pcs["transform"],
            "families": families, "hits": hits}


# ==============================================================================
# 5. Build
# ==============================================================================

def _dump(obj: Any, path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump(obj, path, compress=0)
    return sha256_file(path)


def load_test_participant_ids(cfg_path: str | Path | None = None) -> set[str]:
    """Test-partition participant IDs only (no outcome) from the frozen split audit, for leakage assertions."""
    paths = resolve_project_paths(cfg_path, strict=True)
    audit = pd.read_csv(paths.c1_reports_dir / "split_audit_80_20.csv", usecols=["participant_id", "partition"])
    return set(audit.loc[audit["partition"] == "test", "participant_id"].astype(str))


def assert_no_test_training_rows(trained_on: Sequence[str], test_ids: set[str], what: str) -> None:
    leaked = sorted(set(map(str, trained_on)) & set(test_ids))
    if leaked:
        raise AssertionError(f"{what}: test participants in training rows: {leaked}")


def build_freeze_artifacts(
    out_dir: str | Path, cfg_path: str | Path | None = None, reports_dir: str | Path | None = None,
    blocks: Sequence[str] = tuple(BLOCKS),
) -> dict[str, Any]:
    """Fit and serialise every frozen artifact under `out_dir/artifacts/<block>/`; return the record."""
    t0 = time.perf_counter()
    paths = resolve_project_paths(cfg_path, strict=True)
    rep = Path(reports_dir) if reports_dir is not None else paths.repo_root / "micro_trace" / "reports"
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    test_ids = load_test_participant_ids(cfg_path)
    oof = pd.read_csv(rep / "c1_v2" / "primary" / "c1_oof_predictions.csv.gz")
    prob = pd.read_csv(rep / "c1_v2" / "primary" / "c1_probability_oof.csv.gz")
    calib = json.loads((rep / "c3_v2" / "c3_dev_calibration.json").read_text(encoding="utf-8"))
    mde = pd.read_csv(rep / "c1_v2" / "analysis" / "c1_mde.csv")
    final_spec = json.loads((rep / "c1_v2" / "final_model.json").read_text(encoding="utf-8"))
    if final_spec["model_id"] != FINAL_MODEL_ID:
        raise ValueError(f"Locked suite assumes final model {FINAL_MODEL_ID}, found {final_spec['model_id']}")

    record: dict[str, Any] = {"blocks": {}}
    for block in blocks:
        pop = BLOCKS[block]
        dev = load_dev_pairs(cfg_path, pop)
        assert_no_test_training_rows(dev["participant_id"], test_ids, block)
        oof_pop = oof[oof["population"] == pop]
        prob_pop = prob[prob["population"] == pop]
        cal = calib[block]
        best_arm = pick_best_arm(oof_pop)
        ctx = load_feature_context(cfg_path, dev)

        members: list[FittedMember] = [
            fit_baseline_member(n, dev, pop) for n in ("Persistence", "LAD_AR1", FINAL_MODEL_ID)
        ]
        members.append(fit_arm_member("M1", pop, dev, ctx))
        members.append(fit_arm_member(best_arm, pop, dev, ctx))
        suite = []
        for m in members:
            assert_no_test_training_rows(m.training_participants, test_ids, f"{block}/{m.name}")
            rel = f"artifacts/{block}/{m.name}.joblib"
            suite.append({
                "name": m.name, "model_id": m.name, "kind": m.kind, "arm": m.arm, "family": m.family,
                "hyperparameters": m.hyperparameters,
                "roles": (["comparator"] + (["final_model"] if m.name == FINAL_MODEL_ID else [])
                          + (["best_microbiome_arm"] if m.name == best_arm else [])
                          + (["clean_m1"] if m.name == "M1" else [])),
                "n_training_participants": len(m.training_participants), "n_features": m.n_features,
                "middle_oof_mae": m.extra.get("middle_oof_mae"),
                "artifact": {"path": rel, "sha256": _dump(m, out / rel)},
            })

        platt: dict[str, Any] = {}
        for name in PLATT_MODELS:
            art = build_probability_artifact(name, dev, prob_pop)
            assert_no_test_training_rows(art.training_participants, test_ids, f"{block}/platt/{name}")
            rel = f"artifacts/{block}/platt_{name}.joblib"
            platt[name] = {
                "artifact": {"path": rel, "sha256": _dump(art, out / rel)},
                "coefficients": {t: {"coef": c, "intercept": i} for t, (c, i) in art.platt.items()},
                "n_residuals": int(len(art.residuals)),
            }

        fin = oof_pop[oof_pop["model_id"] == FINAL_MODEL_ID].sort_values("pair_id")
        dev_sorted = dev.sort_values("pair_id").reset_index(drop=True)
        if len(fin) != len(dev) or (fin["pair_id"].to_numpy() != dev_sorted["pair_id"].to_numpy()).any():
            raise ValueError(f"{block}: committed final-model OOF does not match the development pairs")
        e_dev = (fin["y_true"] - fin["prediction"]).to_numpy(dtype=float)
        sigma = build_sigma_artifact(dev_sorted, pop, e_dev, cal["sigma_floor"])
        assert_no_test_training_rows(sigma.training_participants, test_ids, f"{block}/sigma")
        srel = f"artifacts/{block}/sigma_dev.joblib"
        sigma_ref = {"path": srel, "sha256": _dump(sigma, out / srel), "ridge_alpha": sigma.ridge_alpha}

        per = oof_pop[oof_pop["model_id"] == "Persistence"].sort_values("pair_id")
        q_pers = participant_cluster_conformal_quantile(
            np.abs(per["y_true"].to_numpy() - per["prediction"].to_numpy()), per["participant_id"].to_numpy(),
            alpha=0.10)

        gate = cal["spearman_gate"]
        record["blocks"][block] = {
            "population": pop, "n_dev_participants": int(dev["participant_id"].nunique()),
            "n_dev_pairs": int(len(dev)),
            "expected_n_test_participants": EXPECTED_TEST[block][0], "expected_n_test_pairs": EXPECTED_TEST[block][1],
            "final_model": {"model_id": FINAL_MODEL_ID, "same_fitted_object_as_suite_member": FINAL_MODEL_ID},
            "best_microbiome_arm": best_arm, "suite": suite,
            "conformal_method": "U2" if gate["u2_kept"] else "U0",
            "q_u0": cal["q_u0"], "q_u0_persistence": q_pers, "sigma_floor": cal["sigma_floor"],
            "q_u2": cal["q_u2"], "tau_grid": cal["tau_grid"], "spearman_gate": gate,
            "sigma_artifact": sigma_ref, "platt": platt,
            "dev_contrasts": [{**c, "dev_delta_mae": dev_delta_mae(oof_pop, c["candidate"], c["reference"])}
                              for c in contrast_specs(best_arm)],
        }

    spec = build_c2_spec(rep)
    spec_path = out / C2_SPEC_NAME
    safe_json_dump(spec, spec_path, indent=2)
    record["c2_replication_spec"] = {"path": C2_SPEC_NAME, "sha256": sha256_file(spec_path)}
    record["c2_replication_hits"] = spec["hits"]
    record["mde_table"] = json.loads(mde.to_json(orient="records"))
    safe_json_dump(record, out / "freeze_record.json", indent=2)
    record["wall_seconds_informational"] = round(time.perf_counter() - t0, 1)
    return record


def write_freeze_manifest(
    record: dict[str, Any], manifest_path: str | Path, git_commit: str, project_dir: str | Path,
    artifact_root: str, seed: int = SEED, created_at_utc: str | None = None,
) -> dict[str, Any]:
    """Write `freeze_manifest.json`; paths are relative to `project_dir` (artifacts via `artifact_root`)."""
    proj = Path(project_dir)
    manifest: dict[str, Any] = {
        "git_commit": git_commit,
        "lock_sha256": sha256_text_file(proj / "uv.lock"),
        "created_at_utc": created_at_utc or datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "test_scoring_rule": TEST_SCORING_RULE,
        "seed": int(seed),
        "artifact_root": artifact_root,
        "blocks": record["blocks"],
        "c2_replication_spec": record["c2_replication_spec"],
        "c2_replication_hits": record["c2_replication_hits"],
        "mde_table": record["mde_table"],
        "code_files": code_file_hashes(proj),
    }
    manifest["manifest_sha256"] = manifest_digest(manifest)
    safe_json_dump(manifest, manifest_path, indent=2)
    return manifest


def main(argv: Sequence[str] | None = None) -> None:
    import argparse
    ap = argparse.ArgumentParser(description="Build the Phase 6 freeze artifacts (development data only)")
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--manifest", default=None, help="write the manifest here (omit to skip)")
    ap.add_argument("--git-commit", default="PENDING_ORCHESTRATOR")
    ap.add_argument("--cfg", default=None)
    a = ap.parse_args(argv)
    paths = resolve_project_paths(a.cfg, strict=True)
    proj = paths.repo_root / "micro_trace"
    out = Path(a.out_dir) if a.out_dir else proj / "reports" / "freeze"
    rec = build_freeze_artifacts(out, a.cfg)
    print(f"artifacts built in {rec['wall_seconds_informational']} s")
    if a.manifest:
        rel = out.resolve().relative_to(proj.resolve()).as_posix()
        m = write_freeze_manifest(rec, a.manifest, a.git_commit, proj, rel)
        print("manifest_sha256", m["manifest_sha256"])


if __name__ == "__main__":
    main()
