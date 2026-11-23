"""Phase 6 locked test-set evaluation (Amendment 1 section 8; plan section 8.2 Phase 6).

Run once, after the freeze and the owner's approval:

    python -m micro_trace.evaluation.run_locked_test --freeze-manifest micro_trace/reports/freeze_manifest.json

Guards, all checked BEFORE any test partition is read (any failure raises):
  (a) the manifest's own `manifest_sha256` verifies;
  (b) every artifact, the C2 side file, `uv.lock` and every frozen code/config file match their recorded hash
      (and no unrecorded file exists in the frozen code directories);
  (c) `reports/unblinding_approval.json` exists and carries the same `manifest_sha256`;
  (d) `reports/test_v2/` holds no earlier run (a rerun needs `--post-hoc` and writes to `test_v2/post_hoc/`).

`_read_test_partition` is the only function in the code base that filters on `partition == "test"`;
`load_test_pairs` and `load_test_current_fc_cohort` are its two callers. Nothing is refitted: every score comes
from the frozen artifacts.
"""

from __future__ import annotations

import argparse
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Sequence

import joblib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

from micro_trace.c1.run_c1_v2 import (
    LOG10_251,
    ClusterBootstrap,
    _binary_targets,
    _finite,
    oof_metrics,
    platt_apply,
    raw_probability,
    stratum_ci_allowed,
)
from micro_trace.c2.lme_signatures import fit_lme_single_feature, fit_within_estimator
from micro_trace.c2.run_c2_v2 import KEY, _guild_features, valid_profile_ids
from micro_trace.c3.run_c3_v2 import (
    ACCEPTANCE_GRID,
    META_COLS,
    Boot,
    interval_features,
    mean_block,
    subgroup_audit,
    system_metrics,
)
from micro_trace.evaluation.freeze import (
    BLOCKS,
    EXPECTED_TEST,
    FINAL_MODEL_ID,
    TEST_SCORING_RULE,
    FittedMember,
    ProbabilityArtifact,
    SigmaArtifact,
    code_file_hashes,
    manifest_digest,
    sha256_file,
)
from micro_trace.loading import resolve_project_paths, safe_json_dump
import json

SEED = 42
B_BOOT = 2000
BLOCK_ORDER: tuple[str, ...] = ("primary_ibd", "sensitivity_all")
RISK_THRESHOLD = 0.20
LOG_NAME = "test_run_log.json"
APPROVAL_NAME = "unblinding_approval.json"
PROB_TARGETS_TEST: tuple[str, ...] = ("fc_ge_250", "rise_0.30")
C2_FAMILIES: tuple[str, ...] = ("guild", "species", "pathway")


class LockedTestGuardError(RuntimeError):
    """A pre-unblinding guard failed; no test data was read."""


# ==============================================================================
# 1. Guards
# ==============================================================================

def load_manifest(manifest_path: str | Path) -> dict[str, Any]:
    p = Path(manifest_path)
    if not p.is_file():
        raise LockedTestGuardError(f"Freeze manifest not found: {p}")
    return json.loads(p.read_text(encoding="utf-8"))


def _artifact_refs(manifest: dict[str, Any]) -> list[tuple[str, str, str]]:
    """(label, relative path, sha256) of every hashed file referenced by the manifest."""
    refs = [("c2_replication_spec", manifest["c2_replication_spec"]["path"], manifest["c2_replication_spec"]["sha256"])]
    for block, b in manifest["blocks"].items():
        for m in b["suite"]:
            refs.append((f"{block}/{m['name']}", m["artifact"]["path"], m["artifact"]["sha256"]))
        for name, p in b["platt"].items():
            refs.append((f"{block}/platt_{name}", p["artifact"]["path"], p["artifact"]["sha256"]))
        refs.append((f"{block}/sigma", b["sigma_artifact"]["path"], b["sigma_artifact"]["sha256"]))
    return refs


def verify_manifest(manifest_path: str | Path) -> tuple[dict[str, Any], Path]:
    """Guards (a) and (b). Returns (manifest, project_dir); project_dir is the parent of `reports/`."""
    manifest = load_manifest(manifest_path)
    project_dir = Path(manifest_path).resolve().parent.parent
    if "manifest_sha256" not in manifest or manifest_digest(manifest) != manifest["manifest_sha256"]:
        raise LockedTestGuardError("Guard (a): manifest_sha256 does not verify (manifest altered)")
    if manifest.get("test_scoring_rule") != TEST_SCORING_RULE:
        raise LockedTestGuardError(f"Unexpected test_scoring_rule {manifest.get('test_scoring_rule')!r}")
    if set(manifest["blocks"]) != set(BLOCK_ORDER):
        raise LockedTestGuardError(f"Manifest blocks {sorted(manifest['blocks'])} != {list(BLOCK_ORDER)}")
    root = project_dir / manifest["artifact_root"]
    for label, rel, sha in _artifact_refs(manifest):
        f = root / rel
        if not f.is_file():
            raise LockedTestGuardError(f"Guard (b): artifact missing: {label} ({f})")
        if sha256_file(f) != sha:
            raise LockedTestGuardError(f"Guard (b): artifact hash mismatch: {label}")
    current = code_file_hashes(project_dir)
    recorded = manifest["code_files"]
    if current != recorded:
        diff = sorted(set(current) ^ set(recorded)) + sorted(k for k in current.keys() & recorded.keys()
                                                             if current[k] != recorded[k])
        raise LockedTestGuardError(f"Guard (b): code/config/lock files differ from the freeze: {diff[:10]}")
    if current["uv.lock"] != manifest["lock_sha256"]:
        raise LockedTestGuardError("Guard (b): uv.lock hash differs from lock_sha256")
    return manifest, project_dir


def check_approval(project_dir: Path, manifest: dict[str, Any]) -> None:
    """Guard (c): the orchestrator-written approval file must name this exact manifest."""
    f = project_dir / "reports" / APPROVAL_NAME
    if not f.is_file():
        raise LockedTestGuardError(f"Guard (c): {APPROVAL_NAME} not found (owner approval is required)")
    approval = json.loads(f.read_text(encoding="utf-8"))
    if approval.get("manifest_sha256") != manifest["manifest_sha256"]:
        raise LockedTestGuardError("Guard (c): approval manifest_sha256 does not match the freeze manifest")


def resolve_output_dir(base: Path, post_hoc: bool) -> Path:
    """Guard (d): first run -> `base`; any later run needs post_hoc and writes to `base/post_hoc`."""
    if not post_hoc:
        if (base / LOG_NAME).exists():
            raise LockedTestGuardError(f"Guard (d): a run already exists in {base}; a rerun requires --post-hoc")
        return base
    if not (base / LOG_NAME).exists():
        raise LockedTestGuardError("--post-hoc requires an existing primary run in the output directory")
    target = base / "post_hoc"
    if (target / LOG_NAME).exists():
        raise LockedTestGuardError(f"A post-hoc run already exists in {target}")
    return target


# ==============================================================================
# 2. Test readers (the only place the test partition is filtered)
# ==============================================================================

def _read_test_partition(filename: str, cfg_path: str | Path | None = None) -> pd.DataFrame:
    paths = resolve_project_paths(cfg_path, strict=True)
    raw = pd.read_csv(paths.c1_reports_dir / filename, low_memory=False)
    out = raw.loc[raw["partition"] == "test"].copy()
    del raw
    out["participant_id"] = out["participant_id"].astype(str)
    return out.reset_index(drop=True)


def load_test_pairs(population: str, cfg_path: str | Path | None = None) -> pd.DataFrame:
    """Test consecutive pairs of `population` ("ibd" | "all"); asserts the frozen counts (13/55, 18/74)."""
    if population not in ("ibd", "all"):
        raise ValueError(f"population must be 'ibd' or 'all', got {population!r}")
    df = _read_test_partition("c1_cohort_consecutive_0d.csv", cfg_path)
    if population == "ibd":
        df = df.loc[df["diagnosis"].isin(["CD", "UC"])].reset_index(drop=True)
    block = "primary_ibd" if population == "ibd" else "sensitivity_all"
    n_part, n_pairs = EXPECTED_TEST[block]
    if df["participant_id"].nunique() != n_part or len(df) != n_pairs:
        raise AssertionError(
            f"{block}: expected {n_part} participants / {n_pairs} pairs, got "
            f"{df['participant_id'].nunique()} / {len(df)}")
    return df.sort_values("pair_id", kind="stable").reset_index(drop=True)


def load_test_current_fc_cohort(cfg_path: str | Path | None = None) -> pd.DataFrame:
    """IBD test current-FC visits for the one-shot RQ2a replication."""
    df = _read_test_partition("c2_current_fc_cohort.csv", cfg_path)
    df = df[df["is_ibd"].astype(bool)].copy()
    df["target_fc_log10"] = df["fc_log10"].astype(float)
    if df["participant_id"].nunique() != EXPECTED_TEST["primary_ibd"][0]:
        raise AssertionError(f"C2 test cohort has {df['participant_id'].nunique()} participants, expected 13")
    return df.sort_values(["participant_id", "event_date", "visit_num"]).reset_index(drop=True)


def load_feature_inputs(cfg_path: str | Path | None = None) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    """Visit store and omics tables (index-visit features only) for arm members."""
    from micro_trace.c1.features import load_and_align_omics_tables
    from micro_trace.c1.models import load_cached_visit_store
    paths = resolve_project_paths(cfg_path, strict=True)
    store = load_cached_visit_store(paths.processed_c1_dir)
    store["participant_id"] = store["participant_id"].astype(str)
    return store, load_and_align_omics_tables(paths.config_path, cache_dir=paths.processed_c1_dir)


def load_c2_test_tables(cfg_path: str | Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Species and pathway relative-abundance tables and the guild allowlist (no outcomes)."""
    from micro_trace.c1.features import guilds_v2_path_from_config, load_guilds_v2
    paths = resolve_project_paths(cfg_path, strict=True)
    species = pd.read_csv(paths.processed_c1_dir / "species_relab.csv.gz", index_col=0)
    pathways = pd.read_csv(paths.processed_c1_dir / "pathways_unstrat_relab.csv.gz", index_col=0)
    return species, pathways, load_guilds_v2(guilds_v2_path_from_config(cfg_path))


# ==============================================================================
# 3. Scoring helpers
# ==============================================================================

def _pred_frame(pairs: pd.DataFrame, name: str, pred: np.ndarray) -> pd.DataFrame:
    y_index = _finite(pairs, "index_log10_fc_same_day")
    y_next = _finite(pairs, "future_log10_fc_plus_1")
    return pd.DataFrame({
        "pair_id": pairs["pair_id"].to_numpy(), "participant_id": pairs["participant_id"].to_numpy(),
        "model_id": name, "y_index": y_index, "y_true": y_next, "prediction": np.asarray(pred, dtype=float),
    })


def model_metrics(boot: Boot, df: pd.DataFrame) -> dict[str, Any]:
    out = oof_metrics(df)
    err = np.abs(df["y_true"].to_numpy() - df["prediction"].to_numpy())
    mb = mean_block(boot, df["participant_id"].to_numpy(), err)
    out["mae_ci"] = mb["visit"]
    out["mae_participant_weighted_ci"] = mb["participant_weighted"]
    out["ci_reported"] = bool(stratum_ci_allowed(df["participant_id"].nunique()))
    return out


def score_contrasts(frames: dict[str, pd.DataFrame], specs: list[dict[str, Any]], dev: dict[str, float],
                    block: str) -> list[dict[str, Any]]:
    """Paired participant-cluster bootstrap DeltaMAE (B = 2,000, seed 42) and the sign-replication flag."""
    rows = []
    any_frame = next(iter(frames.values()))
    cb = ClusterBootstrap(any_frame["participant_id"], B=B_BOOT, seed=SEED)
    allowed = stratum_ci_allowed(len(cb.participants))
    for s in specs:
        cand, ref = frames[s["candidate"]], frames[s["reference"]]
        for weighted in (False, True):
            r = cb.contrast(ref, cand, weighted=weighted)
            d_dev = dev[s["label"]]
            rows.append({
                "block": block, "contrast": s["label"], "candidate": s["candidate"], "reference": s["reference"],
                "claim_family": s["claim_family"], "weighted_1_over_mp": weighted,
                "n_participants": r["n_participants"], "n_pairs": int(len(cand)),
                "test_delta_mae": r["delta_mae"], "dev_delta_mae": d_dev,
                "ci_low": r["ci_low"] if allowed else None, "ci_high": r["ci_high"] if allowed else None,
                "p_unadjusted_descriptive": r["p"] if allowed else None,
                "same_sign_as_dev": bool(np.sign(r["delta_mae"]) == np.sign(d_dev) and d_dev != 0.0),
                "replication_note": "same-direction agreement of point estimates only; no test significance claimed",
            })
    return rows


def _auroc_ci(boot: Boot, pids: np.ndarray, y: np.ndarray, p: np.ndarray) -> tuple[float | None, float | None]:
    codes, _ = pd.factorize(np.asarray(pids).astype(str), sort=True)
    groups = [np.flatnonzero(codes == g) for g in range(codes.max() + 1)]
    vals = []
    for d in boot.draws(len(groups)):
        idx = np.concatenate([groups[g] for g in d])
        if 0 < y[idx].sum() < len(idx):
            vals.append(roc_auc_score(y[idx], p[idx]))
    if len(vals) < 0.9 * len(boot.draws(len(groups))):
        return None, None
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


def rq1b_block(boot: Boot, pairs: pd.DataFrame, members: dict[str, FittedMember],
               prob_art: dict[str, ProbabilityArtifact], preds: dict[str, np.ndarray],
               platt_cfg: dict[str, Any]) -> dict[str, Any]:
    """RQ1b on test: frozen residual pool + frozen Platt; `<10` rule for CIs and AUROC."""
    y_index = _finite(pairs, "index_log10_fc_same_day")
    y_next = _finite(pairs, "future_log10_fc_plus_1")
    tg = _binary_targets(y_index, y_next)
    out: dict[str, Any] = {}
    for model, art in prob_art.items():
        coefs = platt_cfg[model]["coefficients"]
        per_target = {}
        for t in PROB_TARGETS_TEST:
            cutoff, y = tg[t]
            p_raw = raw_probability(preds[model], cutoff, art.residuals, art.weights)
            p = platt_apply(p_raw, coefs[t]["coef"], coefs[t]["intercept"])
            strata = {"overall": np.ones(len(pairs), dtype=bool), "index_fc_lt_250": y_index < LOG10_251}
            blocks = {}
            for sname, mask in strata.items():
                pid, yy, pp = pairs["participant_id"].to_numpy()[mask], y[mask], p[mask]
                n_part, n_ev = int(len(np.unique(pid))), int(yy.sum())
                ci_ok = stratum_ci_allowed(n_part, n_ev)
                rec: dict[str, Any] = {"n_pairs": int(mask.sum()), "n_participants": n_part, "n_events": n_ev,
                                       "ci_reported": ci_ok}
                if mask.sum() > 0:
                    br = mean_block(boot, pid, (pp - yy) ** 2, allow_ci=ci_ok)
                    rec["brier"], rec["brier_participant_weighted"] = br["visit"], br["participant_weighted"]
                    rec["brier_constant_prevalence"] = float(np.mean((yy.mean() - yy) ** 2))
                    flag = pp >= RISK_THRESHOLD
                    rec["at_20pct_threshold"] = {
                        "n_flagged": int(flag.sum()),
                        "sensitivity": float(flag[yy == 1].mean()) if n_ev > 0 else None,
                        "specificity": float((~flag)[yy == 0].mean()) if (yy == 0).any() else None,
                    }
                    both = 0 < n_ev < len(yy)
                    rec["auroc"] = float(roc_auc_score(yy, pp)) if both and ci_ok else None
                    rec["auroc_ci"] = list(_auroc_ci(boot, pid, yy, pp)) if both and ci_ok else [None, None]
                    if not ci_ok:
                        rec["note"] = "<10 rule: counts and point metrics only; no model-comparison claim"
                blocks[sname] = rec
            per_target[t] = blocks
        out[model] = per_target
    return out


def _interval_df(pairs: pd.DataFrame, block_pop: str, system: str, model: str, y_hat: np.ndarray,
                 half: np.ndarray | float) -> pd.DataFrame:
    y_true = _finite(pairs, "future_log10_fc_plus_1")
    lower, upper = y_hat - half, y_hat + half
    df = pd.DataFrame({
        "pair_id": pairs["pair_id"].to_numpy(), "participant_id": pairs["participant_id"].to_numpy(),
        "population": block_pop, "system": system, "model": model, "y_true": y_true, "y_hat": y_hat,
        "lower": lower, "upper": upper,
        "covered": ((y_true >= lower) & (y_true <= upper)).astype(int),
    })
    for c in META_COLS:
        df[c] = pairs[c].to_numpy()
    return df


def c3_block(boot: Boot, pairs: pd.DataFrame, block: str, binfo: dict[str, Any], preds: dict[str, np.ndarray],
             sigma_art: Callable[[], SigmaArtifact]) -> dict[str, Any]:
    """C3 on test with frozen quantities. `conformal_method` selects the path; the U2/U3 path is the only one
    that loads the sigma artifact."""
    method = binfo["conformal_method"]
    if method not in ("U0", "U2"):
        raise ValueError(f"Unknown conformal_method {method!r}")
    gate = binfo["spearman_gate"]
    y_hat = preds[FINAL_MODEL_ID]
    pers = _finite(pairs, "index_log10_fc_same_day")
    frames = [
        _interval_df(pairs, block, "U0", "final", y_hat, float(binfo["q_u0"])),
        _interval_df(pairs, block, "U0", "Persistence", pers, float(binfo["q_u0_persistence"])),
    ]
    result: dict[str, Any] = {"conformal_method": method, "frozen": {
        "q_u0": binfo["q_u0"], "q_u0_persistence": binfo["q_u0_persistence"], "q_u2": binfo["q_u2"],
        "sigma_floor": binfo["sigma_floor"], "spearman_gate": gate, "tau_grid": binfo["tau_grid"]}}
    u2 = None
    if method == "U2":
        art = sigma_art()
        X, _ = art.feature_pipeline.transform(pairs, pd.DataFrame(), {}, standardize=False)
        pred = art.scale_model.predict(np.asarray(X, dtype=float))
        sigma = np.maximum(np.expm1(np.clip(pred, 0.0, 10.0)), art.sigma_floor)
        u2 = _interval_df(pairs, block, "U2", "final", y_hat, float(binfo["q_u2"]) * sigma)
        u2["sigma_hat"] = sigma
        frames.append(u2)
    wide = pd.concat(frames, ignore_index=True)
    result["systems"] = {f"{s}|{m}": system_metrics(boot, df, gate, s, m)
                         for (s, m), df in wide.groupby(["system", "model"], sort=True)}
    result["subgroups"] = subgroup_audit(boot, wide, gate).to_dict(orient="records")
    if u2 is not None:
        width = 2.0 * float(binfo["q_u2"]) * u2["sigma_hat"].to_numpy()
        err_f = np.abs(u2["y_true"].to_numpy() - y_hat)
        err_p = np.abs(u2["y_true"].to_numpy() - pers)
        rows = []
        for acc in ACCEPTANCE_GRID:
            tau = float("inf") if acc >= 1.0 else float(binfo["tau_grid"][str(acc)])
            keep = width <= tau
            rows.append({
                "acceptance_level": acc, "tau": None if np.isinf(tau) else tau, "n_accepted": int(keep.sum()),
                "abstention_rate": float(1.0 - keep.mean()),
                "mae_final_accepted": float(err_f[keep].mean()) if keep.any() else None,
                "mae_persistence_accepted": float(err_p[keep].mean()) if keep.any() else None,
            })
        result["u3_abstention"] = rows
    return result


# ==============================================================================
# 4. C2 one-shot replication (primary IBD only; Amendment 5.2 item 5)
# ==============================================================================

def _clr_with_dev_pseudocount(table: pd.DataFrame, valid_ids: list[str], kept: list[str], pc: float,
                              ids: list[str]) -> pd.DataFrame:
    """CLR over the DEVELOPMENT retained features with the DEVELOPMENT pseudocount (no test prevalence fit)."""
    absent = sorted(set(kept) - set(table.columns))
    if absent:
        raise ValueError(f"{len(absent)} development-retained features absent from the test table: {absent[:5]}")
    if not valid_ids:
        raise ValueError("No valid profiles in the test cohort for this family")
    x = np.log(table.loc[valid_ids, kept].to_numpy(dtype=float) + float(pc))
    clr = pd.DataFrame(x - x.mean(axis=1, keepdims=True), index=valid_ids, columns=kept)
    return clr.reindex(ids)


def replicate_rq2a(cohort: pd.DataFrame, species: pd.DataFrame, pathways: pd.DataFrame, guilds_cfg: dict[str, Any],
                   spec: dict[str, Any]) -> dict[str, Any]:
    """RQ2a REML on the test current-FC visits with the development feature lists and pseudocounts."""
    cohort = cohort.reset_index(drop=True)
    ids = cohort[KEY].astype(str).tolist()
    species, pathways = species.copy(), pathways.copy()
    species.index, pathways.index = species.index.astype(str), pathways.index.astype(str)
    valid = {"species": valid_profile_ids(species, ids), "pathway": valid_profile_ids(pathways, ids)}
    fam_spec = spec["families"]
    tables: dict[str, pd.DataFrame] = {}
    for fam, tab in (("species", species), ("pathway", pathways)):
        tables[fam] = _clr_with_dev_pseudocount(tab, valid[fam], fam_spec[fam]["retained_features"],
                                                fam_spec[fam]["pseudocount"], ids)
    g_table, _, _ = _guild_features(species, pathways, guilds_cfg, valid, ids)  # test prevalence is discarded
    g_kept = fam_spec["guild"]["retained_features"]
    absent = sorted(set(g_kept) - set(g_table.columns))
    if absent:
        raise ValueError(f"Development-retained guild features absent: {absent}")
    tables["guild"] = g_table[g_kept]

    rows = []
    for fam in C2_FAMILIES:
        feats = tables[fam]
        feats.index = cohort.index
        for col in fam_spec[fam]["retained_features"]:
            # Within (fixed-effects) estimate of beta_within: equal to the REML Mundlak beta_within on all 486
            # development features (max |diff| 1.4e-15) and identified at N = 13, where the full Mundlak REML is
            # not (ledger I-044, I-046; owner decision 2026-11-23). No test inference (5.2 item 5).
            r = fit_within_estimator(cohort, feats[col].to_numpy())
            d = fam_spec[fam]["dev"][col]
            rows.append({
                "family": fam, "feature": col, "beta_test": r["beta_within"], "se_test": r["se_within"],
                "p_test_descriptive": r["p_within"], "status_test": r["status"], "df_t_test": r["df_t"],
                "n_obs_test": r["n_obs"], "n_participants_test": r["n_participants"],
                "dropped_columns_test": r["dropped_columns"], "beta_dev": d["beta_within"], "fdr_dev": d["fdr_bh"],
                "dev_hit": bool(d["fdr_bh"] is not None and d["fdr_bh"] < 0.05),
            })
    res = pd.DataFrame(rows)
    summary: dict[str, Any] = {}
    for fam in C2_FAMILIES:
        sub = res[res["family"] == fam]
        ok = sub[np.isfinite(sub["beta_test"].astype(float)) & sub["beta_dev"].notna()]
        entry: dict[str, Any] = {"n_dev_tested": int(len(sub)), "n_test_fitted": int(len(ok)),
                                 "n_test_not_fitted": int(len(sub) - len(ok))}
        bd, bt = ok["beta_dev"].to_numpy(float), ok["beta_test"].to_numpy(float)
        if len(ok) >= 3 and np.std(bd) > 0 and np.std(bt) > 0:
            entry["pearson_r_beta_within"] = float(np.corrcoef(bd, bt)[0, 1])
            entry["spearman_r_beta_within"] = float(spearmanr(bd, bt).statistic)
        else:
            entry["pearson_r_beta_within"] = entry["spearman_r_beta_within"] = None
        entry["sign_concordance_all_features"] = float(np.mean(np.sign(bd) == np.sign(bt))) if len(ok) else None
        summary[fam] = entry
    hits = res[res["dev_hit"]]
    hit_rows = []
    for r in hits.itertuples(index=False):
        fitted = bool(np.isfinite(r.beta_test))
        hit_rows.append({"family": r.family, "feature": r.feature, "beta_dev": r.beta_dev, "beta_test": r.beta_test if fitted else None,
                         "status_test": r.status_test, "sign_concordant": bool(np.sign(r.beta_test) == np.sign(r.beta_dev)) if fitted else None})
    testable = [h for h in hit_rows if h["sign_concordant"] is not None]
    return {
        "scope": "primary_ibd only; one-shot directional replication; no test-set FDR (N = 13)",
        "n_test_participants": int(cohort["participant_id"].nunique()), "n_test_visits": int(len(cohort)),
        "valid_profile_visits": {k: len(v) for k, v in valid.items()},
        "dev_hits": hit_rows,
        "dev_hits_sign_concordance": {"n_hits": len(hit_rows), "n_testable": len(testable),
                                      "n_concordant": int(sum(h["sign_concordant"] for h in testable))},
        "families": summary, "features": res.to_dict(orient="records"),
    }


# ==============================================================================
# 5. Orchestration
# ==============================================================================

def _load(project_dir: Path, manifest: dict[str, Any], rel: str, cls: type) -> Any:
    obj = joblib.load(project_dir / manifest["artifact_root"] / rel)
    if not isinstance(obj, cls):
        raise TypeError(f"Artifact {rel} is {type(obj).__name__}, expected {cls.__name__}")
    return obj


def score_block(block: str, binfo: dict[str, Any], manifest: dict[str, Any], project_dir: Path,
                post_hoc: bool, feature_inputs: Callable[[], tuple[pd.DataFrame, dict[str, pd.DataFrame]]],
                ) -> dict[str, Any]:
    """Score one block on its own artifacts; test pairs are read here via `load_test_pairs`."""
    members: dict[str, FittedMember] = {m["name"]: _load(project_dir, manifest, m["artifact"]["path"], FittedMember)
                                        for m in binfo["suite"]}
    prob_art = {n: _load(project_dir, manifest, p["artifact"]["path"], ProbabilityArtifact)
                for n, p in binfo["platt"].items()}
    pairs = load_test_pairs(binfo["population"])  # the first (and only) test read of this block
    test_ids = set(pairs["participant_id"].astype(str))
    for label, trained in [(n, m.training_participants) for n, m in members.items()] + \
                          [(f"platt_{n}", a.training_participants) for n, a in prob_art.items()]:
        leaked = sorted(set(map(str, trained)) & test_ids)
        if leaked:
            raise AssertionError(f"{block}/{label}: test participants in training rows: {leaked}")
    store, omics = (None, None)
    if any(m.kind == "arm" for m in members.values()):
        store, omics = feature_inputs()
    preds = {n: m.predict(pairs, store, omics) for n, m in members.items()}
    frames = {n: _pred_frame(pairs, n, p) for n, p in preds.items()}
    boot = Boot(B=B_BOOT, seed=SEED)
    dev = {c["label"]: c["dev_delta_mae"] for c in binfo["dev_contrasts"]}
    specs = [{k: c[k] for k in ("label", "candidate", "reference", "claim_family")} for c in binfo["dev_contrasts"]]
    out = {
        "n_test_participants": int(pairs["participant_id"].nunique()), "n_test_pairs": int(len(pairs)),
        "metrics": {n: model_metrics(boot, f) for n, f in frames.items()},
        "contrasts": score_contrasts(frames, specs, dev, block),
        "rq1b": rq1b_block(boot, pairs, members, prob_art, preds, binfo["platt"]),
        "c3": c3_block(boot, pairs, block, binfo, preds,
                       lambda: _load(project_dir, manifest, binfo["sigma_artifact"]["path"], SigmaArtifact)),
        "predictions": pd.concat(frames.values(), ignore_index=True).assign(block=block, post_hoc=post_hoc),
    }
    return out


def run_locked_test(
    manifest_path: str | Path, post_hoc: bool = False, out_dir: str | Path | None = None,
    feature_inputs: Callable[[], tuple[pd.DataFrame, dict[str, pd.DataFrame]]] | None = None,
) -> dict[str, Any]:
    """Guards, then primary_ibd (+ C2 replication), then sensitivity_all; writes `test_v2/` outputs."""
    manifest, project_dir = verify_manifest(manifest_path)  # (a), (b)
    check_approval(project_dir, manifest)  # (c)
    base = Path(out_dir) if out_dir is not None else project_dir / "reports" / "test_v2"
    out = resolve_output_dir(base, post_hoc)  # (d)
    out.mkdir(parents=True, exist_ok=True)
    feature_inputs = feature_inputs or load_feature_inputs
    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    t0 = time.perf_counter()
    label = {"post_hoc": bool(post_hoc), "manifest_sha256": manifest["manifest_sha256"]}
    # an in-progress log is written BEFORE any test read, so an interrupted run still counts as opened
    log: dict[str, Any] = {**label, "git_commit": manifest["git_commit"], "start_utc": started, "end_utc": None,
                           "completed": False, "block_order": list(BLOCK_ORDER)}
    safe_json_dump(log, out / LOG_NAME, indent=2)

    results: dict[str, dict[str, Any]] = {}
    c2_result: dict[str, Any] | None = None
    for block in BLOCK_ORDER:
        results[block] = score_block(block, manifest["blocks"][block], manifest, project_dir, post_hoc, feature_inputs)
        if block == "primary_ibd":
            spec_path = project_dir / manifest["artifact_root"] / manifest["c2_replication_spec"]["path"]
            spec = json.loads(spec_path.read_text(encoding="utf-8"))
            species, pathways, guilds_cfg = load_c2_test_tables()
            c2_result = replicate_rq2a(load_test_current_fc_cohort(), species, pathways, guilds_cfg, spec)

    pd.concat([r["predictions"] for r in results.values()], ignore_index=True).to_csv(
        out / "test_predictions.csv.gz", index=False, float_format="%.12g", compression={"method": "gzip", "mtime": 0})
    safe_json_dump({**label, "blocks": {b: {"n_test_participants": r["n_test_participants"],
                                             "n_test_pairs": r["n_test_pairs"], "models": r["metrics"]}
                                        for b, r in results.items()}}, out / "test_metrics.json", indent=2)
    contrasts = pd.DataFrame([row for r in results.values() for row in r["contrasts"]])
    contrasts.assign(post_hoc=post_hoc).to_csv(out / "test_contrasts.csv", index=False, lineterminator="\n")
    safe_json_dump({**label, "blocks": {b: r["rq1b"] for b, r in results.items()}}, out / "test_rq1b.json", indent=2)
    safe_json_dump({**label, "blocks": {b: r["c3"] for b, r in results.items()}}, out / "test_c3.json", indent=2)
    safe_json_dump({**label, **c2_result}, out / "test_c2_replication.json", indent=2)
    log.update({"end_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "completed": True,
                "wall_seconds": round(time.perf_counter() - t0, 1)})
    safe_json_dump(log, out / LOG_NAME, indent=2)
    return log


def main(argv: Sequence[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Phase 6 locked test-set evaluation (run once, after approval)")
    ap.add_argument("--freeze-manifest", required=True)
    ap.add_argument("--post-hoc", action="store_true", help="rerun after the primary run; outputs labelled post_hoc")
    a = ap.parse_args(argv)
    log = run_locked_test(a.freeze_manifest, post_hoc=a.post_hoc)
    print(f"locked test complete ({'post hoc' if log['post_hoc'] else 'primary'}), {log['wall_seconds']} s")


if __name__ == "__main__":
    main()
