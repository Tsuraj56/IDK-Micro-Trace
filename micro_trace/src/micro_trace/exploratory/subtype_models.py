"""Subtype models (CD, UC, nonIBD): POST HOC and EXPLORATORY, development data only.

Departs from Amendment 1 section 10.2 ("no subtype-specific models"); owner request 2026-11-24. The rules were logged
before any result (.orchestrator/v2/decisions.md). Nothing here feeds the final model, C3 or the manuscript's primary
results, and the test partition is never read (pairs come from `load_dev_pairs`).

Run:  python -m micro_trace.exploratory.subtype_models --stage c1 [--n-jobs 3]
      python -m micro_trace.exploratory.subtype_models --stage c2
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import stats

from micro_trace.c1.run_c1_v2 import (
    ARMS, BASELINES, C1ArmTransformer, baseline_oof, holm_adjust, load_dev_pairs, load_feature_context, run_outer_fold,
    stratum_ci_allowed,
)
from micro_trace.c2.lme_signatures import benjamini_hochberg
from micro_trace.c2.run_c2_v2 import build_rq2c_features, fit_gee_independence, sort_pairs_by_participant
from micro_trace.c1.features import default_guilds_cfg
from micro_trace.loading import resolve_project_paths, safe_json_dump

SEED, B = 42, 2000
GROUPS = ("CD", "UC", "nonIBD")
SCORES = {"hbi": ("hbi", "Abdominal pain", "General wellbeing"), "sccai": ("sccai", "Bowel frequency during the day")}
# fixed from missingness only, before any result: scores that do not apply to a group are excluded
EXCLUDED = {"CD": ("sccai",), "UC": ("hbi",), "nonIBD": ("hbi", "sccai")}
CONTRASTS = (("M1__nested", "M2__nested"), ("M1__nested", "M3__nested"), ("M1__nested", "M4__nested"),
             ("M1_traj__nested", "M5__nested"), ("LAD_AR1", "M1__nested"), ("LAD_AR1_horizon", "M1__nested"))
V1_INFLUENTIAL = ("H4009", "E5002")
V1_HITS = ("Barnesiella_intestinihominis", "Dialister_invisus", "Fusicatenibacter_saccharivorans")
FAMILIES = ("species", "pathway", "guild")
OUT = "exploratory_subtype"


def group_frames(pairs: pd.DataFrame, store: pd.DataFrame, group: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Group pairs and visit store, with the group's inapplicable scores made constant.

    A constant 0 carries no information (zero variance after scaling) and is not an imputed value: the whole column
    does not apply to the group. nonIBD also has no age at diagnosis, so that column is made constant too.
    """
    g = pairs.loc[pairs["diagnosis"] == group].reset_index(drop=True).copy()
    s = store.loc[store["participant_id"].isin(set(g["participant_id"]))].reset_index(drop=True).copy()
    for key in EXCLUDED[group]:
        for col in SCORES[key]:
            g[col] = 0.0
        for col in [c for c in s.columns if c == key or c.startswith(f"{key}_")]:
            s[col] = 0.0
    if group == "nonIBD":
        for col in ("Age at diagnosis", "age_at_diagnosis"):
            if col in g.columns:
                g[col] = 0.0
    return g, s


def cluster_bootstrap_delta(ref: pd.DataFrame, cand: pd.DataFrame, b: int = B, seed: int = SEED) -> dict[str, float]:
    """MAE(ref) - MAE(cand) on the same pairs, participant-cluster bootstrap CI and two-sided p."""
    m = ref.merge(cand, on="pair_id", suffixes=("_r", "_c"), validate="one_to_one")
    if len(m) != len(ref) or len(m) != len(cand):
        raise ValueError("models are not scored on the same pairs")
    m["r"] = (m["y_true_r"] - m["prediction_r"]).abs()
    m["c"] = (m["y_true_c"] - m["prediction_c"]).abs()
    g = m.groupby("participant_id_r")[["r", "c"]].sum().assign(n=m.groupby("participant_id_r").size())
    v = g.to_numpy(float)
    idx = np.random.default_rng(seed).integers(0, len(v), size=(b, len(v)))
    d = v[idx, 0].sum(1) / v[idx, 2].sum(1) - v[idx, 1].sum(1) / v[idx, 2].sum(1)
    return {"delta_mae": float(v[:, 0].sum() / v[:, 2].sum() - v[:, 1].sum() / v[:, 2].sum()),
            "ci_low": float(np.percentile(d, 2.5)), "ci_high": float(np.percentile(d, 97.5)),
            "p": float(min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))), "n_participants": int(len(v)), "n_pairs": int(len(m))}


def mae_ci(o: pd.DataFrame, b: int = B, seed: int = SEED) -> tuple[float, float, float]:
    e = (o["y_true"] - o["prediction"]).abs()
    g = e.groupby(o["participant_id"]).agg(["sum", "size"]).to_numpy(float)
    idx = np.random.default_rng(seed).integers(0, len(g), size=(b, len(g)))
    m = g[idx, 0].sum(1) / g[idx, 1].sum(1)
    return float(e.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def direction_accuracy(o: pd.DataFrame) -> float:
    """Share of pairs whose predicted change has the true sign; undefined (NaN) for a zero prediction (persistence)."""
    if (o["delta_pred"] == 0).all():
        return float("nan")
    return float((np.sign(o["delta_pred"]) == np.sign(o["delta_true"])).mean())


def _c1_task(group: str, arm: str, fold: int, pairs: pd.DataFrame, store: pd.DataFrame, omics: dict, guilds: dict):
    """One nested outer fold; returns (table, record) or a 'not estimable' record (logged, never patched)."""
    make = lambda: C1ArmTransformer(arm, store, omics, pairs, ibd_only=(group != "nonIBD"), guilds_cfg=guilds, cache={})  # noqa: E731
    try:
        table, rec = run_outer_fold(arm, pairs, fold, make)
        return table, {"group": group, "arm": arm, "outer_fold": fold, "status": "ok", "chosen_family": rec["chosen_family"]}
    except (ValueError, KeyError) as exc:
        return None, {"group": group, "arm": arm, "outer_fold": fold, "status": "not_estimable", "reason": f"{type(exc).__name__}: {exc}"}


def run_c1(out_dir: Path, n_jobs: int) -> None:
    pairs = load_dev_pairs(population="all")
    ctx = load_feature_context(None, pairs)
    oofs, records, jobs = [], [], []
    frames = {g: group_frames(pairs, ctx.visit_store_df, g) for g in GROUPS}
    for g, (gp, gs) in frames.items():
        base = baseline_oof(gp)
        base["group"] = g
        oofs.append(base)
        jobs += [(g, a, int(k)) for a in ARMS for k in sorted(gp["cv_fold"].unique())]
    res = Parallel(n_jobs=n_jobs)(delayed(_c1_task)(g, a, k, *frames[g], ctx.omics_dict, ctx.guilds_cfg) for g, a, k in jobs)
    for t, r in res:
        records.append(r)
        if t is not None:
            oofs.append(t.assign(group=r["group"]))
    oof = pd.concat(oofs, ignore_index=True)
    # an arm is reported for a group only if every fold could be fitted; otherwise "not estimable"
    bad = {(r["group"], r["arm"]) for r in records if r["status"] != "ok"}
    keep = np.array([(g, a) not in bad for g, a in zip(oof["group"], oof["arm"])])
    oof = oof.loc[keep].sort_values(["group", "model_id", "pair_id"], kind="stable").reset_index(drop=True)
    pooled = pd.read_csv(resolve_project_paths(None, strict=True).repo_root / "micro_trace/reports/c1_v2/primary/c1_oof_predictions.csv.gz")
    metrics, contrasts = [], []
    for g in GROUPS:
        o = oof[oof["group"] == g]
        gp = frames[g][0]
        n_p = gp["participant_id"].nunique()
        ci_ok = stratum_ci_allowed(n_p)
        pop = "ibd" if g != "nonIBD" else "all"
        for mid, x in o.groupby("model_id", sort=True):
            if mid not in BASELINES and not mid.endswith("__nested"):
                continue
            m, lo, hi = mae_ci(x)
            pm = pooled[(pooled["population"] == pop) & (pooled["model_id"] == mid) & pooled["pair_id"].isin(set(x["pair_id"]))]
            if not pm.empty and len(pm) != len(x):
                raise ValueError(f"pooled {mid} covers {len(pm)} of {len(x)} {g} pairs")
            metrics.append({"group": g, "model_id": mid, "n_pairs": len(x), "n_participants": n_p, "mae": m,
                            "ci_low": lo if ci_ok else np.nan, "ci_high": hi if ci_ok else np.nan,
                            "direction_accuracy": direction_accuracy(x),
                            "pooled_model_mae_same_pairs": float((pm["y_true"] - pm["prediction"]).abs().mean()) if not pm.empty else np.nan})
        rows = []
        for ref, cand in CONTRASTS:
            a, b_ = o[o["model_id"] == ref], o[o["model_id"] == cand]
            if a.empty or b_.empty:
                rows.append({"group": g, "reference": ref, "candidate": cand, "status": "not_estimable"})
                continue
            rows.append({"group": g, "reference": ref, "candidate": cand, "status": "ok", **cluster_bootstrap_delta(a, b_)})
        ps = [r["p"] for r in rows if r["status"] == "ok"]
        holm = iter(holm_adjust(ps)) if ps else iter(())
        contrasts += [r | ({"p_holm_within_group": next(holm)} if r["status"] == "ok" else {}) for r in rows]
    out_dir.mkdir(parents=True, exist_ok=True)
    oof.to_csv(out_dir / "c1_oof.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    pd.DataFrame(metrics).to_csv(out_dir / "c1_metrics.csv", index=False, lineterminator="\n")
    pd.DataFrame(contrasts).to_csv(out_dir / "c1_contrasts.csv", index=False, lineterminator="\n")
    safe_json_dump({"status": "post_hoc_exploratory", "seed": SEED, "B": B, "excluded_scores": {k: list(v) for k, v in EXCLUDED.items()},
                    "not_estimable": sorted({(g, a) for g, a in bad}), "records": records}, out_dir / "c1_run_log.json", indent=2)


def independent_columns(X: np.ndarray, names: Sequence[str], required: Sequence[str], tol: float = 1e-8) -> list[int]:
    """Indices of columns kept left to right; a column that adds no rank is dropped, and a required one raises."""
    keep: list[int] = []
    for j in range(X.shape[1]):
        trial = X[:, keep + [j]]
        if np.linalg.matrix_rank(trial, tol=tol * max(1.0, np.abs(trial).max())) == len(keep) + 1:
            keep.append(j)
        elif names[j] in required:
            raise ValueError(f"required column {names[j]} is collinear or constant")
    return keep


def next_visit_design(rows: pd.DataFrame, x: np.ndarray) -> tuple[np.ndarray, list[str], int]:
    """RQ2c covariates without the diagnosis term. Returns (X, names, k_between) with k_between the participant-level columns."""
    if rows[["log_read_depth", "antibiotics", "immunosuppressants", "consent_age", "sex_male", "site_name"]].isna().any().any():
        raise ValueError("a covariate is missing; not imputed")
    n = len(rows)
    sd = float(np.std(x, ddof=1))
    if not sd > 0:
        raise ValueError("feature has no variance")
    cols: dict[str, np.ndarray] = {
        "intercept": np.ones(n), "feature_t": x / sd, "y_index": rows["index_log10_fc_same_day"].to_numpy(float),
        "log1p_elapsed_days": np.log1p(rows["elapsed_days"].to_numpy(float)), "log_read_depth": rows["log_read_depth"].to_numpy(float),
        "antibiotics": rows["antibiotics"].to_numpy(float), "immunosuppressants": rows["immunosuppressants"].to_numpy(float),
        "consent_age": rows["consent_age"].to_numpy(float), "sex_male": rows["sex_male"].to_numpy(float)}
    for level in sorted(rows["site_name"].astype(str).unique())[1:]:
        cols[f"site_{level}"] = (rows["site_name"].astype(str) == level).to_numpy(float)
    names = list(cols)
    X = np.column_stack([cols[k] for k in names])
    keep = independent_columns(X, names, ("intercept", "feature_t", "y_index", "log1p_elapsed_days"))
    names = [names[j] for j in keep]
    between = [c for c in names if c in ("intercept", "consent_age", "sex_male") or c.startswith("site_")]
    return X[:, keep], names, len(between)


def fit_group_next_visit(pairs: pd.DataFrame, tables: dict[str, dict[str, Any]]) -> pd.DataFrame:
    """Per-feature main-effects GEE; p from a t reference with df = G - k_between (small-sample), BH per family."""
    pairs = pairs.reset_index(drop=True)
    delta = (pairs["future_log10_fc_plus_1"] - pairs["index_log10_fc_same_day"]).to_numpy(float)
    out = []
    for fam in FAMILIES:
        for feat in tables[fam]["kept"]:
            x = tables[fam]["features"][feat].to_numpy(float)
            ok = np.isfinite(x)
            rows = pairs.loc[ok].reset_index(drop=True)
            base = {"family": fam, "feature": feat, "n_obs": int(ok.sum()), "n_participants": int(rows["participant_id"].nunique())}
            try:
                X, names, kb = next_visit_design(rows, x[ok])
                df = base["n_participants"] - kb
                if df < 1 or len(rows) - X.shape[1] < 1:
                    raise ValueError("no degrees of freedom")
                r = fit_gee_independence(delta[ok], X, rows["participant_id"].to_numpy(), names, "feature_t")
                out.append(base | {"status": "ok", "coef": r["coef"], "se": r["se"], "cov_type_used": r["cov_type_used"], "df_t": df,
                                   "p_t": float(2 * stats.t.sf(abs(r["z"]), df)), "p_normal": r["p"]})
            except ValueError as exc:
                out.append(base | {"status": "not_estimable", "reason": str(exc)})
    d = pd.DataFrame(out)
    d["fdr_bh"] = np.nan
    for fam in FAMILIES:
        m = (d["family"] == fam).to_numpy()
        # not-estimable features stay in the BH family with p = 1 (as in RQ2a); their own p and FDR stay NaN
        q = benjamini_hochberg(d.loc[m, "p_t"].fillna(1.0).to_numpy())
        d.loc[m, "fdr_bh"] = np.where(d.loc[m, "p_t"].notna(), q, np.nan)
    return d


def run_c2(out_dir: Path) -> None:
    pairs = load_dev_pairs(population="all")
    paths = resolve_project_paths(None, strict=True)
    species = pd.read_csv(paths.processed_c1_dir / "species_relab.csv.gz", index_col=0)
    pathways = pd.read_csv(paths.processed_c1_dir / "pathways_unstrat_relab.csv.gz", index_col=0)
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = {g: pairs[pairs["diagnosis"] == g] for g in GROUPS}
    for pid in V1_INFLUENTIAL:
        jobs[f"nonIBD_minus_{pid}"] = pairs[(pairs["diagnosis"] == "nonIBD") & (pairs["participant_id"].astype(str) != pid)]
    summary: dict[str, Any] = {"status": "post_hoc_exploratory", "inference": "GEE bias-reduced covariance, t reference df = G - k_between, BH per family; no FDR claim", "groups": {}}
    for name, g in jobs.items():
        g = sort_pairs_by_participant(g).reset_index(drop=True)
        tables, valid = build_rq2c_features(g, species, pathways, default_guilds_cfg())
        d = fit_group_next_visit(g, tables)
        d.to_csv(out_dir / f"c2_next_visit_{name}.csv", index=False, lineterminator="\n")
        fam = {f: {"tested": int((x["status"] == "ok").sum()), "not_estimable": int((x["status"] != "ok").sum()), "hits_fdr_0.05": int((x["fdr_bh"] < 0.05).sum()),
                   "robust_fallback": int((x.get("cov_type_used") == "robust").sum()), "lowest_fdr": float(x["fdr_bh"].min()) if x["fdr_bh"].notna().any() else None}
               for f, x in d.groupby("family")}
        v1 = {}
        for hit in V1_HITS:
            r = d[d["feature"].str.endswith(hit)]
            v1[hit] = None if r.empty else {k: (float(r.iloc[0][k]) if pd.notna(r.iloc[0].get(k)) else None) for k in ("coef", "p_t", "p_normal", "fdr_bh")}
        summary["groups"][name] = {"pairs": int(len(g)), "participants": int(g["participant_id"].nunique()), "families": fam, "v1_hits": v1}
    safe_json_dump(summary, out_dir / "c2_summary.json", indent=2)


def main(argv: Sequence[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description="Post hoc exploratory subtype models (development data only)")
    ap.add_argument("--stage", choices=["c1", "c2"], required=True)
    ap.add_argument("--n-jobs", type=int, default=3)
    ap.add_argument("--out-dir", default=None)
    a = ap.parse_args(argv)
    out = Path(a.out_dir) if a.out_dir else resolve_project_paths(None, strict=True).repo_root / "micro_trace/reports" / OUT
    run_c1(out, a.n_jobs) if a.stage == "c1" else run_c2(out)


if __name__ == "__main__":
    main()
