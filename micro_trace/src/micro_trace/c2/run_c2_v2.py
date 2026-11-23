"""C2 v2 runner (Protocol Amendment 1 section 5.1): RQ2a within-participant associations.

Stage `rq2a`: for the IBD development current-FC visits, fit species (CLR), unstratified pathways
(CLR) and guilds (log10 sums, one log-ratio) against same-visit log10(FC+1) with the exact 1D profile
REML Mundlak model (Wald-t, df = G - p_between), BH-FDR on `p_within` inside each family. Features
are retained when non-zero in >= 10% of the analysis visits (Amendment O-5); dropped features are
listed in the summary and never enter a BH family. Development rows only; FC values are never printed.
Later tasks add the stages `robustness`, `rq2b`, `rq2c`.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import logging
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from micro_trace.c1.features import (
    compute_guilds,
    guilds_v2_path_from_config,
    load_guilds_v2,
    pathway_token,
)
from micro_trace.c2.lme_signatures import (
    attach_features,
    build_c2_current_fc_cohort,
    fit_transform_clr_train_only,
    run_lme_family_scan,
)
from micro_trace.loading import resolve_project_paths, safe_json_dump

logger = logging.getLogger(__name__)

SEED = 42
PREVALENCE_THRESHOLD = 0.10
FAMILIES = ("guild", "species", "pathway")
EXPECTED_IBD = {"visits": 317, "participants": 56, "CD": 34, "UC": 22}  # participants per subtype
EXPECTED_IBD_VISITS_BY_DX = {"CD": 196, "UC": 121}
LABELS_RELPATH = Path("micro_trace/configs/pathway_taxonomic_labels.csv")
DEFAULT_OUT_RELPATH = Path("micro_trace/reports/c2_v2")
KEY = "clean_mgx_sample_id"
OUTPUT_COLUMNS = [
    "population", "family", "feature", "prevalence", "beta_within", "se_within", "ci_low", "ci_high",
    "t_within", "df_t", "p_within", "fdr_bh", "beta_between", "status", "boundary", "n_obs",
    "n_participants", "p_between", "dropped_columns", "pathway_label",
]
_PACKAGES = ("numpy", "pandas", "scipy", "joblib", "statsmodels", "PyYAML")


def _prevalence(mat: pd.DataFrame) -> pd.Series:
    """Fraction of rows (visits) in which each column is strictly positive."""
    return (mat.astype(float) > 0.0).mean(axis=0)


def _clr_family(relab: pd.DataFrame, sample_ids: list[str]) -> tuple[pd.DataFrame, pd.Series, list[str], float]:
    """Retention (>= 10% of the cohort's visits) and half-min-positive CLR on the cohort's samples only."""
    clr, _, kept, pseudocount = fit_transform_clr_train_only(
        relab, sample_ids, None, prevalence_threshold=PREVALENCE_THRESHOLD
    )
    return clr, _prevalence(relab.loc[sample_ids]), kept, float(pseudocount)


def _guild_features(
    species: pd.DataFrame, pathways: pd.DataFrame, guilds_cfg: dict[str, Any], sample_ids: list[str]
) -> tuple[pd.DataFrame, pd.Series, list[str]]:
    """Guild `_log` columns plus the derived ratios and each candidate's prevalence over the visits.

    A guild is retained when its summed member abundance is non-zero in >= 10% of the visits; a
    derived ratio when at least one of its two summed guilds is non-zero in >= 10% of the visits
    (the ratio is constant, log10(1), only where both are zero).
    """
    full = compute_guilds(species, pathways, guilds_cfg)
    sub = full.loc[sample_ids]
    cols: list[str] = []
    prev: dict[str, float] = {}
    for gid in guilds_cfg["guilds"]:
        cols.append(f"{gid}_log")
        prev[f"{gid}_log"] = float((sub[f"{gid}_relab"] > 0.0).mean())
    for rid, r in guilds_cfg["derived_ratios"].items():
        cols.append(rid)
        either = (sub[f"{r['numerator']}_relab"] > 0.0) | (sub[f"{r['denominator']}_relab"] > 0.0)
        prev[rid] = float(either.mean())
    prevalence = pd.Series(prev)[cols]
    retained = [c for c in cols if prevalence[c] >= PREVALENCE_THRESHOLD]
    return full[cols], prevalence, retained


def _versions() -> dict[str, str]:
    out = {"python": sys.version.split()[0], "platform": platform.platform()}
    for pkg in _PACKAGES:
        out[pkg] = importlib.metadata.version(pkg)
    return out


def attach_pathway_labels(df: pd.DataFrame, labels: pd.DataFrame) -> pd.DataFrame:
    """Add `pathway_label` (P-2) from the frozen table by MetaCyc ID; every pathway must be labelled."""
    needed = {"pathway_id", "label"}
    if not needed <= set(labels.columns):
        raise KeyError(f"pathway label table needs columns {sorted(needed)}")
    if labels["pathway_id"].duplicated().any():
        raise ValueError("pathway label table has duplicate pathway_id values")
    mapping = dict(zip(labels["pathway_id"].astype(str), labels["label"].astype(str)))
    out = df.copy()
    ids = out["feature"].map(pathway_token)
    missing = sorted(set(ids[~ids.isin(mapping)]))
    if missing:
        raise ValueError(f"{len(missing)} pathways have no frozen label (P-2): {missing[:5]}")
    out["pathway_label"] = ids.map(mapping)
    return out


def _cohort_counts(cohort: pd.DataFrame) -> dict[str, Any]:
    per_p = cohort.drop_duplicates("participant_id")
    counts: dict[str, Any] = {
        "visits": int(len(cohort)),
        "participants": int(cohort["participant_id"].nunique()),
    }
    if "diagnosis" in cohort.columns:
        for dx in ("CD", "UC"):
            counts[dx] = int((per_p["diagnosis"] == dx).sum())
        counts["visits_by_diagnosis"] = {
            str(k): int(v) for k, v in cohort["diagnosis"].value_counts().sort_index().items()
        }
    return counts


def _family_counts(res: pd.DataFrame, n_candidates: int, n_retained: int) -> dict[str, Any]:
    fdr = res["fdr_bh"]
    out: dict[str, Any] = {
        "n_candidates": int(n_candidates),
        "n_retained": int(n_retained),
        "n_tested": int(len(res)),
        "n_not_converged": int((res["status"] == "not_converged").sum()),
        "n_insufficient": int((res["status"] == "insufficient_data").sum()),
        "n_boundary": int((res["status"] == "boundary").sum()),
        "hits_fdr_0.05": int((fdr < 0.05).sum()),
        "hits_fdr_0.10": int((fdr < 0.10).sum()),
    }
    if "pathway_label" in res.columns:
        for thr in (0.05, 0.10):
            hit = res[fdr < thr]
            out[f"hits_fdr_{thr:.2f}_by_label"] = {
                str(k): int(v) for k, v in hit["pathway_label"].value_counts().sort_index().items()
            }
    return out


def run_rq2a_tables(
    cohort: pd.DataFrame,
    species: pd.DataFrame,
    pathways: pd.DataFrame,
    labels: pd.DataFrame,
    guilds_cfg: dict[str, Any],
    population: str,
    out_dir: Path,
    n_jobs: int = -1,
) -> dict[str, Any]:
    """Fit the three RQ2a families on `cohort` and write `c2_lme_all.csv` and `c2_summary.json`."""
    ids = cohort[KEY].astype(str).tolist()
    if len(set(ids)) != len(ids):
        raise ValueError(f"{KEY} is not unique in the analysis cohort")
    species = species.copy()
    pathways = pathways.copy()
    species.index = species.index.astype(str)
    pathways.index = pathways.index.astype(str)
    for name, table in (("species", species), ("pathway", pathways)):
        absent = sorted(set(ids) - set(table.index))
        if absent:
            raise ValueError(f"{len(absent)} cohort samples missing from the {name} table: {absent[:5]}")

    sp_clr, sp_prev, sp_kept, sp_pc = _clr_family(species, ids)
    pw_clr, pw_prev, pw_kept, pw_pc = _clr_family(pathways, ids)
    g_table, g_prev, g_kept = _guild_features(species, pathways, guilds_cfg, ids)

    families = {
        "species": (sp_clr, sp_prev, list(species.columns), sp_kept),
        "pathway": (pw_clr, pw_prev, list(pathways.columns), pw_kept),
        "guild": (g_table, g_prev, list(g_table.columns), g_kept),
    }
    key_cols = cohort[["participant_id", KEY]]
    frames: list[pd.DataFrame] = []
    family_summary: dict[str, Any] = {}
    dropped: dict[str, list[dict[str, Any]]] = {}
    for fam in FAMILIES:
        table, prevalence, candidates, kept = families[fam]
        kept_set = set(kept)
        dropped[fam] = [
            {"feature": c, "prevalence": float(prevalence[c])} for c in candidates if c not in kept_set
        ]
        feats = attach_features(key_cols, table[kept], key=KEY)[kept]
        res = run_lme_family_scan(cohort, feats, fam, "current_fc", n_jobs=n_jobs)
        res["prevalence"] = res["feature"].map(prevalence)
        res["population"] = population
        res["pathway_label"] = np.nan
        if fam == "pathway":
            res = attach_pathway_labels(res.drop(columns="pathway_label"), labels)
        family_summary[fam] = _family_counts(res, len(candidates), len(kept))
        frames.append(res)

    out = pd.concat(frames, ignore_index=True)
    out["_order"] = out["family"].map({f: i for i, f in enumerate(FAMILIES)})
    out = out.sort_values(["_order", "feature"]).reset_index(drop=True)[OUTPUT_COLUMNS]

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out.to_csv(out_dir / "c2_lme_all.csv", index=False, lineterminator="\n")

    sulfur = {}
    for gid in guilds_cfg["guilds"]:
        if "sulfur" in gid:
            retained = f"{gid}_log" in g_kept
            sulfur[gid] = {
                "prevalence": float(g_prev[f"{gid}_log"]),
                "retained": retained,
                "note": "" if retained else "insufficient prevalence (Amendment G-1)",
            }
    summary = {
        "stage": "rq2a",
        "population": population,
        "outcome": "target_fc_log10",
        "seed": SEED,
        "prevalence_threshold": PREVALENCE_THRESHOLD,
        "cohort": _cohort_counts(cohort),
        "families": family_summary,
        "dropped_features": dropped,
        "sulfur_guild_prevalence": sulfur,
        "guild_prevalence": {c: float(v) for c, v in g_prev.items()},
        "pseudocounts": {"species": sp_pc, "pathway": pw_pc, "transform": "half_min_positive_clr"},
        "environment": _versions(),
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    safe_json_dump(summary, out_dir / "c2_summary.json")
    return summary


def run_rq2a(
    cfg_path: str | Path | None = None, population: str = "ibd", out_dir: str | Path | None = None
) -> dict[str, Any]:
    """Run RQ2a on development current-FC visits; population "ibd" (primary) or "all"."""
    if population not in ("ibd", "all"):
        raise ValueError(f"population must be 'ibd' or 'all', got {population!r}")
    paths = resolve_project_paths(cfg_path, strict=True)
    cohort = build_c2_current_fc_cohort(
        paths.c1_reports_dir / "c2_current_fc_cohort.csv", dev_only=True, ibd_only=(population == "ibd")
    )
    counts = _cohort_counts(cohort)
    if population == "ibd":
        got = {k: counts[k] for k in EXPECTED_IBD}
        if got != EXPECTED_IBD or counts["visits_by_diagnosis"] != EXPECTED_IBD_VISITS_BY_DX:
            raise ValueError(
                f"IBD development cohort counts {got} / {counts['visits_by_diagnosis']} differ from the "
                f"frozen {EXPECTED_IBD} / {EXPECTED_IBD_VISITS_BY_DX}"
            )
    species = pd.read_csv(paths.processed_c1_dir / "species_relab.csv.gz", index_col=0)
    pathways = pd.read_csv(paths.processed_c1_dir / "pathways_unstrat_relab.csv.gz", index_col=0)
    labels = pd.read_csv(paths.repo_root / LABELS_RELPATH)
    guilds_cfg = load_guilds_v2(guilds_v2_path_from_config(cfg_path))
    target = Path(out_dir) if out_dir is not None else paths.repo_root / DEFAULT_OUT_RELPATH
    return run_rq2a_tables(cohort, species, pathways, labels, guilds_cfg, population, target)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="MICRO-TRACE C2 v2 runner")
    parser.add_argument("--stage", required=True, choices=["rq2a"])
    parser.add_argument("--population", default="ibd", choices=["ibd", "all"])
    parser.add_argument("--out-dir", default=None)
    parser.add_argument("--config", default=None)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    summary = run_rq2a(args.config, args.population, args.out_dir)
    for fam, counts in summary["families"].items():
        print(fam, {k: v for k, v in counts.items() if not isinstance(v, dict)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
