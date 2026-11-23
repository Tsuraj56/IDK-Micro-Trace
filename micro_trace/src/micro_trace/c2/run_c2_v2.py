"""C2 v2 runner (Protocol Amendment 1 section 5.1): RQ2a within-participant associations.

Stage `rq2a`: for the IBD development current-FC visits, fit species (CLR), unstratified pathways
(CLR) and guilds (log10 sums, one log-ratio) against same-visit log10(FC+1) with the exact 1D profile
REML Mundlak model (Wald-t, df = G - p_between), BH-FDR on `p_within` inside each family. Features
are retained when non-zero in >= 10% of the analysis visits (Amendment O-5); dropped features are
listed in the summary and never enter a BH family. Development rows only; FC values are never printed.
Stage `robustness` (Amendment 1 section 5.2 items 1-4 and P-1): zero-handling/transform sweep, LOO,
all-participant, half-sample stability, FC-floor, and the per-hit robust / method-sensitive label.
Later tasks add the stages `rq2b`, `rq2c`.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import math
import logging
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from micro_trace.c1.features import (
    compute_guilds,
    guilds_v2_path_from_config,
    load_guilds_v2,
    pathway_token,
)
from micro_trace.c2.lme_signatures import (
    build_c2_current_fc_cohort,
    fit_transform_clr_train_only,
    run_lme_family_scan,
)
from micro_trace.loading import resolve_project_paths, safe_json_dump

logger = logging.getLogger(__name__)

SEED = 42
PREVALENCE_THRESHOLD = 0.10
FAMILIES = ("guild", "species", "pathway")
EXPECTED_IBD = {"visits": 318, "participants": 56, "CD": 34, "UC": 22}  # participants per subtype
EXPECTED_IBD_VISITS_BY_DX = {"CD": 197, "UC": 121}
EXPECTED_IBD_VALID = {"species": 316, "pathway": 314}  # visits with a non-failed profile (ledger I-038)
LABELS_RELPATH = Path("micro_trace/configs/pathway_taxonomic_labels.csv")
DEFAULT_OUT_RELPATH = Path("micro_trace/reports/c2_v2")
KEY = "clean_mgx_sample_id"
ZERO_HANDLINGS = ("half_min_clr", "pc_1e-5", "mult_repl", "log10")
SWEEP_VARIANTS = ("pc_1e-5", "mult_repl", "log10")  # Amendment 5.2 item 1
FC_FLOOR = 15.6  # P-1: nominal lower quantification limit, ug/g
MAX_ROBUSTNESS_JOBS = 6
N_HALF_PAIRS = 50
FDR_ALPHA = 0.05
ROBUSTNESS_RELDIR = Path("robustness")
ROBUSTNESS_PARTS = ("variants", "loo", "all75", "halfsample", "lloq")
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


def multiplicative_replacement(comp: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    """Martin-Fernandez et al. (2003) simple multiplicative replacement (Amendment 5.2 item 1).

    delta = 0.65 * the global minimum positive value of `comp`; each zero becomes delta and the
    non-zeros of a sample are multiplied by `1 - (n_zeros * delta) / c`, where `c` is that
    sample's closure constant (its row total). The retained matrix is a subcomposition whose rows
    sum to less than 1, so `c` is the observed row total; every row keeps its total exactly.
    """
    x = comp.to_numpy(dtype=float)
    if (x < 0).any() or not np.isfinite(x).all():
        raise ValueError("multiplicative replacement needs finite non-negative values")
    pos = x[x > 0.0]
    if pos.size == 0:
        raise ValueError("multiplicative replacement needs at least one positive value")
    delta = 0.65 * float(pos.min())
    zero = x == 0.0
    total = x.sum(axis=1)
    if (total <= 0.0).any():
        raise ValueError("multiplicative replacement: a sample has no positive value")
    scale = 1.0 - zero.sum(axis=1) * delta / total
    if (scale <= 0.0).any():
        raise ValueError("multiplicative replacement: sum of replaced zeros reaches 1 in a sample")
    out = np.where(zero, delta, x * scale[:, None])
    return pd.DataFrame(out, index=comp.index, columns=comp.columns), delta


def _log_clr(x: np.ndarray) -> np.ndarray:
    lx = np.log(x)
    return lx - lx.mean(axis=1, keepdims=True)


def transform_family(
    relab: pd.DataFrame, sample_ids: list[str], zero_handling: str = "half_min_clr"
) -> tuple[pd.DataFrame, pd.Series, list[str], float]:
    """Retention (>= 10% of the cohort's visits) and the chosen zero handling / transform.

    `half_min_clr` is primary; `pc_1e-5` (pseudocount 1e-5 then CLR), `mult_repl` (multiplicative
    replacement then CLR) and `log10` (`log10(relab + 1e-6)`, no CLR) are the section 5.2 sweep.
    Returns (table, prevalence, kept, parameter) where the parameter is the pseudocount, delta, or
    the log10 offset.
    """
    if zero_handling not in ZERO_HANDLINGS:
        raise ValueError(f"zero_handling must be one of {ZERO_HANDLINGS}, got {zero_handling!r}")
    if zero_handling == "half_min_clr":
        return _clr_family(relab, sample_ids)
    sub = relab.loc[sample_ids].astype(float)
    prevalence = _prevalence(sub)
    kept = prevalence[prevalence >= PREVALENCE_THRESHOLD].index.tolist()
    if not kept:
        raise ValueError(f"No features passed prevalence >= {PREVALENCE_THRESHOLD}")
    mat = sub[kept]
    if zero_handling == "pc_1e-5":
        param = 1e-5
        table = pd.DataFrame(_log_clr(mat.to_numpy() + param), index=mat.index, columns=kept)
    elif zero_handling == "mult_repl":
        repl, param = multiplicative_replacement(mat)
        table = pd.DataFrame(_log_clr(repl.to_numpy()), index=mat.index, columns=kept)
    else:
        param = 1e-6
        table = pd.DataFrame(np.log10(mat.to_numpy() + param), index=mat.index, columns=kept)
    return table, prevalence, kept, float(param)


def apply_fc_floor(cohort: pd.DataFrame, floor: float = FC_FLOOR) -> pd.DataFrame:
    """P-1 sensitivity: same-visit FC < `floor` is set to `floor` before log10(FC + 1).

    The outcome is stored as log10(FC + 1), so the rule is a floor at log10(floor + 1).
    """
    if "target_fc_log10" not in cohort.columns:
        raise KeyError("cohort is missing target_fc_log10")
    out = cohort.copy()
    out["target_fc_log10"] = np.maximum(out["target_fc_log10"].to_numpy(dtype=float), math.log10(floor + 1.0))
    return out


def valid_profile_ids(table: pd.DataFrame, sample_ids: list[str]) -> list[str]:
    """The cohort's samples whose full profile in `table` sums to > 0 (failed profiles sum to 0)."""
    sums = table.loc[sample_ids].astype(float).sum(axis=1)
    return [sid for sid in sample_ids if float(sums[sid]) > 0.0]


def _guild_kind(guilds_cfg: dict[str, Any], gid: str) -> str:
    return "species" if guilds_cfg["guilds"][gid]["type"] == "taxonomic" else "pathway"


def _guild_features(
    species: pd.DataFrame,
    pathways: pd.DataFrame,
    guilds_cfg: dict[str, Any],
    valid_ids: dict[str, list[str]],
    sample_ids: list[str],
) -> tuple[pd.DataFrame, pd.Series, list[str]]:
    """Guild `_log` columns plus the derived ratios and each candidate's prevalence.

    Taxonomic guilds (and ratios of taxonomic guilds) use the species-valid visits, functional
    guilds the pathway-valid visits (`valid_ids`); other visits are NaN in that column and are
    never in its prevalence denominator. A guild is retained when its summed member abundance is
    non-zero in >= 10% of its valid visits; a derived ratio when at least one of its two summed
    guilds is (the ratio is constant, log10(1), only where both are zero).
    """
    full = compute_guilds(species, pathways, guilds_cfg)
    table = full.loc[sample_ids, :].copy()
    cols: list[str] = []
    prev: dict[str, float] = {}
    for gid in guilds_cfg["guilds"]:
        col = f"{gid}_log"
        cols.append(col)
        ok = valid_ids[_guild_kind(guilds_cfg, gid)]
        prev[col] = float((table.loc[ok, f"{gid}_relab"] > 0.0).mean())
        table.loc[~table.index.isin(ok), col] = np.nan
    for rid, r in guilds_cfg["derived_ratios"].items():
        kind = _guild_kind(guilds_cfg, r["numerator"])
        if kind != _guild_kind(guilds_cfg, r["denominator"]):
            raise ValueError(f"derived ratio {rid} mixes taxonomic and functional guilds")
        cols.append(rid)
        ok = valid_ids[kind]
        sub = table.loc[ok]
        either = (sub[f"{r['numerator']}_relab"] > 0.0) | (sub[f"{r['denominator']}_relab"] > 0.0)
        prev[rid] = float(either.mean())
        table.loc[~table.index.isin(ok), rid] = np.nan
    prevalence = pd.Series(prev)[cols]
    retained = [c for c in cols if prevalence[c] >= PREVALENCE_THRESHOLD]
    return table[cols], prevalence, retained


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


def fit_rq2a(
    cohort: pd.DataFrame,
    species: pd.DataFrame,
    pathways: pd.DataFrame,
    labels: pd.DataFrame,
    guilds_cfg: dict[str, Any],
    population: str,
    n_jobs: int = -1,
    zero_handling: str = "half_min_clr",
) -> tuple[pd.DataFrame, dict[str, Any], dict[str, list[dict[str, Any]]], dict[str, Any]]:
    """Fit the three RQ2a families on `cohort` (retention and transform refitted on its visits).

    Guild features do not depend on `zero_handling` (log10 sums with a fixed pseudocount).
    Returns (result table, family summary, dropped features, extras).
    """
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

    # Per-family failed-profile rule (ledger I-038): a visit whose full profile in a family's cache
    # table sums to 0 is excluded from that family only; retention and the transform use valid visits.
    valid = {"species": valid_profile_ids(species, ids), "pathway": valid_profile_ids(pathways, ids)}
    sp_clr, sp_prev, sp_kept, sp_pc = transform_family(species, valid["species"], zero_handling)
    pw_clr, pw_prev, pw_kept, pw_pc = transform_family(pathways, valid["pathway"], zero_handling)
    g_table, g_prev, g_kept = _guild_features(species, pathways, guilds_cfg, valid, ids)

    families = {
        "species": (sp_clr, sp_prev, list(species.columns), sp_kept),
        "pathway": (pw_clr, pw_prev, list(pathways.columns), pw_kept),
        "guild": (g_table, g_prev, list(g_table.columns), g_kept),
    }
    pid_of = dict(zip(ids, cohort["participant_id"].astype(str)))
    frames: list[pd.DataFrame] = []
    family_summary: dict[str, Any] = {}
    dropped: dict[str, list[dict[str, Any]]] = {}
    for fam in FAMILIES:
        table, prevalence, candidates, kept = families[fam]
        kept_set = set(kept)
        dropped[fam] = [
            {"feature": c, "prevalence": float(prevalence[c])} for c in candidates if c not in kept_set
        ]
        feats = table[kept].reindex(ids)  # NaN for failed-profile visits: dropped per feature in the fit
        feats.index = cohort.index
        res = run_lme_family_scan(cohort, feats, fam, "current_fc", n_jobs=n_jobs)
        res["prevalence"] = res["feature"].map(prevalence)
        res["population"] = population
        res["pathway_label"] = np.nan
        if fam == "pathway":
            res = attach_pathway_labels(res.drop(columns="pathway_label"), labels)
        family_summary[fam] = _family_counts(res, len(candidates), len(kept))
        if fam == "guild":
            family_summary[fam]["n_obs_by_basis"] = {k: len(v) for k, v in valid.items()}
        else:
            ok = valid[fam]
            family_summary[fam]["n_obs"] = len(ok)
            family_summary[fam]["n_participants"] = len({pid_of[i] for i in ok})
        failed = {k: sorted(set(ids) - set(v)) for k, v in valid.items()}
        family_summary[fam]["excluded_failed_profile_samples"] = (
            failed if fam == "guild" else failed[fam]
        )
        frames.append(res)

    out = pd.concat(frames, ignore_index=True)
    out["_order"] = out["family"].map({f: i for i, f in enumerate(FAMILIES)})
    out = out.sort_values(["_order", "feature"]).reset_index(drop=True)[OUTPUT_COLUMNS]
    extras = {"valid": valid, "sp_pc": sp_pc, "pw_pc": pw_pc, "g_prev": g_prev, "g_kept": g_kept}
    return out, family_summary, dropped, extras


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
    out, family_summary, dropped, extras = fit_rq2a(
        cohort, species, pathways, labels, guilds_cfg, population, n_jobs
    )
    sp_pc, pw_pc, g_prev, g_kept = extras["sp_pc"], extras["pw_pc"], extras["g_prev"], extras["g_kept"]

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


def _load_inputs(cfg_path: str | Path | None, population: str):
    """Load the development cohort, abundance tables, pathway labels and guild config."""
    if population not in ("ibd", "all"):
        raise ValueError(f"population must be 'ibd' or 'all', got {population!r}")
    paths = resolve_project_paths(cfg_path, strict=True)
    cohort = build_c2_current_fc_cohort(
        paths.c1_reports_dir / "c2_current_fc_cohort.csv", dev_only=True, ibd_only=(population == "ibd"),
        drop_flagged_zero_sum=False,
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
    if population == "ibd":
        ids = cohort[KEY].astype(str).tolist()
        sp_i, pw_i = species.copy(), pathways.copy()
        sp_i.index, pw_i.index = sp_i.index.astype(str), pw_i.index.astype(str)
        got_valid = {"species": len(valid_profile_ids(sp_i, ids)), "pathway": len(valid_profile_ids(pw_i, ids))}
        if got_valid != EXPECTED_IBD_VALID:
            raise ValueError(f"valid-profile visits {got_valid} differ from the expected {EXPECTED_IBD_VALID}")
    labels = pd.read_csv(paths.repo_root / LABELS_RELPATH)
    guilds_cfg = load_guilds_v2(guilds_v2_path_from_config(cfg_path))
    return paths, cohort, species, pathways, labels, guilds_cfg


def run_rq2a(
    cfg_path: str | Path | None = None,
    population: str = "ibd",
    out_dir: str | Path | None = None,
    n_jobs: int = -1,
) -> dict[str, Any]:
    """Run RQ2a on development current-FC visits; population "ibd" (primary) or "all"."""
    paths, cohort, species, pathways, labels, guilds_cfg = _load_inputs(cfg_path, population)
    target = Path(out_dir) if out_dir is not None else paths.repo_root / DEFAULT_OUT_RELPATH
    return run_rq2a_tables(cohort, species, pathways, labels, guilds_cfg, population, target, n_jobs)


# ---------------------------------------------------------------------------------------------
# Robustness (Amendment 1 section 5.2 items 1-4, P-1)
# ---------------------------------------------------------------------------------------------

COMPACT_COLUMNS = ["family", "feature", "beta_within", "p_within", "fdr_bh", "status"]


def _restrict_tables(
    cohort: pd.DataFrame, species: pd.DataFrame, pathways: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Keep only the cohort's samples (smaller pickles for worker processes)."""
    ids = cohort[KEY].astype(str).tolist()
    sp = species.copy()
    pw = pathways.copy()
    sp.index = sp.index.astype(str)
    pw.index = pw.index.astype(str)
    return sp.loc[ids], pw.loc[ids]


def _loo_task(drop, cohort, species, pathways, labels, guilds_cfg) -> pd.DataFrame:
    sub = cohort[cohort["participant_id"] != drop]
    res = fit_rq2a(sub, species, pathways, labels, guilds_cfg, "ibd", n_jobs=1)[0]
    out = res[COMPACT_COLUMNS].copy()
    out.insert(0, "dropped_participant", drop)
    return out


def run_loo(
    cohort: pd.DataFrame,
    species: pd.DataFrame,
    pathways: pd.DataFrame,
    labels: pd.DataFrame,
    guilds_cfg: dict[str, Any],
    drops: list[str],
    n_jobs: int = MAX_ROBUSTNESS_JOBS,
) -> pd.DataFrame:
    """Leave-one-participant-out: refit retention, transform and the REML scan without each drop."""
    species, pathways = _restrict_tables(cohort, species, pathways)
    frames = Parallel(n_jobs=n_jobs)(
        delayed(_loo_task)(d, cohort, species, pathways, labels, guilds_cfg) for d in drops
    )
    return pd.concat(frames, ignore_index=True)


def make_halfsample_splits(cohort: pd.DataFrame, n_pairs: int = N_HALF_PAIRS, seed: int = SEED) -> pd.DataFrame:
    """Complementary CD/UC-stratified participant splits from one `default_rng(seed)` stream.

    For each pair (in order) and each diagnosis stratum (sorted), the stratum's sorted participants
    are permuted once; the first floor(n/2) form half A, the rest half B (an odd stratum gives its
    extra participant to A on even pairs and to B on odd pairs).
    """
    parts = cohort.drop_duplicates("participant_id")[["participant_id", "diagnosis"]]
    parts = parts.assign(participant_id=parts["participant_id"].astype(str)).sort_values("participant_id")
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []
    for pair in range(n_pairs):
        for dx in sorted(parts["diagnosis"].unique()):
            ids = parts.loc[parts["diagnosis"] == dx, "participant_id"].to_numpy()
            perm = ids[rng.permutation(len(ids))]
            k = len(ids) // 2 + ((len(ids) % 2) if pair % 2 == 0 else 0)
            for i, pid in enumerate(perm):
                rows.append(
                    {"pair": pair, "half": "A" if i < k else "B", "participant_id": str(pid), "diagnosis": dx}
                )
    return pd.DataFrame(rows)


def _half_task(pair, half, members, cohort, species, pathways, labels, guilds_cfg) -> pd.DataFrame:
    sub = cohort[cohort["participant_id"].astype(str).isin(members)]
    res = fit_rq2a(sub, species, pathways, labels, guilds_cfg, "ibd", n_jobs=1)[0]
    out = res[COMPACT_COLUMNS].copy()
    out.insert(0, "half", half)
    out.insert(0, "pair", pair)
    return out


def run_halfsamples(
    cohort, species, pathways, labels, guilds_cfg, splits: pd.DataFrame, n_jobs: int = MAX_ROBUSTNESS_JOBS
) -> pd.DataFrame:
    """Fit every half-sample (retention, pseudocount, CLR and covariate dropping refitted in each)."""
    species, pathways = _restrict_tables(cohort, species, pathways)
    tasks = [
        (pair, half, frozenset(g["participant_id"]))
        for (pair, half), g in splits.groupby(["pair", "half"], sort=True)
    ]
    frames = Parallel(n_jobs=n_jobs)(
        delayed(_half_task)(pair, half, members, cohort, species, pathways, labels, guilds_cfg)
        for pair, half, members in tasks
    )
    return pd.concat(frames, ignore_index=True)


def halfsample_frequency(fits: pd.DataFrame, n_halves: int) -> pd.DataFrame:
    """Selection frequency (FDR < 0.05) over the fixed denominator `n_halves`, and converged fits."""
    f = fits.assign(
        selected=(fits["fdr_bh"] < FDR_ALPHA).astype(int),
        converged=fits["status"].isin(["ok", "boundary"]).astype(int),
    )
    g = f.groupby(["family", "feature"], sort=True).agg(
        n_retained=("status", "size"), n_converged=("converged", "sum"), n_selected=("selected", "sum")
    )
    g["frequency"] = g["n_selected"] / float(n_halves)
    return g.reset_index()


def _supported(row: pd.Series | None, sign: float, col: str, thr: float = FDR_ALPHA) -> bool:
    if row is None:
        return False
    beta, val = row["beta_within"], row[col]
    return bool(np.isfinite(beta) and np.isfinite(val) and np.sign(beta) == sign and val < thr)


def _lookup(df: pd.DataFrame) -> dict[tuple[str, str], pd.Series]:
    return {(r["family"], r["feature"]): r for _, r in df.iterrows()}


def label_primary_hits(
    primary_hits: pd.DataFrame, variants: dict[str, pd.DataFrame], loo: pd.DataFrame, n_drops: int
) -> pd.DataFrame:
    """Frozen operational rule (orchestrator decision 2026-11-23, fixed before any robustness result).

    A primary hit is supported by a check when it has the same sign of beta_within and BH-FDR < 0.05
    in that check. The deciding checks are the three variants and LOO (same sign and FDR < 0.05 in
    every one of the `n_drops` drops). `robust` = supported by all four, else `method_sensitive`
    with the failing checks listed. Same sign with unadjusted p < 0.05 is reported descriptively.
    """
    lookups = {name: _lookup(df) for name, df in variants.items()}
    rows: list[dict[str, Any]] = []
    for _, hit in primary_hits.iterrows():
        key = (hit["family"], hit["feature"])
        sign = float(np.sign(hit["beta_within"]))
        rec: dict[str, Any] = {
            "family": hit["family"], "feature": hit["feature"],
            "beta_within": float(hit["beta_within"]), "fdr_bh": float(hit["fdr_bh"]),
        }
        failing: list[str] = []
        for name, lk in lookups.items():
            row = lk.get(key)
            rec[f"supported_{name}"] = _supported(row, sign, "fdr_bh")
            rec[f"p05_{name}"] = _supported(row, sign, "p_within", 0.05) if row is not None and "p_within" in row else False
            rec[f"beta_{name}"] = float(row["beta_within"]) if row is not None else float("nan")
            rec[f"fdr_{name}"] = float(row["fdr_bh"]) if row is not None else float("nan")
            if not rec[f"supported_{name}"]:
                failing.append(name)
        sub = loo[(loo["family"] == key[0]) & (loo["feature"] == key[1])]
        n_sup = sum(_supported(r, sign, "fdr_bh") for _, r in sub.iterrows())
        rec["loo_n_drops"] = int(n_drops)
        rec["loo_n_supported"] = int(n_sup)
        rec["loo_n_p05"] = (
            int(sum(_supported(r, sign, "p_within", 0.05) for _, r in sub.iterrows()))
            if "p_within" in sub.columns else None
        )
        betas = sub["beta_within"].to_numpy(dtype=float)
        fdrs = sub["fdr_bh"].to_numpy(dtype=float)
        rec["loo_n_unavailable"] = int((~np.isfinite(fdrs)).sum() + max(n_drops - len(sub), 0))
        rec["loo_min_abs_beta"] = float(np.nanmin(np.abs(betas))) if np.isfinite(betas).any() else float("nan")
        rec["loo_max_fdr"] = float(np.nanmax(fdrs)) if np.isfinite(fdrs).any() else float("nan")
        rec["supported_loo"] = bool(n_sup == n_drops)
        if not rec["supported_loo"]:
            failing.append("loo")
        rec["label"] = "robust" if not failing else "method_sensitive"
        rec["failing_checks"] = ";".join(failing)
        rows.append(rec)
    return pd.DataFrame(rows)


def _write_csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, lineterminator="\n")


def _records(df: pd.DataFrame) -> list[dict[str, Any]]:
    return df.astype(object).where(df.notna(), None).to_dict("records")


def run_robustness(
    cfg_path: str | Path | None = None,
    out_dir: str | Path | None = None,
    n_jobs: int = MAX_ROBUSTNESS_JOBS,
    parts: tuple[str, ...] = ROBUSTNESS_PARTS,
) -> dict[str, Any] | None:
    """Run the RQ2a robustness checks and, when every part runs, write the labelled summary."""
    if not 1 <= n_jobs <= MAX_ROBUSTNESS_JOBS:
        raise ValueError(f"n_jobs must be in [1, {MAX_ROBUSTNESS_JOBS}], got {n_jobs}")
    unknown = sorted(set(parts) - set(ROBUSTNESS_PARTS))
    if unknown:
        raise ValueError(f"unknown robustness parts {unknown}; choose from {ROBUSTNESS_PARTS}")
    paths, cohort, species, pathways, labels, guilds_cfg = _load_inputs(cfg_path, "ibd")
    all_cohort = build_c2_current_fc_cohort(
        paths.c1_reports_dir / "c2_current_fc_cohort.csv", dev_only=True, ibd_only=False,
        drop_flagged_zero_sum=False,
    )
    target = Path(out_dir) if out_dir is not None else paths.repo_root / DEFAULT_OUT_RELPATH / ROBUSTNESS_RELDIR
    target.mkdir(parents=True, exist_ok=True)
    species, pathways = _restrict_tables(all_cohort, species, pathways)
    full_run = tuple(parts) == ROBUSTNESS_PARTS or set(parts) == set(ROBUSTNESS_PARTS)

    primary, primary_summary, _, _ = fit_rq2a(cohort, species, pathways, labels, guilds_cfg, "ibd", n_jobs=n_jobs)
    primary_hits = primary[primary["fdr_bh"] < FDR_ALPHA]
    summary: dict[str, Any] = {
        "stage": "robustness",
        "seed": SEED,
        "primary_families": primary_summary,
        "guild_note": "guild features are log10 sums with a fixed pseudocount and are unchanged by the zero-handling variants",
        "cohort": _cohort_counts(cohort),
    }
    variant_tables: dict[str, pd.DataFrame] = {}
    if "variants" in parts:
        variants_summary = {}
        for v in SWEEP_VARIANTS:
            res, fam_sum, _, extras = fit_rq2a(
                cohort, species, pathways, labels, guilds_cfg, "ibd", n_jobs=n_jobs, zero_handling=v
            )
            _write_csv(res, target / f"c2_lme_{v}.csv")
            variant_tables[v] = res
            variants_summary[v] = {"families": fam_sum, "parameter_species": extras["sp_pc"]}
        summary["variants"] = variants_summary
    if "lloq" in parts:
        res, fam_sum, _, _ = fit_rq2a(
            apply_fc_floor(cohort), species, pathways, labels, guilds_cfg, "ibd", n_jobs=n_jobs
        )
        _write_csv(res, target / "c2_lme_lloq.csv")
        lloq_hits = res[res["fdr_bh"] < FDR_ALPHA]
        prim_keys = set(zip(primary_hits["family"], primary_hits["feature"]))
        summary["p1_floor"] = {
            "floor_ug_per_g": FC_FLOOR, "families": fam_sum,
            "primary_hits": _records(
                res[[(f, k) in prim_keys for f, k in zip(res["family"], res["feature"])]][
                    ["family", "feature", "beta_within", "p_within", "fdr_bh"]
                ]
            ),
            "hits": _records(lloq_hits[["family", "feature", "beta_within", "fdr_bh"]]),
        }
    if "all75" in parts:
        res, fam_sum, _, _ = fit_rq2a(all_cohort, species, pathways, labels, guilds_cfg, "all", n_jobs=n_jobs)
        _write_csv(res, target / "c2_lme_all75.csv")
        counts = _cohort_counts(all_cohort)
        counts["nonIBD"] = counts["participants"] - counts["CD"] - counts["UC"]
        summary["all75"] = {
            "cohort": counts, "families": fam_sum,
            "hits": _records(res[res["fdr_bh"] < FDR_ALPHA][["family", "feature", "beta_within", "fdr_bh"]]),
        }
    loo_grid = None
    if "loo" in parts:
        drops = sorted(cohort["participant_id"].astype(str).unique())
        loo = run_loo(cohort, species, pathways, labels, guilds_cfg, drops, n_jobs)
        hits = loo[loo["fdr_bh"] < FDR_ALPHA]
        wide = hits.groupby(["dropped_participant", "family"]).size().unstack(fill_value=0)
        wide = wide.reindex(index=drops, columns=list(FAMILIES), fill_value=0)
        wide.columns = [f"hits_{c}" for c in wide.columns]
        wide["hits_total"] = wide.sum(axis=1)
        wide = wide.reset_index().rename(columns={"index": "dropped_participant"})
        _write_csv(wide, target / "c2_loo_hits.csv")
        grid = pd.MultiIndex.from_product(
            [drops, list(zip(primary_hits["family"], primary_hits["feature"]))],
            names=["dropped_participant", "hit"],
        ).to_frame(index=False)
        grid["family"] = grid["hit"].map(lambda t: t[0])
        grid["feature"] = grid["hit"].map(lambda t: t[1])
        loo_grid = grid.drop(columns="hit").merge(
            loo[["dropped_participant", "family", "feature", "beta_within", "p_within", "fdr_bh"]],
            on=["dropped_participant", "family", "feature"], how="left",
        )
        _write_csv(loo_grid, target / "c2_loo_primary_hits.csv")
        summary["loo"] = {
            "n_drops": len(drops),
            "min_total_hits": int(wide["hits_total"].min()),
            "max_total_hits": int(wide["hits_total"].max()),
            "primary_total_hits": int(len(primary_hits)),
        }
    if "halfsample" in parts:
        splits = make_halfsample_splits(cohort)
        _write_csv(splits, target / "c2_halfsample_splits.csv")
        fits = run_halfsamples(cohort, species, pathways, labels, guilds_cfg, splits, n_jobs)
        n_halves = int(splits[["pair", "half"]].drop_duplicates().shape[0])
        freq = halfsample_frequency(fits, n_halves)
        freq = freq.sort_values(["frequency", "family", "feature"], ascending=[False, True, True])
        freq = freq.sort_values(["family", "feature"]).reset_index(drop=True)
        _write_csv(freq, target / "c2_halfsample_frequency.csv")
        top = freq.sort_values(["frequency", "family", "feature"], ascending=[False, True, True]).head(10)
        prim_keys = set(zip(primary_hits["family"], primary_hits["feature"]))
        summary["halfsample"] = {
            "n_pairs": N_HALF_PAIRS, "n_halves": n_halves, "seed": SEED,
            "rng": "numpy.random.default_rng(42), one stream; pair outer loop, CD then UC strata",
            "primary_hits": _records(
                freq[[(f, k) in prim_keys for f, k in zip(freq["family"], freq["feature"])]]
            ),
            "top10": _records(top),
        }
    if not full_run:
        logger.warning("subset run %s: labelled summary not written", list(parts))
        return None

    labelled = label_primary_hits(primary_hits, variant_tables, loo_grid, len(drops))
    desc = {
        v: int(labelled[f"p05_{v}"].sum()) for v in SWEEP_VARIANTS
    }
    summary["labels"] = _records(labelled)
    summary["label_counts"] = {
        str(k): int(v) for k, v in labelled["label"].value_counts().sort_index().items()
    }
    summary["descriptive_same_sign_p05"] = {"variants": desc, "loo_per_hit": _records(
        labelled[["family", "feature", "loo_n_p05", "loo_n_drops"]]
    )}
    summary["frozen_rule"] = (
        "supported = same sign of beta_within and BH-FDR < 0.05; checks: pc_1e-5, mult_repl, log10, "
        "LOO (all 56 drops); robust = supported by all four, else method_sensitive"
    )
    summary["environment"] = _versions()
    summary["created_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    safe_json_dump(summary, target / "c2_robustness_summary.json")
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="MICRO-TRACE C2 v2 runner")
    parser.add_argument("--stage", required=True, choices=["rq2a", "robustness"])
    parser.add_argument("--population", default="ibd", choices=["ibd", "all"])
    parser.add_argument("--out-dir", default=None)
    parser.add_argument("--config", default=None)
    parser.add_argument("--n-jobs", type=int, default=None)
    parser.add_argument("--parts", nargs="+", default=list(ROBUSTNESS_PARTS), choices=list(ROBUSTNESS_PARTS))
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    if args.stage == "robustness":
        summary = run_robustness(
            args.config, args.out_dir, MAX_ROBUSTNESS_JOBS if args.n_jobs is None else args.n_jobs, tuple(args.parts)
        )
        if summary is not None:
            print("labels", summary["label_counts"])
        return 0
    summary = run_rq2a(args.config, args.population, args.out_dir, -1 if args.n_jobs is None else args.n_jobs)
    for fam, counts in summary["families"].items():
        print(fam, {k: v for k, v in counts.items() if not isinstance(v, dict)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
