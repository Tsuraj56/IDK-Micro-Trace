"""C2 v2 runner (Protocol Amendment 1 section 5.1): RQ2a within-participant associations.

Stage `rq2a`: for the IBD development current-FC visits, fit species (CLR), unstratified pathways
(CLR) and guilds (log10 sums, one log-ratio) against same-visit log10(FC+1) with the exact 1D profile
REML Mundlak model (Wald-t, df = G - p_between), BH-FDR on `p_within` inside each family. Features
are retained when non-zero in >= 10% of the analysis visits (Amendment O-5); dropped features are
listed in the summary and never enter a BH family. Development rows only; FC values are never printed.
Stage `robustness` (Amendment 1 section 5.2 items 1-4 and P-1): zero-handling/transform sweep, LOO,
all-participant, half-sample stability, FC-floor, and the per-hit robust / method-sensitive label.
Stage `rq2b`: scope record only (no qualifying RQ2a pathway). Stage `rq2c`: exploratory next-visit
GEE (main and CD/UC heterogeneity), cross-subtype slope correlation with a participant-label permutation test.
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
import statsmodels.api as sm
from joblib import Parallel, delayed
from scipy import stats as scipy_stats

from micro_trace.c1.features import (
    compute_guilds,
    guilds_v2_path_from_config,
    load_guilds_v2,
    pathway_token,
)
from micro_trace.c2.lme_signatures import (
    benjamini_hochberg,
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


# ---------------------------------------------------------------------------------------------
# RQ2b scope record and RQ2c (Amendment 1 sections 5.3, 5.4, 11.2 P-5(c)); exploratory
# ---------------------------------------------------------------------------------------------

RQ2B_RELDIR = Path("rq2b")
RQ2C_RELDIR = Path("rq2c")
MAX_RQ2C_JOBS = 2
N_PERM = 2000
MIN_NONZERO_PARTICIPANTS = 3
EXPECTED_PAIRS = {"pairs": 286, "participants": 56}
BINARY_COVARIATES = ("antibiotics", "immunosuppressants", "sex_male")
PAIR_COLUMNS = (
    "participant_id", "diagnosis", "index_mgx_sample_id", "index_log10_fc_same_day",
    "future_log10_fc_plus_1", "elapsed_days", "site_name", "log_read_depth", "consent_age",
    *BINARY_COVARIATES,
)
_TOL = 1e-12
_COLLINEAR_TOL = 1e-8
RQ2C_COLUMNS = [
    "feature", "family", "coef", "se", "ci_low", "ci_high", "z", "p", "fdr_bh", "cov_type_used",
    "fallback_reason", "n_obs", "n_participants", "dropped_columns", "pathway_label",
]


def assert_contiguous_clusters(groups: np.ndarray) -> None:
    """Raise unless every participant's rows form one contiguous block."""
    g = np.asarray(groups)
    if len(g) == 0:
        raise ValueError("no rows")
    blocks = int(1 + (g[1:] != g[:-1]).sum())
    if blocks != len(np.unique(g)):
        raise AssertionError("rows are not contiguous by participant")


def sort_pairs_by_participant(pairs: pd.DataFrame) -> pd.DataFrame:
    """Stable sort by participant (original order kept within a participant); asserts contiguity."""
    out = (
        pairs.assign(participant_id=pairs["participant_id"].astype(str))
        .sort_values("participant_id", kind="stable")
        .reset_index(drop=True)
    )
    assert_contiguous_clusters(out["participant_id"].to_numpy())
    return out


def _feature_scale(x: np.ndarray) -> float:
    if not np.isfinite(x).all():
        raise ValueError("feature has missing or non-finite values in the fit sample")
    sd = float(np.std(x, ddof=1))
    if not sd > _TOL:
        raise ValueError("feature has zero variance in the fit sample")
    return sd


def build_rq2c_design(
    rows: pd.DataFrame, x: np.ndarray, interaction: bool = False
) -> tuple[np.ndarray, list[str], list[dict[str, str]]]:
    """Design matrix of the RQ2c models (section 5.4) for `rows` (sorted by participant) and feature `x`.

    Columns: intercept, `feature_t` (x divided by its sample SD, not centred), `y_index`,
    `log1p_elapsed_days`, `diagnosis_UC`, index-visit `log_read_depth`, `antibiotics`,
    `immunosuppressants`, `consent_age`, `sex_male` (all uncentered), `drop_first` site dummies over
    the observed levels, `<cov>_is_missing` for covariates with missing values (a numeric value is
    mean-filled only together with its indicator), and `feature_t:diagnosis_UC` when `interaction`.
    A binary or missingness-indicator column needs >= 3 participants with a non-zero value;
    sparse, zero-variance and exactly collinear columns are dropped and returned as
    `[{column, reason}]`. A required column that would be dropped raises.
    """
    n = len(rows)
    if len(x) != n:
        raise ValueError("feature length differs from the number of rows")
    sd = _feature_scale(np.asarray(x, dtype=float))
    dx = rows["diagnosis"].astype(str)
    if not set(dx) <= {"CD", "UC"}:
        raise ValueError(f"diagnosis must be CD or UC, got {sorted(set(dx))}")
    cols: dict[str, np.ndarray] = {
        "intercept": np.ones(n),
        "feature_t": np.asarray(x, dtype=float) / sd,
        "y_index": rows["index_log10_fc_same_day"].to_numpy(dtype=float),
        "log1p_elapsed_days": np.log1p(rows["elapsed_days"].to_numpy(dtype=float)),
        "diagnosis_UC": (dx == "UC").to_numpy(dtype=float),
    }
    if not (np.isfinite(cols["y_index"]).all() and np.isfinite(cols["log1p_elapsed_days"]).all()):
        raise ValueError("y_index or elapsed_days is missing or non-finite")
    flags: dict[str, np.ndarray] = {}
    binary = {"diagnosis_UC"}

    def _numeric(col: str) -> np.ndarray:
        vals = pd.to_numeric(rows[col], errors="coerce").to_numpy(dtype=float)
        miss = ~np.isfinite(vals)
        if miss.all():
            raise ValueError(f"covariate {col!r} is entirely missing in the fit sample")
        if miss.any():
            flags[col] = miss.astype(float)
            vals = np.where(miss, vals[~miss].mean(), vals)
        return vals

    for col in ("log_read_depth", "antibiotics", "immunosuppressants", "consent_age", "sex_male"):
        cols[col] = _numeric(col)
        if col in BINARY_COVARIATES:
            binary.add(col)
    site = rows["site_name"]
    site_miss = site.isna().to_numpy()
    if site_miss.all():
        raise ValueError("covariate 'site_name' is entirely missing in the fit sample")
    if site_miss.any():
        flags["site_name"] = site_miss.astype(float)
    as_str = site.astype(str).to_numpy()
    for level in sorted(site[~site_miss].astype(str).unique())[1:]:
        name = f"site_{level}"
        cols[name] = ((as_str == level) & ~site_miss).astype(float)
        binary.add(name)
    for col, flag in flags.items():
        cols[f"{col}_is_missing"] = flag
        binary.add(f"{col}_is_missing")
    if interaction:
        cols["feature_t:diagnosis_UC"] = cols["feature_t"] * cols["diagnosis_UC"]

    pid = rows["participant_id"].astype(str).to_numpy()
    protected = {"feature_t", "y_index", "log1p_elapsed_days", "diagnosis_UC", "feature_t:diagnosis_UC"}
    dropped: list[dict[str, str]] = []
    kept: list[str] = []
    basis = np.empty((n, 0))
    for name, v in cols.items():
        reason = ""
        if name != "intercept" and not float(np.std(v)) > _TOL:
            reason = "zero_variance"
        elif name in binary and len(np.unique(pid[v != 0.0])) < MIN_NONZERO_PARTICIPANTS:
            reason = f"fewer_than_{MIN_NONZERO_PARTICIPANTS}_nonzero_participants"
        elif kept:
            coef, *_ = np.linalg.lstsq(basis, v, rcond=None)
            if float(np.linalg.norm(v - basis @ coef)) <= _COLLINEAR_TOL * max(float(np.linalg.norm(v)), 1.0):
                reason = "collinear"
        if reason:
            if name in protected:
                raise ValueError(f"required column {name!r} cannot be used in the fit sample: {reason}")
            dropped.append({"column": name, "reason": reason})
            continue
        kept.append(name)
        basis = np.column_stack([basis, v])
    return basis, kept, dropped


def fit_gee_independence(
    y: np.ndarray, X: np.ndarray, groups: np.ndarray, names: list[str], target: str
) -> dict[str, Any]:
    """Gaussian independence-working-correlation GEE; bias-reduced covariance with a logged fallback.

    Falls back to `cov_type="robust"` only when statsmodels raises `numpy.linalg.LinAlgError`
    (from `np.linalg.solve(I - H_i, resid_i)` in `GEE._bc_covmat` when `I - H_i` is singular).
    """
    assert_contiguous_clusters(groups)
    model = sm.GEE(y, X, groups=groups, family=sm.families.Gaussian(), cov_struct=sm.cov_struct.Independence())
    fallback = ""
    try:
        res = model.fit(cov_type="bias_reduced")
        used = "bias_reduced"
    except np.linalg.LinAlgError as exc:
        fallback = f"bias_reduced failed, (I - H_i) singular ({exc}); refit with robust"
        logger.warning("GEE %s: %s", target, fallback)
        res = model.fit(cov_type="robust")
        used = "robust"
    k = names.index(target)
    coef = float(res.params[k])
    se = float(res.bse[k])
    z = coef / se
    half = float(scipy_stats.norm.ppf(0.975)) * se
    return {
        "coef": coef, "se": se, "z": float(z), "p": float(2.0 * scipy_stats.norm.sf(abs(z))),
        "ci_low": coef - half, "ci_high": coef + half, "cov_type_used": used,
        "fallback_reason": fallback, "params": np.asarray(res.params, dtype=float),
    }


def ols_coefficients(y: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Closed-form OLS; equals the independence-working-correlation Gaussian GEE point estimates."""
    return np.linalg.solve(X.T @ X, X.T @ y)


def permutation_pvalue(r_obs: float, r_perm: np.ndarray) -> float:
    """Two-sided `(1 + sum 1(|r_perm| >= |r_obs|)) / (B + 1)` (Amendment 1 section 5.4)."""
    r = np.asarray(r_perm, dtype=float)
    return float((1 + int((np.abs(r) >= abs(r_obs)).sum())) / (len(r) + 1))


def permute_participant_labels(labels: np.ndarray, n_perm: int, seed: int = SEED) -> np.ndarray:
    """(n_perm, G) participant-level shuffles of the diagnosis labels (per-row counts preserved)."""
    rng = np.random.default_rng(seed)
    labels = np.asarray(labels)
    return np.stack([rng.permutation(labels) for _ in range(n_perm)])


def _pearson_columns(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Pearson r of each column of `a` with the same column of `b` (features along axis 0)."""
    ac = a - a.mean(axis=0)
    bc = b - b.mean(axis=0)
    return (ac * bc).sum(axis=0) / np.sqrt((ac**2).sum(axis=0) * (bc**2).sum(axis=0))


def cross_subtype_permutation(designs: list[dict[str, Any]], perm_labels: np.ndarray, chunk: int = 250) -> np.ndarray:
    """Pearson r(CD slope, UC slope) across features under each participant-label permutation.

    Each design dict holds `y`, `X` (interaction model), `f_col`, `dx_col`, `int_col`, `feature_t`
    and `pidx` (row -> column of `perm_labels`; 1 = UC). Only the diagnosis and interaction columns
    change; the kept column set is the observed one.
    """
    n_perm = perm_labels.shape[0]
    cd = np.empty((len(designs), n_perm))
    uc = np.empty((len(designs), n_perm))
    for j, d in enumerate(designs):
        X, y = d["X"], d["y"]
        for s in range(0, n_perm, chunk):
            dx = perm_labels[s:s + chunk][:, d["pidx"]].astype(float)  # (b, n)
            Xb = np.broadcast_to(X, (dx.shape[0], *X.shape)).copy()
            Xb[:, :, d["dx_col"]] = dx
            Xb[:, :, d["int_col"]] = d["feature_t"][None, :] * dx
            beta = np.linalg.solve(np.einsum("bnp,bnq->bpq", Xb, Xb), np.einsum("bnp,n->bp", Xb, y)[:, :, None])[:, :, 0]
            cd[j, s:s + chunk] = beta[:, d["f_col"]]
            uc[j, s:s + chunk] = beta[:, d["f_col"]] + beta[:, d["int_col"]]
    return _pearson_columns(cd, uc)


def _fit_rq2c_feature(rows: pd.DataFrame, x: np.ndarray, delta: np.ndarray) -> dict[str, Any]:
    """Main and heterogeneity GEE fits and the OLS slopes for one feature on its finite rows."""
    groups = rows["participant_id"].to_numpy()
    Xm, nm, dm = build_rq2c_design(rows, x, interaction=False)
    main = fit_gee_independence(delta, Xm, groups, nm, "feature_t")
    Xh, nh, dh = build_rq2c_design(rows, x, interaction=True)
    het = fit_gee_independence(delta, Xh, groups, nh, "feature_t:diagnosis_UC")
    ols = ols_coefficients(delta, Xh)
    kf, ki = nh.index("feature_t"), nh.index("feature_t:diagnosis_UC")
    return {
        "main": main, "het": het, "n_obs": int(len(rows)), "n_participants": int(len(np.unique(groups))),
        "dropped_main": dm, "dropped_het": dh,
        "slope_cd": float(ols[kf]), "slope_uc": float(ols[kf] + ols[ki]),
        "gee_slope_cd": float(het["params"][kf]), "gee_slope_uc": float(het["params"][kf] + het["params"][ki]),
        "design": {
            "y": delta, "X": Xh, "f_col": kf, "dx_col": nh.index("diagnosis_UC"), "int_col": ki,
            "feature_t": Xh[:, kf].copy(),
        },
    }


def _fmt_dropped(dropped: list[dict[str, str]]) -> str:
    return ";".join(f"{d['column']}:{d['reason']}" for d in dropped)


def build_rq2c_features(
    pairs: pd.DataFrame, species: pd.DataFrame, pathways: pd.DataFrame, guilds_cfg: dict[str, Any]
) -> tuple[dict[str, dict[str, Any]], dict[str, list[str]]]:
    """Index-visit feature tables for the pairs: retention and half-min CLR on the index visits only.

    Per family, a pair whose index profile sums to 0 (ledger I-038) gets NaN for that family's
    features. Guilds as in RQ2a (`_guild_features`). Returns (tables by family, valid index ids).
    """
    ids = pairs["index_mgx_sample_id"].astype(str).tolist()
    if len(set(ids)) != len(ids):
        raise ValueError("index_mgx_sample_id is not unique among the pairs")
    species = species.copy()
    pathways = pathways.copy()
    species.index = species.index.astype(str)
    pathways.index = pathways.index.astype(str)
    for name, table in (("species", species), ("pathway", pathways)):
        absent = sorted(set(ids) - set(table.index))
        if absent:
            raise ValueError(f"{len(absent)} index samples missing from the {name} table: {absent[:5]}")
    valid = {"species": valid_profile_ids(species, ids), "pathway": valid_profile_ids(pathways, ids)}
    sp_clr, sp_prev, sp_kept, _ = transform_family(species, valid["species"])
    pw_clr, pw_prev, pw_kept, _ = transform_family(pathways, valid["pathway"])
    g_table, g_prev, g_kept = _guild_features(species, pathways, guilds_cfg, valid, ids)
    raw = {
        "species": (sp_clr, sp_prev, len(species.columns), sp_kept),
        "pathway": (pw_clr, pw_prev, len(pathways.columns), pw_kept),
        "guild": (g_table, g_prev, len(g_table.columns), g_kept),
    }
    out: dict[str, dict[str, Any]] = {}
    for fam, (table, prev, n_cand, kept) in raw.items():
        feats = table[kept].reindex(ids)
        feats.index = pairs.index
        out[fam] = {"features": feats, "n_candidates": int(n_cand), "kept": list(kept), "prevalence": prev}
    return out, valid


def fit_rq2c(
    pairs: pd.DataFrame,
    feature_tables: dict[str, dict[str, Any]],
    labels: pd.DataFrame,
    n_jobs: int = MAX_RQ2C_JOBS,
    n_perm: int = N_PERM,
    seed: int = SEED,
) -> dict[str, Any]:
    """Fit the main and heterogeneity GEEs per feature, BH within family, and the permutation test.

    `pairs` must already be sorted by participant (`sort_pairs_by_participant`) and share its index
    with the `features` tables.
    """
    if not 1 <= n_jobs <= MAX_RQ2C_JOBS:
        raise ValueError(f"n_jobs must be in [1, {MAX_RQ2C_JOBS}], got {n_jobs}")
    assert_contiguous_clusters(pairs["participant_id"].to_numpy())
    y_i = pairs["index_log10_fc_same_day"].to_numpy(dtype=float)
    y_n = pairs["future_log10_fc_plus_1"].to_numpy(dtype=float)
    if not (np.isfinite(y_i).all() and np.isfinite(y_n).all()):
        raise ValueError("missing or non-finite index/next log10(FC+1)")
    delta = y_n - y_i
    parts = pairs.drop_duplicates("participant_id")[["participant_id", "diagnosis"]]
    part_dx = (parts["diagnosis"].astype(str) == "UC").to_numpy(dtype=int)
    pidx_all = pd.Index(parts["participant_id"]).get_indexer(pairs["participant_id"])

    tasks = [(fam, feat) for fam in FAMILIES for feat in feature_tables[fam]["kept"]]
    cols = {(fam, feat): feature_tables[fam]["features"][feat].to_numpy(dtype=float) for fam, feat in tasks}

    def _task(key: tuple[str, str]) -> dict[str, Any]:
        x_all = cols[key]
        ok = np.isfinite(x_all)
        out = _fit_rq2c_feature(pairs.loc[ok].reset_index(drop=True), x_all[ok], delta[ok])
        out["design"]["pidx"] = pidx_all[ok]
        return out

    fits = Parallel(n_jobs=n_jobs)(delayed(_task)(t) for t in tasks)

    main_rows, int_rows, slope_rows, designs = [], [], [], {}
    for (fam, feat), f in zip(tasks, fits):
        common = {"feature": feat, "family": fam, "n_obs": f["n_obs"], "n_participants": f["n_participants"]}
        for rows_list, key, drop_key in ((main_rows, "main", "dropped_main"), (int_rows, "het", "dropped_het")):
            r = f[key]
            rows_list.append({
                **common,
                **{k: r[k] for k in ("coef", "se", "ci_low", "ci_high", "z", "p", "cov_type_used", "fallback_reason")},
                "dropped_columns": _fmt_dropped(f[drop_key]),
            })
        slope_rows.append({
            **common, "slope_cd": f["slope_cd"], "slope_uc": f["slope_uc"],
            "gee_slope_cd": f["gee_slope_cd"], "gee_slope_uc": f["gee_slope_uc"],
        })
        designs[(fam, feat)] = f["design"]

    fam_order = {f: i for i, f in enumerate(FAMILIES)}

    def _ordered(df: pd.DataFrame) -> pd.DataFrame:
        df = df.assign(_o=df["family"].map(fam_order))
        return df.sort_values(["_o", "feature"], kind="stable").drop(columns="_o").reset_index(drop=True)

    def _finish(rows_list: list[dict[str, Any]]) -> pd.DataFrame:
        df = pd.DataFrame(rows_list)
        df["fdr_bh"] = np.nan
        for fam in FAMILIES:
            m = (df["family"] == fam).to_numpy()
            if m.any():
                df.loc[m, "fdr_bh"] = benjamini_hochberg(df.loc[m, "p"].to_numpy())
        df["pathway_label"] = pd.Series([None] * len(df), index=df.index, dtype=object)
        pw = (df["family"] == "pathway").to_numpy()
        if pw.any():
            lab = attach_pathway_labels(df.loc[pw, ["feature"]], labels)
            df.loc[pw, "pathway_label"] = lab["pathway_label"].to_numpy()
        return _ordered(df)[RQ2C_COLUMNS]

    main = _finish(main_rows)
    inter = _finish(int_rows)
    slopes = _ordered(pd.DataFrame(slope_rows))
    r_obs = float(np.corrcoef(slopes["slope_cd"], slopes["slope_uc"])[0, 1])
    perm_labels = permute_participant_labels(part_dx, n_perm, seed)
    r_perm = cross_subtype_permutation([designs[(r.family, r.feature)] for r in slopes.itertuples()], perm_labels)
    diff = np.r_[slopes["slope_cd"] - slopes["gee_slope_cd"], slopes["slope_uc"] - slopes["gee_slope_uc"]]
    return {
        "main": main, "interaction": inter, "slopes": slopes, "r_obs": r_obs, "r_perm": r_perm,
        "p_perm": permutation_pvalue(r_obs, r_perm), "n_perm": int(n_perm), "seed": int(seed),
        "max_abs_ols_gee_diff": float(np.max(np.abs(diff))),
    }


def _rq2c_hits(df: pd.DataFrame) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for fam in FAMILIES:
        sub = df[df["family"] == fam]
        entry: dict[str, Any] = {
            "n_features": int(len(sub)),
            "hits_fdr_0.05": int((sub["fdr_bh"] < 0.05).sum()),
            "hits_fdr_0.10": int((sub["fdr_bh"] < 0.10).sum()),
        }
        if fam == "pathway":
            for thr in (0.05, 0.10):
                entry[f"hits_fdr_{thr:.2f}_by_label"] = {
                    str(k): int(v)
                    for k, v in sub.loc[sub["fdr_bh"] < thr, "pathway_label"].value_counts().sort_index().items()
                }
        out[fam] = entry
    return out


def run_rq2c(
    cfg_path: str | Path | None = None, out_dir: str | Path | None = None, n_jobs: int = MAX_RQ2C_JOBS,
    n_perm: int = N_PERM,
) -> dict[str, Any]:
    """RQ2c on the IBD development pairs (read only through `load_dev_pairs`); writes `rq2c/*`."""
    from micro_trace.c1.run_c1_v2 import load_dev_pairs  # local import: the C1 runner pulls in heavy dependencies

    paths = resolve_project_paths(cfg_path, strict=True)
    pairs = load_dev_pairs(cfg_path, population="ibd")
    missing = [c for c in PAIR_COLUMNS if c not in pairs.columns]
    if missing:
        raise KeyError(f"pairs frame is missing columns {missing}")
    pairs = sort_pairs_by_participant(pairs[list(PAIR_COLUMNS)])
    got = {"pairs": int(len(pairs)), "participants": int(pairs["participant_id"].nunique())}
    if got != EXPECTED_PAIRS:
        raise ValueError(f"IBD development pairs {got} differ from the frozen {EXPECTED_PAIRS}")
    species = pd.read_csv(paths.processed_c1_dir / "species_relab.csv.gz", index_col=0)
    pathways = pd.read_csv(paths.processed_c1_dir / "pathways_unstrat_relab.csv.gz", index_col=0)
    labels = pd.read_csv(paths.repo_root / LABELS_RELPATH)
    guilds_cfg = load_guilds_v2(guilds_v2_path_from_config(cfg_path))
    tables, valid = build_rq2c_features(pairs, species, pathways, guilds_cfg)
    res = fit_rq2c(pairs, tables, labels, n_jobs, n_perm)

    target = Path(out_dir) if out_dir is not None else paths.repo_root / DEFAULT_OUT_RELPATH / RQ2C_RELDIR
    target.mkdir(parents=True, exist_ok=True)
    _write_csv(res["main"], target / "c2_rq2c_main.csv")
    _write_csv(res["interaction"], target / "c2_rq2c_interaction.csv")
    _write_csv(res["slopes"], target / "c2_rq2c_slopes.csv")
    main = res["main"]
    top = main.sort_values(["p", "family", "feature"]).head(5)
    n_pairs = len(pairs)
    fam_info: dict[str, Any] = {
        fam: {"n_candidates": tables[fam]["n_candidates"], "n_retained": len(tables[fam]["kept"])}
        for fam in FAMILIES
    }
    for fam in ("species", "pathway"):
        fam_info[fam]["n_pairs_excluded_failed_profile"] = int(n_pairs - len(valid[fam]))
    fam_info["guild"]["n_pairs_excluded_failed_profile_by_basis"] = {k: int(n_pairs - len(v)) for k, v in valid.items()}
    summary = {
        "stage": "rq2c", "status": "exploratory", "population": "ibd",
        "outcome": "future_log10_fc_plus_1 - index_log10_fc_same_day",
        "cohort": {
            **got, "CD_pairs": int((pairs["diagnosis"] == "CD").sum()),
            "UC_pairs": int((pairs["diagnosis"] == "UC").sum()),
        },
        "seed": res["seed"], "n_perm": res["n_perm"],
        "gee": {
            "family": "Gaussian", "working_correlation": "Independence", "cov_type": "bias_reduced",
            "fallback_cov_type": "robust", "fallback_trigger": "numpy.linalg.LinAlgError from singular (I - H_i)",
        },
        "families": fam_info,
        "main": _rq2c_hits(main),
        "interaction": _rq2c_hits(res["interaction"]),
        "n_robust_fallback_fits": {
            "main": int((main["cov_type_used"] == "robust").sum()),
            "interaction": int((res["interaction"]["cov_type_used"] == "robust").sum()),
        },
        "top5_main_by_p": _records(top[["family", "feature", "coef", "ci_low", "ci_high", "p", "fdr_bh"]]),
        "cross_subtype": {
            "n_features": int(len(res["slopes"])), "r_obs": res["r_obs"], "p_perm": res["p_perm"],
            "B": res["n_perm"], "seed": res["seed"],
            "r_perm_mean": float(res["r_perm"].mean()), "r_perm_sd": float(res["r_perm"].std(ddof=1)),
            "max_abs_ols_gee_slope_difference": res["max_abs_ols_gee_diff"],
        },
        "environment": _versions(),
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    safe_json_dump(summary, target / "c2_rq2c_summary.json")
    return summary


def run_rq2b(
    cfg_path: str | Path | None = None, out_dir: str | Path | None = None, rq2a_path: str | Path | None = None
) -> dict[str, Any]:
    """RQ2b scope record (Amendment 1 section 5.3; orchestrator decision 2026-11-23).

    Scope is the RQ2a pathways at FDR < 0.05. The corrected RQ2a has none, so RQ2b is not run and no
    stratified data are read; the stage raises if RQ2a has any pathway hit, so it can never silently
    skip real hits.
    """
    paths = resolve_project_paths(cfg_path, strict=True)
    src = Path(rq2a_path) if rq2a_path is not None else paths.repo_root / DEFAULT_OUT_RELPATH / "c2_lme_all.csv"
    if not src.exists():
        raise FileNotFoundError(f"RQ2a result table not found: {src}")
    lme = pd.read_csv(src, usecols=["family", "feature", "fdr_bh"])
    pw = lme[lme["family"] == "pathway"]
    if pw.empty:
        raise ValueError(f"{src} has no pathway rows")
    n_hits = int((pw["fdr_bh"] < FDR_ALPHA).sum())
    if n_hits != 0:
        raise ValueError(f"RQ2a has {n_hits} pathway hit(s) at FDR < {FDR_ALPHA}: RQ2b must be run on them")
    summary = {
        "stage": "rq2b", "status": "not_run_no_qualifying_pathways",
        "scope_rule": "RQ2b is restricted to the RQ2a pathways with BH-FDR < 0.05 (Amendment 1 section 5.3)",
        "rq2a_source": src.name, "n_rq2a_pathways_tested": int(len(pw)), "n_rq2a_pathway_hits": n_hits,
        "alpha": FDR_ALPHA, "stratified_data_read": False,
        "note": "No stratified HUMAnN3 data were read; no contributor analysis was performed.",
        "environment": _versions(),
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    target = Path(out_dir) if out_dir is not None else paths.repo_root / DEFAULT_OUT_RELPATH / RQ2B_RELDIR
    target.mkdir(parents=True, exist_ok=True)
    safe_json_dump(summary, target / "c2_rq2b_summary.json")
    return summary


# ---------------------------------------------------------------------------------------------
# Supplement (Amendment 1 section 5.5, P-5(c)): subtype and nonIBD RQ2a, descriptive only
# ---------------------------------------------------------------------------------------------

SUPPLEMENT_RELDIR = Path("supplement")
MAX_SUPPLEMENT_JOBS = 2
INFLUENTIAL_PARTICIPANT = "H4009"
# (output stem, diagnosis, excluded participants)
SUPPLEMENT_PLAN = (
    ("cd", "CD", ()),
    ("uc", "UC", ()),
    ("nonibd", "nonIBD", ()),
    ("nonibd_minus_H4009", "nonIBD", (INFLUENTIAL_PARTICIPANT,)),
)
SUPPLEMENT_STATUS = "supplementary, no FDR-based claims"


def subgroup_cohort(cohort: pd.DataFrame, diagnosis: str, exclude: tuple[str, ...] = ()) -> pd.DataFrame:
    """Visits of one diagnosis, minus `exclude` participants (each must be present in that diagnosis)."""
    sub = cohort[cohort["diagnosis"].astype(str) == diagnosis]
    if sub.empty:
        raise ValueError(f"no visits with diagnosis {diagnosis!r}")
    absent = sorted(set(exclude) - set(sub["participant_id"].astype(str)))
    if absent:
        raise ValueError(f"excluded participants {absent} are not in diagnosis {diagnosis!r}")
    return sub[~sub["participant_id"].astype(str).isin(exclude)].reset_index(drop=True)


def run_supplement_tables(
    cohort: pd.DataFrame,
    species: pd.DataFrame,
    pathways: pd.DataFrame,
    labels: pd.DataFrame,
    guilds_cfg: dict[str, Any],
    primary_hits: pd.DataFrame,
    out_dir: Path,
    n_jobs: int = MAX_SUPPLEMENT_JOBS,
) -> dict[str, Any]:
    """Refit RQ2a (retention/CLR on each subgroup's own visits) per `SUPPLEMENT_PLAN` entry and write outputs."""
    if not 1 <= n_jobs <= MAX_SUPPLEMENT_JOBS:
        raise ValueError(f"n_jobs must be in [1, {MAX_SUPPLEMENT_JOBS}], got {n_jobs}")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    species, pathways = _restrict_tables(cohort, species, pathways)
    subgroups: dict[str, Any] = {}
    for stem, dx, exclude in SUPPLEMENT_PLAN:
        sub = subgroup_cohort(cohort, dx, exclude)
        res, fam_sum, dropped, _ = fit_rq2a(sub, species, pathways, labels, guilds_cfg, stem, n_jobs=n_jobs)
        _write_csv(res, out_dir / f"c2_lme_{stem}.csv")
        diag_levels = int(sub["diagnosis"].nunique())
        hits = {}
        for _, h in primary_hits.iterrows():
            row = res[(res["family"] == h["family"]) & (res["feature"] == h["feature"])]
            if row.empty:
                hits[h["feature"]] = {"family": h["family"], "retained": False}
            else:
                r = row.iloc[0]
                hits[h["feature"]] = {
                    "family": h["family"], "retained": True, "beta_within": float(r["beta_within"]),
                    "ci_low": float(r["ci_low"]), "ci_high": float(r["ci_high"]),
                    "p_within": float(r["p_within"]), "fdr_bh": float(r["fdr_bh"]),
                    "status": str(r["status"]), "n_obs": int(r["n_obs"]),
                }
        subgroups[stem] = {
            "diagnosis": dx, "excluded_participants": list(exclude),
            "cohort": {"visits": int(len(sub)), "participants": int(sub["participant_id"].nunique())},
            "diagnosis_covariate": (
                "constant in the subgroup: no diagnosis column is created" if diag_levels == 1 else "kept"
            ),
            "dropped_columns_counts": {
                str(k): int(v) for k, v in res["dropped_columns"].astype(object).where(res["dropped_columns"].notna(), "").value_counts().sort_index().items()
            },
            "families": fam_sum, "dropped_features": {k: len(v) for k, v in dropped.items()},
            "primary_hits": hits,
        }
    summary = {
        "stage": "supplement", "status": SUPPLEMENT_STATUS,
        "fdr_note": "BH-FDR is computed per family per subgroup and is descriptive only (P-5(c))",
        "seed": SEED, "primary_hits_source": [f"{r.family}|{r.feature}" for r in primary_hits.itertuples()],
        "subgroups": subgroups, "environment": _versions(),
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    safe_json_dump(summary, out_dir / "c2_supplement_summary.json")
    return summary


def run_supplement(
    cfg_path: str | Path | None = None, out_dir: str | Path | None = None, n_jobs: int = MAX_SUPPLEMENT_JOBS
) -> dict[str, Any]:
    """Supplementary subgroup RQ2a on development visits (CD, UC, nonIBD, nonIBD without H4009)."""
    paths, cohort, species, pathways, labels, guilds_cfg = _load_inputs(cfg_path, "all")
    primary = pd.read_csv(paths.repo_root / DEFAULT_OUT_RELPATH / "c2_lme_all.csv", usecols=["family", "feature", "fdr_bh"])
    primary_hits = primary[primary["fdr_bh"] < FDR_ALPHA][["family", "feature"]].reset_index(drop=True)
    target = Path(out_dir) if out_dir is not None else paths.repo_root / DEFAULT_OUT_RELPATH / SUPPLEMENT_RELDIR
    return run_supplement_tables(cohort, species, pathways, labels, guilds_cfg, primary_hits, target, n_jobs)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="MICRO-TRACE C2 v2 runner")
    parser.add_argument("--stage", required=True, choices=["rq2a", "robustness", "rq2b", "rq2c", "supplement"])
    parser.add_argument("--population", default="ibd", choices=["ibd", "all"])
    parser.add_argument("--out-dir", default=None)
    parser.add_argument("--config", default=None)
    parser.add_argument("--n-jobs", type=int, default=None)
    parser.add_argument("--parts", nargs="+", default=list(ROBUSTNESS_PARTS), choices=list(ROBUSTNESS_PARTS))
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    if args.stage == "supplement":
        summary = run_supplement(args.config, args.out_dir, MAX_SUPPLEMENT_JOBS if args.n_jobs is None else args.n_jobs)
        for stem, sg in summary["subgroups"].items():
            print(stem, sg["cohort"])
            for fam, counts in sg["families"].items():
                print("  ", fam, {k: v for k, v in counts.items() if k in ("n_retained", "n_tested", "hits_fdr_0.05", "hits_fdr_0.10")})
        return 0
    if args.stage == "rq2b":
        summary = run_rq2b(args.config, args.out_dir)
        print("rq2b", summary["status"], "n_rq2a_pathway_hits", summary["n_rq2a_pathway_hits"])
        return 0
    if args.stage == "rq2c":
        n_jobs = MAX_RQ2C_JOBS if args.n_jobs is None else args.n_jobs
        summary = run_rq2c(args.config, args.out_dir, n_jobs)
        for key in ("main", "interaction"):
            for fam, counts in summary[key].items():
                print(key, fam, {k: v for k, v in counts.items() if not isinstance(v, dict)})
        print("cross_subtype", summary["cross_subtype"])
        print("robust_fallback_fits", summary["n_robust_fallback_fits"])
        return 0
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
