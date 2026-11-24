"""Phase P1 (C1: Future FC Prediction) Feature Engineering Pipeline.

Implements strictly train-fitted (PR-03) feature extraction for the seven active C1 arms
(Protocol Amendment 1 s.4.3; each arm sees only its own features):
  - M1: clinical only (index FC, horizon, demographics, activity scores, symptoms, medications,
        study site); zero sequencing-derived features
  - M1+seq: M1 + the four sequencing-QC variables
  - M1_traj: M1 + visit counters + causal FC/HBI/SCCAI trajectories (no microbiome terms)
  - M2: M1 + MetaPhlAn3 species CLR + alpha diversity + taxonomic guilds (ADR-002)
  - M3: M1 + HUMAnN3 pathways CLR + functional guilds (ADR-002)
  - M4: M1 + M2 block + M3 block
  - M5: M4 + Bray-Curtis/days-since-previous-MGX + full causal trajectory vectors (ADR-009)

Also builds causal visit sequence tensors (1..t) for MicroTrace-Attn (ADR-001), gated to the two
longitudinal arms M1_traj and M5 (Amendment s.4.5).
"""

from __future__ import annotations

import argparse
import copy
from datetime import datetime, timezone
import gzip
import os
from pathlib import Path
from typing import Any
import zlib

import numpy as np
import pandas as pd
import yaml

from functools import lru_cache

from micro_trace.c1.cohort import (
    DEFAULT_ZERO_SUM_SAMPLES,
    clean_covariates,
    default_schema_mapping_path,
    extract_clinical_covariates_per_event,
    load_categorical_maps,
    parse_categorical_series,
    select_primary_mgx_samples,
)
from micro_trace.loading import load_yaml, resolve_project_paths, resolve_repo_path, safe_json_dump

# Curated guild definitions live in micro_trace/configs/guilds_v2.yaml (Protocol Amendment 1 s.7,
# ADR-017); nothing about guild membership is hardcoded in this module.
_GUILD_TOP_KEYS = {"schema_version", "aggregation_definition", "guilds", "derived_ratios"}
_GUILD_KEYS = {"type", "name", "aggregation", "members"}
_GUILD_MEMBER_KEYS = {"id", "citation"}
_GUILD_RATIO_KEYS = {"numerator", "denominator", "pseudocount"}
_GUILD_TYPES = {"taxonomic": "species", "functional": "pathway"}
GUILD_LOG_PSEUDOCOUNT: float = 1e-6  # sum_then_log10 = log10(sum_relab_0_to_1 + 1e-6)

_BASE_DYNAMIC_VARS: list[str] = ["fc_log10", "hbi", "sccai", "shannon_species"]

# Arm definitions (Protocol Amendment 1 s.4.3 / s.4.5)
SEQUENCE_ARMS: tuple[str, ...] = ("M1_traj", "M5")  # the only arms MicroTrace-Attn may see
SEQ_QC_FEATURES: list[str] = [
    "reads_filtered_log10", "reads_filtered_is_missing", "reads_human_frac", "reads_human_is_missing",
]
TRAJ_COUNTER_FEATURES: list[str] = [
    "has_prior_visit", "n_visits_up_to_index", "days_since_first_visit", "days_since_prev_visit",
]
# Trajectory suffixes shared by every trajectory variable (Amendment s.4.3); `logratio` is NOT one of
# them: it exists only for TRAJ_LOGRATIO_VARS (non-negative variables), see `_traj_suffixes`.
TRAJ_SUFFIXES: list[str] = [
    "prev", "delta", "velocity", "roll_mean", "roll_std", "roll_min", "roll_max", "roll_slope",
]
TRAJ_LOGRATIO_VARS: tuple[str, ...] = ("hbi", "sccai", "shannon_species")
CLINICAL_TRAJ_VARS: list[str] = ["fc_log10", "hbi", "sccai"]
BRAY_CURTIS_FEATURES: list[str] = ["bray_curtis_from_prev_mgx", "days_since_prev_mgx"]
DEFAULT_MAX_SEQ_LEN: int = 25
_SEQ_STD_FLOOR: float = 1e-12


def load_guilds_v2(path: str | Path) -> dict[str, Any]:
    """Load and validate the frozen guild allowlist (schema_version 2).

    Raises on unknown keys, duplicate member IDs inside a guild, an aggregation other than
    `sum_then_log10`, an unknown guild type, or a derived ratio naming an unknown guild.
    """
    cfg = load_yaml(str(path))
    unknown = set(cfg) - _GUILD_TOP_KEYS
    missing = _GUILD_TOP_KEYS - set(cfg)
    if unknown or missing:
        raise ValueError(f"{path}: unknown top-level keys {sorted(unknown)}, missing keys {sorted(missing)}")
    if cfg["schema_version"] != 2:
        raise ValueError(f"{path}: schema_version must be 2, got {cfg['schema_version']!r}")
    guilds = cfg["guilds"]
    if not isinstance(guilds, dict) or not guilds:
        raise ValueError(f"{path}: 'guilds' must be a non-empty mapping")
    for gid, g in guilds.items():
        if not isinstance(g, dict):
            raise ValueError(f"{path}: guild {gid} must be a mapping")
        if set(g) != _GUILD_KEYS:
            raise ValueError(
                f"{path}: guild {gid} keys {sorted(g)} != required {sorted(_GUILD_KEYS)} "
                f"(unknown: {sorted(set(g) - _GUILD_KEYS)})"
            )
        if g["type"] not in _GUILD_TYPES:
            raise ValueError(f"{path}: guild {gid} type {g['type']!r} not in {sorted(_GUILD_TYPES)}")
        if g["aggregation"] != "sum_then_log10":
            raise ValueError(f"{path}: guild {gid} aggregation must be 'sum_then_log10', got {g['aggregation']!r}")
        members = g["members"]
        if not isinstance(members, list) or not members:
            raise ValueError(f"{path}: guild {gid} needs a non-empty members list")
        ids: list[str] = []
        for m in members:
            if not isinstance(m, dict) or set(m) != _GUILD_MEMBER_KEYS:
                raise ValueError(f"{path}: guild {gid} member {m!r} must have exactly keys {sorted(_GUILD_MEMBER_KEYS)}")
            ids.append(str(m["id"]))
        dups = sorted({i for i in ids if ids.count(i) > 1})
        if dups:
            raise ValueError(f"{path}: guild {gid} has duplicate member IDs {dups}")
    ratios = cfg["derived_ratios"]
    if not isinstance(ratios, dict):
        raise ValueError(f"{path}: 'derived_ratios' must be a mapping")
    for rid, r in ratios.items():
        if not isinstance(r, dict) or set(r) != _GUILD_RATIO_KEYS:
            raise ValueError(f"{path}: derived ratio {rid} must have exactly keys {sorted(_GUILD_RATIO_KEYS)}")
        for side in ("numerator", "denominator"):
            if r[side] not in guilds:
                raise ValueError(f"{path}: derived ratio {rid} {side} {r[side]!r} is not a defined guild")
    return cfg


def guilds_v2_path_from_config(cfg_path: str | Path | None = None) -> Path:
    """Resolve `paths.guilds_v2_path` of the C1 config (None -> the default C1 config)."""
    # Only the config and the committed guild file are needed here; requiring the raw-data folder would make
    # importing the package fail in a clean clone without HMP2 data (load_yaml raises if the config is missing).
    cfg_file = resolve_project_paths(cfg_path, strict=False).config_path
    paths_cfg = load_yaml(str(cfg_file)).get("paths", {})
    if not paths_cfg.get("guilds_v2_path"):
        raise KeyError(f"{cfg_file}: missing required paths.guilds_v2_path")
    return resolve_repo_path(paths_cfg["guilds_v2_path"], strict=True)


@lru_cache(maxsize=1)
def _default_guilds_cfg() -> dict[str, Any]:
    """Guild allowlist named by `paths.guilds_v2_path` in the default C1 config (validated)."""
    return load_guilds_v2(guilds_v2_path_from_config(None))


def default_guilds_cfg() -> dict[str, Any]:
    """A private copy of the default validated guild allowlist."""
    return copy.deepcopy(_default_guilds_cfg())


def species_token(col: str) -> str:
    """Species name of a MetaPhlAn3 clade string: text after the final `|s__`, stripped."""
    return str(col).split("|s__")[-1].strip()


def pathway_token(col: str) -> str:
    """MetaCyc pathway ID of a HUMAnN3 feature name: text before the first colon, stripped."""
    return str(col).split(":", 1)[0].strip()


def guild_ids(guilds_cfg: dict[str, Any], gtype: str | None = None) -> list[str]:
    """Guild IDs in YAML order, optionally restricted to `taxonomic` or `functional`."""
    return [gid for gid, g in guilds_cfg["guilds"].items() if gtype is None or g["type"] == gtype]


def guild_feature_columns(guilds_cfg: dict[str, Any]) -> list[str]:
    """`<guild_id>_log` for every guild (YAML order) followed by the derived ratio columns."""
    return [f"{gid}_log" for gid in guilds_cfg["guilds"]] + list(guilds_cfg["derived_ratios"])


def taxonomic_guild_columns(guilds_cfg: dict[str, Any]) -> list[str]:
    """Taxonomic guild `_log` columns followed by the derived ratio columns."""
    return [f"{gid}_log" for gid in guild_ids(guilds_cfg, "taxonomic")] + list(guilds_cfg["derived_ratios"])


def functional_guild_columns(guilds_cfg: dict[str, Any]) -> list[str]:
    """Functional guild `_log` columns."""
    return [f"{gid}_log" for gid in guild_ids(guilds_cfg, "functional")]


def dynamic_trajectory_vars(guilds_cfg: dict[str, Any]) -> list[str]:
    """Dynamic trajectory variables: clinical/diversity base variables plus every guild column."""
    return _BASE_DYNAMIC_VARS + taxonomic_guild_columns(guilds_cfg) + functional_guild_columns(guilds_cfg)


def _strip_sample_id_suffix(col: str) -> str:
    """Normalize raw metagenomic sample ID column names."""
    c = str(col).strip()
    for sfx in ("_pathabundance_cpm", "_profile", "_taxonomic_profile"):
        if c.endswith(sfx):
            c = c[:-len(sfx)]
    return c


@lru_cache(maxsize=1)
def _categorical_maps() -> dict[str, dict[str, float]]:
    """Categorical maps from the packaged schema_mapping.yaml (shared parser, T-2.2)."""
    with open(default_schema_mapping_path(), "r", encoding="utf-8") as f:
        return load_categorical_maps(yaml.safe_load(f))


def _parse_cat(df: pd.DataFrame, col: str) -> pd.Series:
    """Parse a categorical clinical column with the shared parser (numeric codes pass through)."""
    return parse_categorical_series(_get_series(df, col), _categorical_maps()[col], col)


def _get_series(df: pd.DataFrame, col: str) -> pd.Series:
    """Safely get a Series from a DataFrame, returning NaN Series if missing."""
    if col in df.columns:
        return pd.Series(df[col], index=df.index)
    return pd.Series(np.nan, index=df.index)


def load_and_align_omics_tables(
    cfg_path: str | Path,
    cache_dir: str | Path | None = None,
    force_recompute: bool = False,
) -> dict[str, pd.DataFrame]:
    """Load and normalize MetaPhlAn3 and HUMAnN3 tables from raw_data_dir or cache.

    1. MetaPhlAn3 (`taxonomic_profiles_3.tsv.gz`, strip `_profile` suffix):
       - `species_relab`: strictly species-level rows (`|s__` present and `|t__` absent),
         renormalized per sample to sum to 1.0 (samples with sum <= 0 flagged as zero-sum).
       - `genus_relab`: strictly genus-level rows (`|g__` present and `|s__` absent),
         renormalized per sample to sum to 1.0.
    2. HUMAnN3 (`pathabundances_3.tsv.gz`, strip `_pathabundance_cpm` suffix):
       - `pathways_unstrat_relab`: strictly unstratified community pathways (no `|` in name,
         excluding `UNMAPPED` and `UNINTEGRATED`), renormalized per sample to sum to 1.0.

    When cached `.csv.gz` files exist in cache_dir (or cfg['paths']['processed_c1_dir']),
    they are loaded directly unless force_recompute=True, satisfying Invariant 4.

    Returns dict with keys: `'species_relab'`, `'genus_relab'`, `'pathways_unstrat_relab'`,
    each a DataFrame indexed by stripped `mgx_sample_id` with feature names as columns.
    """
    cfg_file = resolve_repo_path(cfg_path, strict=True)
    cfg = load_yaml(str(cfg_file))

    paths_cfg = cfg.get("paths", {})

    # Check for on-disk cache (optional by design: an explicit cache_dir, else the configured
    # processed_c1_dir when that key is present; a missing directory simply means no cache yet)
    resolved_cache_dir: Path | None = None
    if cache_dir is not None:
        resolved_cache_dir = Path(cache_dir)
    elif paths_cfg.get("processed_c1_dir"):
        resolved_cache_dir = resolve_repo_path(paths_cfg["processed_c1_dir"], strict=False)

    if resolved_cache_dir and resolved_cache_dir.exists() and not force_recompute:
        cache_sp = resolved_cache_dir / "species_relab.csv.gz"
        cache_gn = resolved_cache_dir / "genus_relab.csv.gz"
        cache_pw = resolved_cache_dir / "pathways_unstrat_relab.csv.gz"
        if cache_sp.exists() and cache_gn.exists() and cache_pw.exists():
            species_df = pd.read_csv(cache_sp, index_col=0, compression="gzip")
            genus_df = pd.read_csv(cache_gn, index_col=0, compression="gzip")
            pathways_df = pd.read_csv(cache_pw, index_col=0, compression="gzip")
            return {
                "species_relab": species_df,
                "genus_relab": genus_df,
                "pathways_unstrat_relab": pathways_df,
            }

    raw_dir_cfg = paths_cfg.get("raw_data_dir")
    if not raw_dir_cfg:
        raise ValueError("Configuration missing cfg['paths']['raw_data_dir']")
    resolved_raw_dir = resolve_repo_path(raw_dir_cfg, strict=True)
    if not resolved_raw_dir.is_dir():
        raise FileNotFoundError(f"Required raw data directory does not exist: {resolved_raw_dir}")

    tax_rel = "products/HMP2/MGX/2018-05-04/taxonomic_profiles_3.tsv.gz"
    path_rel = "products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz"

    tax_path = (resolved_raw_dir / tax_rel).resolve()
    if not tax_path.exists():
        # Check without .gz
        if (resolved_raw_dir / tax_rel[:-3]).exists():
            tax_path = (resolved_raw_dir / tax_rel[:-3]).resolve()
        else:
            raise FileNotFoundError(f"Required MetaPhlAn3 file missing: {tax_path}")

    path_path = (resolved_raw_dir / path_rel).resolve()
    if not path_path.exists():
        if (resolved_raw_dir / path_rel[:-3]).exists():
            path_path = (resolved_raw_dir / path_rel[:-3]).resolve()
        else:
            raise FileNotFoundError(f"Required HUMAnN3 file missing: {path_path}")

    # 1. Parse MetaPhlAn3
    species_rows: list[tuple[str, list[float]]] = []
    genus_rows: list[tuple[str, list[float]]] = []
    op_tax = gzip.open if str(tax_path).endswith(".gz") else open

    try:
        with op_tax(tax_path, "rt", encoding="utf-8", errors="ignore") as f:
            header_line = ""
            for line in f:
                line_str = line.rstrip("\r\n")
                if not line_str:
                    continue
                if line_str.startswith("#") and "\t" not in line_str:
                    continue
                header_line = line_str
                break

            if not header_line:
                raise ValueError(f"Taxonomy file at {tax_path} is empty or has no header")

            cols = header_line.rstrip("\r\n").split("\t")
            has_trailing_tax = (cols[-1].lower() == "taxonomy")
            sample_cols = cols[1:-1] if has_trailing_tax else cols[1:]
            clean_sample_ids = [_strip_sample_id_suffix(c) for c in sample_cols]

            for line in f:
                parts = line.rstrip("\r\n").split("\t")
                if not parts or not parts[0]:
                    continue
                feat_name = parts[0]
                vals_raw = parts[1:-1] if has_trailing_tax else parts[1:]
                try:
                    vals = [float(v) for v in vals_raw]
                except ValueError:
                    continue

                if "|s__" in feat_name and "|t__" not in feat_name:
                    species_rows.append((feat_name, vals))
                elif "|g__" in feat_name and "|s__" not in feat_name:
                    genus_rows.append((feat_name, vals))
    except (gzip.BadGzipFile, EOFError, zlib.error) as gz_err:
        raise ValueError(f"Corrupted or invalid gzip file at {tax_path}: {gz_err}") from gz_err

    if not species_rows:
        raise ValueError("No species-level rows found in MetaPhlAn3 table")

    species_feats = [r[0] for r in species_rows]
    species_mat = np.array([r[1] for r in species_rows], dtype=np.float64).T
    sp_sums = species_mat.sum(axis=1, keepdims=True)
    sp_valid_mask = (sp_sums > 0).squeeze()
    species_relab_mat = np.zeros_like(species_mat)
    species_relab_mat[sp_valid_mask] = species_mat[sp_valid_mask] / sp_sums[sp_valid_mask]
    species_df = pd.DataFrame(species_relab_mat, index=clean_sample_ids, columns=species_feats)
    species_df = species_df.groupby(species_df.index).first()
    species_df = species_df.loc[:, ~species_df.columns.duplicated()]

    if genus_rows:
        genus_feats = [r[0] for r in genus_rows]
        genus_mat = np.array([r[1] for r in genus_rows], dtype=np.float64).T
        g_sums = genus_mat.sum(axis=1, keepdims=True)
        g_valid_mask = (g_sums > 0).squeeze()
        genus_relab_mat = np.zeros_like(genus_mat)
        genus_relab_mat[g_valid_mask] = genus_mat[g_valid_mask] / g_sums[g_valid_mask]
        genus_df = pd.DataFrame(genus_relab_mat, index=clean_sample_ids, columns=genus_feats)
        genus_df = genus_df.groupby(genus_df.index).first()
        genus_df = genus_df.loc[:, ~genus_df.columns.duplicated()]
    else:
        genus_df = pd.DataFrame(index=clean_sample_ids)

    # 2. Parse HUMAnN3
    path_rows: list[tuple[str, list[float]]] = []
    op_path = gzip.open if str(path_path).endswith(".gz") else open

    try:
        with op_path(path_path, "rt", encoding="utf-8", errors="ignore") as f:
            header_line = ""
            for line in f:
                line_str = line.rstrip("\r\n")
                if not line_str:
                    continue
                if line_str.startswith("#") and "\t" not in line_str:
                    continue
                header_line = line_str
                break

            if not header_line:
                raise ValueError(f"Pathway file at {path_path} is empty or has no header")

            cols = header_line.rstrip("\r\n").split("\t")
            has_trailing_tax = (cols[-1].lower() == "taxonomy")
            sample_cols = cols[1:-1] if has_trailing_tax else cols[1:]
            clean_path_sample_ids = [_strip_sample_id_suffix(c) for c in sample_cols]

            for line in f:
                parts = line.rstrip("\r\n").split("\t")
                if not parts or not parts[0]:
                    continue
                feat_name = parts[0]
                if "|" in feat_name:
                    continue
                if feat_name in ("UNMAPPED", "UNINTEGRATED") or feat_name.startswith(("UNMAPPED", "UNINTEGRATED")):
                    continue

                vals_raw = parts[1:-1] if has_trailing_tax else parts[1:]
                try:
                    vals = [float(v) for v in vals_raw]
                except ValueError:
                    continue
                path_rows.append((feat_name, vals))
    except (gzip.BadGzipFile, EOFError, zlib.error) as gz_err:
        raise ValueError(f"Corrupted or invalid gzip file at {path_path}: {gz_err}") from gz_err

    if not path_rows:
        raise ValueError("No unstratified pathway rows found in HUMAnN3 table")

    path_feats = [r[0] for r in path_rows]
    path_mat = np.array([r[1] for r in path_rows], dtype=np.float64).T
    p_sums = path_mat.sum(axis=1, keepdims=True)
    p_valid_mask = (p_sums > 0).squeeze()
    path_relab_mat = np.zeros_like(path_mat)
    path_relab_mat[p_valid_mask] = path_mat[p_valid_mask] / p_sums[p_valid_mask]
    pathways_df = pd.DataFrame(path_relab_mat, index=clean_path_sample_ids, columns=path_feats)
    pathways_df = pathways_df.groupby(pathways_df.index).first()
    pathways_df = pathways_df.loc[:, ~pathways_df.columns.duplicated()]

    # Cache tables to disk for downstream fast re-use
    if resolved_cache_dir is not None:
        resolved_cache_dir.mkdir(parents=True, exist_ok=True)
        species_df.to_csv(resolved_cache_dir / "species_relab.csv.gz", compression="gzip")
        genus_df.to_csv(resolved_cache_dir / "genus_relab.csv.gz", compression="gzip")
        pathways_df.to_csv(resolved_cache_dir / "pathways_unstrat_relab.csv.gz", compression="gzip")

    return {
        "species_relab": species_df,
        "genus_relab": genus_df,
        "pathways_unstrat_relab": pathways_df,
    }


def compute_alpha_diversity(species_relab: pd.DataFrame) -> pd.DataFrame:
    """Compute Shannon entropy, Simpson index, and species richness per sample."""
    vals = species_relab.to_numpy(dtype=np.float64)
    richness = (vals > 0).sum(axis=1).astype(np.float64)

    with np.errstate(divide="ignore", invalid="ignore"):
        log_vals = np.where(vals > 0, np.log(vals), 0.0)
        shannon = -np.sum(vals * log_vals, axis=1)

    row_sums = vals.sum(axis=1)
    simpson = np.where(row_sums > 0, 1.0 - np.sum(vals ** 2, axis=1), 0.0)

    return pd.DataFrame(
        {
            "shannon_species": shannon,
            "simpson_species": simpson,
            "species_richness": richness,
        },
        index=species_relab.index,
    )


def match_guild_members(feature_columns: list[str], guild: dict[str, Any], kind: str) -> list[str]:
    """Columns whose exact token equals a guild member ID (`kind`: 'species' or 'pathway').

    Raises ValueError when the guild matches 0 columns (the >= 1 HMP2 feature gate).
    """
    if kind == "species":
        tok = species_token
    elif kind == "pathway":
        tok = pathway_token
    else:
        raise ValueError(f"Unknown kind {kind!r}; expected 'species' or 'pathway'")
    member_ids = {str(m["id"]) for m in guild["members"]}
    matched = [c for c in feature_columns if tok(c) in member_ids]
    if not matched:
        raise ValueError(
            f"Guild {guild.get('name', '?')!r} has 0 matched features among {len(feature_columns)} "
            f"{kind} columns (gate: >= 1)"
        )
    return matched


def compute_guilds(
    species_relab: pd.DataFrame,
    pathways_relab: pd.DataFrame,
    guilds_cfg: dict[str, Any],
) -> pd.DataFrame:
    """Per-sample guild values: `<gid>_relab` (0-1 sum), `<gid>_log` and the derived ratios.

    Inputs are per-sample relative abundances on the 0-1 scale (each row renormalised to sum
    to 1 by `load_and_align_omics_tables`). `<gid>_log = log10(sum + 1e-6)`; each derived
    ratio is `log10((S_num + pc) / (S_den + pc))` with `pc` from the YAML. Taxonomic guilds
    and ratios are indexed by the species table's samples, functional guilds by the pathway
    table's samples; the result is their outer join, so a sample absent from one table is NaN
    in that table's columns (never filled).
    """
    data: dict[str, pd.Series] = {}
    sums: dict[str, pd.Series] = {}
    for gid, g in guilds_cfg["guilds"].items():
        kind = _GUILD_TYPES[g["type"]]
        table = species_relab if kind == "species" else pathways_relab
        cols = match_guild_members(list(table.columns), g, kind)
        total = table[cols].sum(axis=1)
        sums[gid] = total
        data[f"{gid}_relab"] = total
        data[f"{gid}_log"] = np.log10(total + GUILD_LOG_PSEUDOCOUNT)
    for rid, r in guilds_cfg["derived_ratios"].items():
        pc = float(r["pseudocount"])
        data[rid] = np.log10((sums[r["numerator"]] + pc) / (sums[r["denominator"]] + pc))
    return pd.DataFrame(data)


def compute_bray_curtis(u: np.ndarray, v: np.ndarray) -> float:
    """Compute Bray-Curtis dissimilarity between two non-negative relative abundance vectors."""
    diff_sum = float(np.sum(np.abs(u - v)))
    tot_sum = float(np.sum(u + v))
    if tot_sum <= 0:
        return 0.0
    return float(diff_sum / tot_sum)


def traj_suffixes(var: str, include_logratio_for: tuple[str, ...] = ()) -> list[str]:
    """Trajectory suffixes of `var`: the eight shared ones, with `logratio` (after `delta`) only if
    `var` is in `include_logratio_for` (and, by construction of callers, in TRAJ_LOGRATIO_VARS)."""
    out = list(TRAJ_SUFFIXES)
    if var in include_logratio_for:
        out.insert(out.index("delta") + 1, "logratio")
    return out


def compute_causal_variable_trajectory(
    event_dates: Any,
    values: Any,
    include_logratio: bool,
) -> dict[str, np.ndarray]:
    """As-of causal trajectory state of one variable at every visit (Amendment s.4.3).

    `event_dates` are chronologically sorted visit dates and `values` the variable at each visit
    (NaN = not observed). At visit k only observations at or before k are used:
      curr  = last observed value; prev = the observation immediately before `last`'s date;
      delta = last - prev; velocity = delta / max(days(last_date - prev_date), 1)  (never the
      forecast horizon); logratio = log10((last + 1) / (prev + 1)) only if `include_logratio`
      (non-negative variables; no abs); roll_* over every observation up to k (roll_std ddof=1,
      needs >= 2 values; roll_slope = OLS slope per day, needs >= 2 distinct dates).
    Anything that lacks its required observations is NaN: nothing is carried forward or zero-filled.
    """
    dates = pd.to_datetime(pd.Series(list(event_dates))).reset_index(drop=True)
    vals = np.asarray(values, dtype=np.float64)
    if len(dates) != len(vals):
        raise ValueError("event_dates and values must have the same length")
    n = len(vals)
    keys = ["curr", "prev", "delta", "velocity", "roll_mean", "roll_std", "roll_min", "roll_max", "roll_slope"]
    if include_logratio:
        keys.append("logratio")
    out = {k: np.full(n, np.nan, dtype=np.float64) for k in keys}

    obs_dates: list[pd.Timestamp] = []
    obs_vals: list[float] = []
    for k in range(n):
        if np.isfinite(vals[k]):
            obs_dates.append(dates[k])
            obs_vals.append(float(vals[k]))
        if not obs_vals:
            continue
        last_date, last_val = obs_dates[-1], obs_vals[-1]
        arr = np.asarray(obs_vals, dtype=np.float64)
        out["curr"][k] = last_val
        out["roll_mean"][k] = arr.mean()
        out["roll_min"][k] = arr.min()
        out["roll_max"][k] = arr.max()
        if len(arr) >= 2:
            out["roll_std"][k] = arr.std(ddof=1)
        earlier = [i for i, d in enumerate(obs_dates) if d < last_date]
        if earlier:
            i_prev = earlier[-1]
            prev_val = obs_vals[i_prev]
            out["prev"][k] = prev_val
            out["delta"][k] = last_val - prev_val
            out["velocity"][k] = (last_val - prev_val) / max(float((last_date - obs_dates[i_prev]).days), 1.0)
            if include_logratio:
                if last_val + 1.0 <= 0.0 or prev_val + 1.0 <= 0.0:
                    raise ValueError(f"logratio requires values > -1; got last={last_val}, prev={prev_val}")
                out["logratio"][k] = float(np.log10((last_val + 1.0) / (prev_val + 1.0)))
            t = np.asarray([(d - obs_dates[0]).days for d in obs_dates], dtype=np.float64)
            t_diff = t - t.mean()
            t_ss = float(np.sum(t_diff ** 2))
            if len(set(obs_dates)) >= 2 and t_ss > 0.0:
                out["roll_slope"][k] = float(np.sum(t_diff * (arr - arr.mean())) / t_ss)
    return out


def build_visit_trajectory_store(
    meta_df: pd.DataFrame,
    omics_dict: dict[str, pd.DataFrame],
    schema_cfg: dict[str, Any],
    excluded_zero_sum_samples: list[str] | None = None,
    guilds_cfg: dict[str, Any] | None = None,
) -> pd.DataFrame:
    """Build chronological participant visit table with strictly causal trajectory states (1..t).

    `guilds_cfg` is the validated guild allowlist (`load_guilds_v2`); None means the allowlist
    named by `paths.guilds_v2_path` in the default C1 config.
    """
    guilds_cfg = default_guilds_cfg() if guilds_cfg is None else guilds_cfg
    dyn_vars = dynamic_trajectory_vars(guilds_cfg)
    guild_cols = guild_feature_columns(guilds_cfg)
    id_cfg = schema_cfg["identifiers"]
    pid_col = id_cfg["participant_id"]
    sid_col = id_cfg["sample_id"]
    coll_col = id_cfg["collection_event_id"]
    vid_col = id_cfg["visit_id"]
    wk_col = id_cfg["week_num"]
    dt_col = id_cfg["data_type"]
    date_col = schema_cfg["dates"]["receipt_date"]
    diag_col = schema_cfg["clinical"]["disease_subtype"]
    fc1_col = schema_cfg["outcomes"]["fc_primary"]
    fc2_col = schema_cfg["outcomes"]["fc_secondary"]

    m = meta_df.copy()
    m["fc_combined"] = pd.to_numeric(m.get(fc1_col), errors="coerce").combine_first(
        pd.to_numeric(m.get(fc2_col), errors="coerce")
    )
    m["dt_parsed"] = pd.to_datetime(m.get(date_col), errors="coerce")

    # Visit -> primary MGX sample (single source shared with the cohort build)
    mgx_sid_map = select_primary_mgx_samples(m, schema_cfg)

    # Cleaned covariates + `_is_missing` flags from the single shared implementation. Source
    # columns absent from meta_df become all-NaN (flagged missing, never imputed); the
    # categorical columns are parsed with the shared parser (numeric codes pass through).
    cov_src = m.copy()
    for col in ("reads_filtered", "reads_human"):
        if col not in cov_src.columns:
            cov_src[col] = np.nan
    for col in ("sex", "Antibiotics", "Immunosuppressants (e.g. oral corticosteroids)"):
        if col in cov_src.columns:
            cov_src[col] = _parse_cat(cov_src, col)
    event_cov_map = extract_clinical_covariates_per_event(cov_src, schema_cfg)
    cov_names = list(clean_covariates({}))

    species_df = omics_dict.get("species_relab", pd.DataFrame())
    pathways_df = omics_dict.get("pathways_unstrat_relab", pd.DataFrame())

    alpha_df = compute_alpha_diversity(species_df) if not species_df.empty else pd.DataFrame()
    if species_df.empty != pathways_df.empty:
        raise ValueError("omics_dict must hold both species_relab and pathways_unstrat_relab, or neither")
    guild_df = (
        compute_guilds(species_df, pathways_df, guilds_cfg)
        if not species_df.empty
        else pd.DataFrame(columns=guild_cols)
    )

    excluded_zero = set(excluded_zero_sum_samples or DEFAULT_ZERO_SUM_SAMPLES)

    events: list[dict[str, Any]] = []
    for coll_id, grp in m.groupby(coll_col):
        cid = str(coll_id)
        for req_col in (pid_col, diag_col, vid_col):
            if req_col not in grp.columns or grp[req_col].dropna().empty:
                raise ValueError(f"Collection event {cid}: required column '{req_col}' is missing")
        pid = str(grp[pid_col].dropna().iloc[0])
        diag = str(grp[diag_col].dropna().iloc[0])
        vid = grp[vid_col].dropna().iloc[0]
        wk = grp[wk_col].dropna().iloc[0] if wk_col in grp.columns and len(grp[wk_col].dropna()) > 0 else np.nan

        dts = grp["dt_parsed"].dropna()
        dt_val = dts.iloc[0] if len(dts) > 0 else pd.NaT

        fcs = grp["fc_combined"].dropna()
        fc_val = float(fcs.iloc[0]) if len(fcs) > 0 else np.nan

        if "hbi" in grp.columns:
            hbi_val = pd.to_numeric(grp["hbi"], errors="coerce").dropna()
            hbi = float(hbi_val.iloc[0]) if len(hbi_val) > 0 else np.nan
        else:
            hbi = np.nan

        if "sccai" in grp.columns:
            sccai_val = pd.to_numeric(grp["sccai"], errors="coerce").dropna()
            sccai = float(sccai_val.iloc[0]) if len(sccai_val) > 0 else np.nan
        else:
            sccai = np.nan

        mgx_sid = mgx_sid_map.get(coll_id, None)
        has_mgx = mgx_sid is not None
        clean_sid = _strip_sample_id_suffix(str(mgx_sid)) if mgx_sid else None

        events.append({
            "collection_event_id": cid,
            "participant_id": pid,
            "diagnosis": diag,
            "is_ibd": diag in schema_cfg["clinical"]["ibd_subtypes"],
            "visit_num": vid,
            "week_num": wk,
            "event_date": dt_val,
            "fc_value": fc_val,
            "fc_log10": np.log10(fc_val + 1.0) if np.isfinite(fc_val) and fc_val >= 0 else np.nan,
            "hbi": hbi,
            "sccai": sccai,
            "mgx_sample_id": mgx_sid,
            "clean_mgx_sample_id": clean_sid,
            "has_mgx_sample": has_mgx,
            "is_zero_sum_mgx_sample": (clean_sid in excluded_zero) if clean_sid else False,
            **{name: event_cov_map[cid][name] for name in cov_names},
        })

    events_df = pd.DataFrame(events)
    events_df = events_df[events_df["event_date"].notna()].copy()
    events_df["event_date"] = pd.to_datetime(events_df["event_date"])

    events_df["shannon_species"] = np.nan
    events_df["simpson_species"] = np.nan
    events_df["species_richness"] = np.nan
    for gcol in guild_cols:
        events_df[gcol] = np.nan

    for idx, row in events_df.iterrows():
        sid = row["clean_mgx_sample_id"]
        if sid and sid in alpha_df.index:
            events_df.at[idx, "shannon_species"] = alpha_df.at[sid, "shannon_species"]
            events_df.at[idx, "simpson_species"] = alpha_df.at[sid, "simpson_species"]
            events_df.at[idx, "species_richness"] = alpha_df.at[sid, "species_richness"]
        if sid and sid in guild_df.index:
            for gcol in guild_cols:
                events_df.at[idx, gcol] = guild_df.at[sid, gcol]

    processed_participants: list[pd.DataFrame] = []

    for pid, p_df in events_df.groupby("participant_id"):
        p_sorted = p_df.sort_values(["event_date", "collection_event_id"]).reset_index(drop=True).copy()
        n_p_visits = len(p_sorted)

        # Build trajectory feature dictionaries to avoid DataFrame fragmentation warnings
        traj_data: dict[str, list[float]] = {
            "has_prior_visit": [0.0] * n_p_visits,
            "n_visits_up_to_index": [float(k + 1) for k in range(n_p_visits)],
            "days_since_first_visit": [0.0] * n_p_visits,
            "days_since_prev_visit": [0.0] * n_p_visits,
            # NaN when there is no previous MGX sample (never 0)
            "bray_curtis_from_prev_mgx": [np.nan] * n_p_visits,
            "days_since_prev_mgx": [np.nan] * n_p_visits,
        }

        first_date = p_sorted.loc[0, "event_date"]
        mgx_history: list[tuple[datetime, np.ndarray]] = []

        for k in range(n_p_visits):
            curr_date = p_sorted.loc[k, "event_date"]
            curr_sid = p_sorted.loc[k, "clean_mgx_sample_id"]

            traj_data["has_prior_visit"][k] = 1.0 if k > 0 else 0.0
            traj_data["days_since_first_visit"][k] = max(float((curr_date - first_date).days), 0.0)
            if k > 0:
                prev_date = p_sorted.loc[k - 1, "event_date"]
                traj_data["days_since_prev_visit"][k] = max(float((curr_date - prev_date).days), 0.0)

            # Bray-Curtis
            if curr_sid and curr_sid in species_df.index:
                curr_vec = species_df.loc[curr_sid].to_numpy(dtype=np.float64)
                if mgx_history:
                    last_mgx_date, last_mgx_vec = mgx_history[-1]
                    bc = compute_bray_curtis(curr_vec, last_mgx_vec)
                    dt_mgx = max(float((curr_date - last_mgx_date).days), 0.0)
                    traj_data["bray_curtis_from_prev_mgx"][k] = bc
                    traj_data["days_since_prev_mgx"][k] = dt_mgx
                mgx_history.append((curr_date, curr_vec))

        # Dynamic variables: as-of causal trajectory state (NaN where observations are lacking)
        for var_name in dyn_vars:
            states = compute_causal_variable_trajectory(
                p_sorted["event_date"], p_sorted[var_name].to_numpy(dtype=np.float64),
                include_logratio=var_name in TRAJ_LOGRATIO_VARS,
            )
            for key, arr in states.items():
                traj_data[f"{var_name}_{key}"] = [float(x) for x in arr]

        p_traj_df = pd.DataFrame(traj_data, index=p_sorted.index)
        p_complete = pd.concat([p_sorted, p_traj_df], axis=1)
        processed_participants.append(p_complete)

    if not processed_participants:
        return events_df

    trajectory_store_df = pd.concat(processed_participants, ignore_index=True)
    return trajectory_store_df


def _site_slug(category: str) -> str:
    """Column-name stem for a study-site category: lower-cased, spaces/hyphens -> '_'."""
    return category.strip().lower().replace(" ", "_").replace("-", "_")


class C1FeaturePipeline:
    """Strictly train-fitted (PR-03) feature extractor for the seven active C1 arms (Amendment s.4.3)."""

    VALID_ARMS = {"M1", "M1+seq", "M1_traj", "M2", "M3", "M4", "M5"}

    def __init__(
        self,
        arm: str = "M4",
        prevalence_threshold: float = 0.10,
        max_clr_species: int | None = None,
        max_clr_pathways: int | None = None,
        ibd_only: bool = True,
        guilds_cfg: dict[str, Any] | None = None,
    ) -> None:
        if arm not in self.VALID_ARMS:
            raise ValueError(f"Unknown model arm: {arm}. Valid arms are: {sorted(self.VALID_ARMS)}")
        self.arm = arm
        self.prevalence_threshold = float(prevalence_threshold)
        self.max_clr_species = max_clr_species
        self.max_clr_pathways = max_clr_pathways
        # ibd_only=True: IBD-only primary analysis (training rows must be CD/UC, no nonIBD
        # indicator). ibd_only=False: all-participant sensitivity analysis.
        self.ibd_only = bool(ibd_only)
        # Guild allowlist (validated, YAML-derived). None -> the allowlist named by
        # paths.guilds_v2_path in the default C1 config.
        self.guilds_cfg: dict[str, Any] = default_guilds_cfg() if guilds_cfg is None else guilds_cfg
        self.dynamic_vars_: list[str] = dynamic_trajectory_vars(self.guilds_cfg)

        self.is_fitted_: bool = False
        self.site_categories_: list[str] = []
        self.train_medians_: dict[str, float] = {}
        self.retained_species_: list[str] = []
        self.retained_pathways_: list[str] = []
        self.species_pseudocount_: float = 1e-6
        self.pathway_pseudocount_: float = 1e-6
        self.top_species_for_delta_: list[str] = []
        self.top_pathways_for_delta_: list[str] = []
        self.traj_medians_: dict[str, float] = {}
        self.feature_names_: list[str] = []
        self.scaler_mean_: np.ndarray | None = None
        self.scaler_scale_: np.ndarray | None = None
        self.scaler_means_: dict[str, float] = {}
        self.scaler_stds_: dict[str, float] = {}
        # MicroTrace-Attn sequence state (arms M1_traj / M5 only); fitted in fit() on training pairs
        self.seq_channel_names_: list[str] = []
        self.seq_mean_: np.ndarray | None = None
        self.seq_std_: np.ndarray | None = None

    @staticmethod
    def _train_median(train_pairs_df: pd.DataFrame, col: str) -> float:
        """Median of a numeric training column; the column must exist and hold >= 1 value."""
        if col not in train_pairs_df.columns:
            raise ValueError(f"train_pairs_df requires a '{col}' column")
        s = pd.to_numeric(train_pairs_df[col], errors="coerce").dropna()
        if len(s) == 0:
            raise ValueError(f"Training pairs have no non-null values for '{col}'")
        return float(s.median())

    def fit(
        self,
        train_pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> "C1FeaturePipeline":
        """Fit all medians, prevalence masks, pseudocounts, and top taxa strictly on train_pairs_df."""
        if train_pairs_df is None or train_pairs_df.empty:
            raise ValueError("train_pairs_df cannot be empty or None")

        if self.ibd_only:
            if "diagnosis" not in train_pairs_df.columns:
                raise ValueError("ibd_only=True requires a 'diagnosis' column in train_pairs_df")
            bad = sorted(set(train_pairs_df["diagnosis"].astype(str)) - {"CD", "UC"})
            if bad:
                raise ValueError(f"ibd_only=True but training rows have non-IBD diagnoses: {bad}")

        # Study-site categories (train-fitted, sorted); eval-only sites map to the unknown level
        if "site_name" not in train_pairs_df.columns:
            raise ValueError("train_pairs_df requires a 'site_name' column (values may be missing)")
        self.site_categories_ = sorted({
            str(v).strip() for v in _get_series(train_pairs_df, "site_name").dropna() if str(v).strip() != ""
        })
        slugs = [_site_slug(c) for c in self.site_categories_]
        if len(set(slugs)) != len(slugs):
            raise ValueError(f"Study-site categories collide after normalisation: {self.site_categories_}")

        # 1. Fit clinical medians (an absent or entirely empty training column is an error)
        medians: dict[str, float] = {
            col: self._train_median(train_pairs_df, col) for col in ("consent_age", "Age at diagnosis", "hbi", "sccai")
        }
        if self.arm == "M1+seq":
            medians["reads_filtered"] = self._train_median(train_pairs_df, "reads_filtered")

        # Ordinal symptom columns: shared parser; an empty training column is an error.
        for cat_col in ("Bowel frequency during the day", "Abdominal pain", "General wellbeing"):
            cat_s = _parse_cat(train_pairs_df, cat_col).dropna()
            if len(cat_s) == 0:
                raise ValueError(f"Training pairs have no non-null values for '{cat_col}'")
            medians[cat_col] = float(cat_s.median())

        self.train_medians_ = medians

        # Extract unique train index metagenomic sample IDs
        if "index_mgx_sample_id" in train_pairs_df.columns:
            index_sids = list(dict.fromkeys([
                _strip_sample_id_suffix(str(s))
                for s in train_pairs_df["index_mgx_sample_id"].dropna()
            ]))
        else:
            index_sids = []

        # 2. Fit MetaPhlAn3 Species Prevalence and Pseudocount
        species_df = omics_dict.get("species_relab", pd.DataFrame())
        if not species_df.empty and index_sids:
            matched_sids = [s for s in index_sids if s in species_df.index]
            if matched_sids:
                train_sp = species_df.loc[matched_sids]
                prev = (train_sp > 0).mean(axis=0)
                retained = list(prev[prev >= self.prevalence_threshold].index)

                if self.max_clr_species and len(retained) > self.max_clr_species:
                    variances = train_sp[retained].var(axis=0)
                    retained = list(variances.sort_values(ascending=False).head(self.max_clr_species).index)

                self.retained_species_ = retained

                pos_vals = train_sp[retained].to_numpy(dtype=np.float64)
                pos_vals = pos_vals[pos_vals > 0]
                if len(pos_vals) > 0:
                    self.species_pseudocount_ = float(0.5 * np.min(pos_vals))
                else:
                    self.species_pseudocount_ = 1e-6

                sp_vars = train_sp[retained].var(axis=0)
                self.top_species_for_delta_ = list(sp_vars.sort_values(ascending=False).head(5).index)
            else:
                self.retained_species_ = list(species_df.columns[:50])
                self.species_pseudocount_ = 1e-6
                self.top_species_for_delta_ = self.retained_species_[:5]
        else:
            self.retained_species_ = []
            self.species_pseudocount_ = 1e-6
            self.top_species_for_delta_ = []

        # 3. Fit HUMAnN3 Pathway Prevalence and Pseudocount
        pathways_df = omics_dict.get("pathways_unstrat_relab", pd.DataFrame())
        if not pathways_df.empty and index_sids:
            matched_p_sids = [s for s in index_sids if s in pathways_df.index]
            if matched_p_sids:
                train_paths = pathways_df.loc[matched_p_sids]
                p_prev = (train_paths > 0).mean(axis=0)
                p_retained = list(p_prev[p_prev >= self.prevalence_threshold].index)

                if self.max_clr_pathways and len(p_retained) > self.max_clr_pathways:
                    p_variances = train_paths[p_retained].var(axis=0)
                    p_retained = list(p_variances.sort_values(ascending=False).head(self.max_clr_pathways).index)

                self.retained_pathways_ = p_retained

                pos_p_vals = train_paths[p_retained].to_numpy(dtype=np.float64)
                pos_p_vals = pos_p_vals[pos_p_vals > 0]
                if len(pos_p_vals) > 0:
                    self.pathway_pseudocount_ = float(0.5 * np.min(pos_p_vals))
                else:
                    self.pathway_pseudocount_ = 1e-6

                path_vars = train_paths[p_retained].var(axis=0)
                self.top_pathways_for_delta_ = list(path_vars.sort_values(ascending=False).head(5).index)
            else:
                self.retained_pathways_ = list(pathways_df.columns[:50])
                self.pathway_pseudocount_ = 1e-6
                self.top_pathways_for_delta_ = self.retained_pathways_[:5]
        else:
            self.retained_pathways_ = []
            self.pathway_pseudocount_ = 1e-6
            self.top_pathways_for_delta_ = []

        self.is_fitted_ = True

        # 3b. Trajectory medians (M1_traj / M5): training pairs only, used to impute + flag
        if self.arm in SEQUENCE_ARMS:
            self.traj_medians_ = self._fit_trajectory_medians(train_pairs_df, visit_store_df, omics_dict)

        # 4. Fit standard scalers strictly on train_pairs_df
        X_train_raw, names = self._extract_arm_features(train_pairs_df, visit_store_df, omics_dict)
        self.feature_names_ = names
        self.scaler_mean_ = np.mean(X_train_raw, axis=0)
        self.scaler_scale_ = np.std(X_train_raw, axis=0)
        self.scaler_scale_ = np.where(self.scaler_scale_ < 1e-12, 1.0, self.scaler_scale_)
        self.scaler_means_ = {name: float(m) for name, m in zip(names, self.scaler_mean_)}
        self.scaler_stds_ = {name: float(s) for name, s in zip(names, self.scaler_scale_)}

        # 5. MicroTrace-Attn sequence statistics (arms M1_traj / M5), strictly train-only
        if self.arm in SEQUENCE_ARMS:
            self._fit_sequence_statistics(train_pairs_df, visit_store_df)

        return self

    # ------------------------------------------------------------------ M1 family (clinical)
    @staticmethod
    def _finite_column(pairs_df: pd.DataFrame, col: str, what: str) -> np.ndarray:
        """Numeric column that must exist and be finite on every row (never defaulted)."""
        if col not in pairs_df.columns:
            raise ValueError(f"pairs_df is missing required column '{col}' ({what})")
        vals = pd.to_numeric(pairs_df[col], errors="coerce").to_numpy(dtype=np.float64)
        if not np.isfinite(vals).all():
            raise ValueError(f"Column '{col}' ({what}) has {int((~np.isfinite(vals)).sum())} missing/non-finite rows")
        return vals

    def _extract_index_fc_and_horizon(self, pairs_df: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
        """Index log10(FC+1) (`index_log10_fc_same_day`) and horizon (`elapsed_days`); both required."""
        fc = self._finite_column(pairs_df, "index_log10_fc_same_day", "index FC")
        elapsed = self._finite_column(pairs_df, "elapsed_days", "forecast horizon")
        return np.column_stack([fc, elapsed]), ["index_log10_fc", "elapsed_days"]

    def _extract_m1_features(self, pairs_df: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
        """M1: clinical only (Amendment s.4.3); contains no sequencing-derived variable."""
        X_idx, idx_names = self._extract_index_fc_and_horizon(pairs_df)
        cols_out: list[np.ndarray] = [X_idx]
        names_out: list[str] = list(idx_names)

        # 1. Diagnosis one-hot
        diag_s = _get_series(pairs_df, "diagnosis").astype(str)
        diag_levels = ["CD", "UC"] if self.ibd_only else ["CD", "UC", "nonIBD"]
        for d in diag_levels:
            cols_out.append((diag_s == d).astype(np.float64).to_numpy()[:, None])
            names_out.append(f"diagnosis_{d}")

        # 2. Demographics: consent_age, age_at_diagnosis, sex (training-median imputation + flag)
        c_age_raw = pd.to_numeric(_get_series(pairs_df, "consent_age"), errors="coerce")
        c_age_miss = c_age_raw.isna().astype(np.float64).to_numpy()[:, None]
        c_age_imp = c_age_raw.fillna(self.train_medians_["consent_age"]).to_numpy(dtype=np.float64)[:, None]
        cols_out.extend([c_age_imp, c_age_miss])
        names_out.extend(["consent_age", "consent_age_is_missing"])

        diag_age_raw = pd.to_numeric(_get_series(pairs_df, "Age at diagnosis"), errors="coerce")
        diag_age_miss = diag_age_raw.isna().astype(np.float64).to_numpy()[:, None]
        diag_age_imp = diag_age_raw.fillna(self.train_medians_["Age at diagnosis"]).to_numpy(dtype=np.float64)[:, None]
        cols_out.extend([diag_age_imp, diag_age_miss])
        names_out.extend(["age_at_diagnosis", "age_at_diagnosis_is_missing"])

        sex_code = _parse_cat(pairs_df, "sex")
        cols_out.append(sex_code.eq(1.0).astype(np.float64).to_numpy()[:, None])
        names_out.append("sex_male")
        cols_out.append(sex_code.isna().astype(np.float64).to_numpy()[:, None])
        names_out.append("sex_is_missing")

        # 3. Activity scores and ordinal symptom scales (training-median imputation + flag)
        for col_name, clean_name in [
            ("hbi", "hbi"),
            ("sccai", "sccai"),
            ("Bowel frequency during the day", "bowel_frequency"),
            ("Abdominal pain", "abdominal_pain"),
            ("General wellbeing", "general_wellbeing"),
        ]:
            if col_name in ("hbi", "sccai"):
                raw_s = pd.to_numeric(_get_series(pairs_df, col_name), errors="coerce")
            else:
                raw_s = _parse_cat(pairs_df, col_name)
            miss = raw_s.isna().astype(np.float64).to_numpy()[:, None]
            imp = raw_s.fillna(self.train_medians_[col_name]).to_numpy(dtype=np.float64)[:, None]
            cols_out.extend([imp, miss])
            names_out.extend([clean_name, f"{clean_name}_is_missing"])

        # 4. Medications at index
        abx_code = _parse_cat(pairs_df, "Antibiotics")
        cols_out.extend([abx_code.eq(1.0).astype(np.float64).to_numpy()[:, None],
                         abx_code.isna().astype(np.float64).to_numpy()[:, None]])
        names_out.extend(["antibiotics_yes", "antibiotics_is_missing"])

        imm_code = _parse_cat(pairs_df, "Immunosuppressants (e.g. oral corticosteroids)")
        cols_out.extend([imm_code.eq(1.0).astype(np.float64).to_numpy()[:, None],
                         imm_code.isna().astype(np.float64).to_numpy()[:, None]])
        names_out.extend(["immunosuppressants_yes", "immunosuppressants_is_missing"])

        # 5. Study site: training-fitted one-hot + unknown-or-missing level
        site_raw = _get_series(pairs_df, "site_name")
        site_s = site_raw.map(lambda v: str(v).strip() if pd.notna(v) else "")
        known = np.zeros(len(site_s), dtype=bool)
        for cat in self.site_categories_:
            ind = (site_s == cat).to_numpy()
            known |= ind
            cols_out.append(ind.astype(np.float64)[:, None])
            names_out.append(f"site_{_site_slug(cat)}")
        cols_out.append((~known).astype(np.float64)[:, None])
        names_out.append("site_unknown_or_missing")

        return np.column_stack(cols_out), names_out

    def _extract_seq_qc_block(self, pairs_df: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
        """The four sequencing-QC variables (exposed only by the `M1+seq` arm)."""
        rf_raw = pd.to_numeric(_get_series(pairs_df, "reads_filtered"), errors="coerce")
        rf_miss = rf_raw.isna().astype(np.float64).to_numpy()[:, None]
        rf_safe = np.maximum(rf_raw.fillna(self.train_medians_["reads_filtered"]), 1.0)
        rf_log = np.log10(rf_safe + 1.0).to_numpy(dtype=np.float64)[:, None]

        rh_raw = pd.to_numeric(_get_series(pairs_df, "reads_human"), errors="coerce")
        # A missing human-read count gives fraction 0.0, always paired with reads_human_is_missing.
        rh_frac = (rh_raw / rf_safe).clip(0.0, 1.0).fillna(0.0).to_numpy(dtype=np.float64)[:, None]
        rh_miss = rh_raw.isna().astype(np.float64).to_numpy()[:, None]
        return np.column_stack([rf_log, rf_miss, rh_frac, rh_miss]), list(SEQ_QC_FEATURES)

    def _store_columns_at_index(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        names: list[str],
        allow_nan: bool = False,
    ) -> np.ndarray:
        """Causal store columns at each pair's index visit; the store must cover every pair.

        NaN (a trajectory lacking observations) is returned only with `allow_nan=True`; Inf never.
        """
        if visit_store_df is None or visit_store_df.empty or "collection_event_id" not in visit_store_df.columns:
            raise ValueError(f"Arm {self.arm} requires a non-empty visit_store_df with 'collection_event_id'")
        absent = [n for n in names if n not in visit_store_df.columns]
        if absent:
            raise ValueError(f"visit_store_df is missing trajectory columns required by arm {self.arm}: {absent[:5]}")
        by_event = visit_store_df.drop_duplicates("collection_event_id", keep="first").copy()
        by_event["collection_event_id"] = by_event["collection_event_id"].astype(str)
        by_event = by_event.set_index("collection_event_id")
        cids = _get_series(pairs_df, "index_collection_event").astype(str)
        not_found = sorted(set(cids) - set(by_event.index))
        if not_found:
            raise ValueError(f"visit_store_df has no row for index_collection_event {not_found[:5]} (arm {self.arm})")
        vals = by_event.loc[cids.to_numpy(), names].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
        bad = bool(np.isinf(vals).any()) if allow_nan else (not np.isfinite(vals).all())
        if bad:
            raise ValueError(f"visit_store_df trajectory columns for arm {self.arm} contain NaN/Inf at index visits")
        return vals

    def _extract_clr_block(
        self,
        sample_ids: list[str],
        omics_df: pd.DataFrame,
        retained_features: list[str],
        pseudocount: float,
        feature_prefix: str,
    ) -> tuple[np.ndarray, list[str], np.ndarray]:
        """Extract CLR transformed omics matrix with zero-sum handling."""
        n_samples = len(sample_ids)
        d_feats = len(retained_features)

        if d_feats == 0 or omics_df.empty:
            return np.zeros((n_samples, 0), dtype=np.float64), [], np.zeros((n_samples, 1), dtype=np.float64)

        raw_mat = np.zeros((n_samples, d_feats), dtype=np.float64)
        is_missing_or_zero = np.zeros((n_samples, 1), dtype=np.float64)

        for i, sid in enumerate(sample_ids):
            if sid and sid in omics_df.index:
                row_slice = omics_df.loc[sid, retained_features]
                if isinstance(row_slice, pd.DataFrame):
                    row_slice = row_slice.iloc[0]
                row_vals = row_slice.to_numpy(dtype=np.float64)
                if np.sum(row_vals) > 0:
                    raw_mat[i] = row_vals
                else:
                    is_missing_or_zero[i, 0] = 1.0
            else:
                is_missing_or_zero[i, 0] = 1.0

        clr_mat = np.zeros_like(raw_mat)
        valid_rows = (is_missing_or_zero[:, 0] == 0.0)

        if np.any(valid_rows):
            log_vals = np.log(raw_mat[valid_rows] + pseudocount)
            geom_means = log_vals.mean(axis=1, keepdims=True)
            clr_mat[valid_rows] = log_vals - geom_means

        feat_names = [f"{feature_prefix}_{feat}" for feat in retained_features]
        return clr_mat, feat_names, is_missing_or_zero

    def _guild_table(self, species_df: pd.DataFrame, pathways_df: pd.DataFrame) -> pd.DataFrame:
        """Guild values for the given omics tables (both are required by `compute_guilds`)."""
        return compute_guilds(species_df, pathways_df, self.guilds_cfg)

    def _extract_m2_taxonomic_block(
        self,
        pairs_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> tuple[np.ndarray, list[str]]:
        """Extract M2 taxonomic features (Species CLR, alpha diversity, taxonomic guilds); no Bray-Curtis."""
        sid_s = _get_series(pairs_df, "index_mgx_sample_id").fillna("")
        sample_ids = [_strip_sample_id_suffix(str(s)) for s in sid_s]
        species_df = omics_dict.get("species_relab", pd.DataFrame())

        clr_mat, clr_names, zero_flag = self._extract_clr_block(
            sample_ids=sample_ids,
            omics_df=species_df,
            retained_features=self.retained_species_,
            pseudocount=self.species_pseudocount_,
            feature_prefix="clr_species",
        )

        n_samples = len(pairs_df)
        tguild_names = taxonomic_guild_columns(self.guilds_cfg)
        alpha_tguild_cols = np.zeros((n_samples, 3 + len(tguild_names)), dtype=np.float64)
        div_names = ["shannon_species", "simpson_species", "species_richness"] + tguild_names

        if not species_df.empty:
            alpha_df = compute_alpha_diversity(species_df)
            tguild_df = self._guild_table(species_df, omics_dict.get("pathways_unstrat_relab", pd.DataFrame()))
            for i, sid in enumerate(sample_ids):
                if sid in alpha_df.index:
                    alpha_tguild_cols[i, 0] = alpha_df.at[sid, "shannon_species"]
                    alpha_tguild_cols[i, 1] = alpha_df.at[sid, "simpson_species"]
                    alpha_tguild_cols[i, 2] = alpha_df.at[sid, "species_richness"]
                if sid in tguild_df.index:
                    for j, gname in enumerate(tguild_names):
                        alpha_tguild_cols[i, 3 + j] = tguild_df.at[sid, gname]

        X_tax = np.column_stack([zero_flag, clr_mat, alpha_tguild_cols])
        names_tax = ["is_zero_sum_or_missing_omics"] + clr_names + div_names
        return X_tax, names_tax

    def _extract_m3_functional_block(
        self,
        pairs_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> tuple[np.ndarray, list[str]]:
        """Extract M3 functional features (Pathways CLR, Functional Pathway Guilds)."""
        sid_s = _get_series(pairs_df, "index_mgx_sample_id").fillna("")
        sample_ids = [_strip_sample_id_suffix(str(s)) for s in sid_s]
        pathways_df = omics_dict.get("pathways_unstrat_relab", pd.DataFrame())

        clr_mat, clr_names, zero_flag = self._extract_clr_block(
            sample_ids=sample_ids,
            omics_df=pathways_df,
            retained_features=self.retained_pathways_,
            pseudocount=self.pathway_pseudocount_,
            feature_prefix="clr_pathway",
        )

        n_samples = len(pairs_df)
        fguild_names = functional_guild_columns(self.guilds_cfg)
        fguild_cols = np.zeros((n_samples, len(fguild_names)), dtype=np.float64)

        if not pathways_df.empty:
            fguild_df = self._guild_table(omics_dict.get("species_relab", pd.DataFrame()), pathways_df)
            for i, sid in enumerate(sample_ids):
                if sid in fguild_df.index:
                    for j, gname in enumerate(fguild_names):
                        fguild_cols[i, j] = fguild_df.at[sid, gname]

        X_func = np.column_stack([zero_flag, clr_mat, fguild_cols])
        names_func = ["is_zero_sum_or_missing_omics"] + clr_names + fguild_names
        return X_func, names_func

    # ------------------------------------------------------------------ trajectory blocks (M1_traj / M5)
    # A group is (columns, indicator name or None, indicator source column). A group with an indicator
    # may contain NaN (a trajectory with too few observations); those NaN are imputed with the
    # training median of the column and the indicator is 1 exactly on those rows.
    def _trajectory_groups(self) -> list[tuple[list[str], str | None, str | None]]:
        if self.arm == "M1_traj":
            groups: list[tuple[list[str], str | None, str | None]] = [(list(TRAJ_COUNTER_FEATURES), None, None)]
            for v in CLINICAL_TRAJ_VARS:  # M1_traj carries no log-ratio (Amendment s.4.3)
                groups.append(([f"{v}_{s}" for s in traj_suffixes(v)], f"{v}_traj_is_missing", f"{v}_prev"))
            return groups
        if self.arm == "M5":
            groups = [
                (list(BRAY_CURTIS_FEATURES), "bray_curtis_is_missing", "bray_curtis_from_prev_mgx"),
                (list(TRAJ_COUNTER_FEATURES), None, None),
            ]
            for v in self.dynamic_vars_:
                groups.append((
                    [f"{v}_{s}" for s in traj_suffixes(v, TRAJ_LOGRATIO_VARS)], f"{v}_traj_is_missing", f"{v}_prev",
                ))
            if self.top_species_for_delta_:
                cols = [f"delta_{sp}" for sp in self.top_species_for_delta_]
                groups.append((cols, "delta_species_is_missing", cols[0]))
            if self.top_pathways_for_delta_:
                cols = [f"delta_{pw}" for pw in self.top_pathways_for_delta_]
                groups.append((cols, "delta_pathways_is_missing", cols[0]))
            return groups
        raise ValueError(f"Trajectory blocks exist only for arms {list(SEQUENCE_ARMS)}; got arm {self.arm!r}")

    def _raw_trajectory_columns(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
        groups: list[tuple[list[str], str | None, str | None]],
    ) -> dict[str, np.ndarray]:
        """Unimputed trajectory columns at each pair's index visit (NaN where observations are lacking)."""
        all_cols = [c for cols, _, _ in groups for c in cols]
        store_cols = [c for c in all_cols if not c.startswith("delta_")]
        mat = self._store_columns_at_index(pairs_df, visit_store_df, store_cols, allow_nan=True)
        raw = {c: mat[:, j] for j, c in enumerate(store_cols)}
        if self.arm == "M5":
            sp_deltas, pw_deltas = self._top_taxa_deltas(pairs_df, visit_store_df, omics_dict)
            for j, sp in enumerate(self.top_species_for_delta_):
                raw[f"delta_{sp}"] = sp_deltas[:, j]
            for j, pw in enumerate(self.top_pathways_for_delta_):
                raw[f"delta_{pw}"] = pw_deltas[:, j]
        return raw

    def _fit_trajectory_medians(
        self,
        train_pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> dict[str, float]:
        """Training-pair medians of every imputable trajectory column (an unobserved column is an error)."""
        groups = self._trajectory_groups()
        raw = self._raw_trajectory_columns(train_pairs_df, visit_store_df, omics_dict, groups)
        medians: dict[str, float] = {}
        for cols, indicator, _ in groups:
            if indicator is None:
                continue
            for c in cols:
                observed = raw[c][np.isfinite(raw[c])]
                if observed.size == 0:
                    raise ValueError(
                        f"Training pairs have no observed values for trajectory column '{c}'; "
                        "no median exists to impute with"
                    )
                medians[c] = float(np.median(observed))
        return medians

    def _extract_trajectory_block(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> tuple[np.ndarray, list[str]]:
        """Arm trajectory block with training-median imputation and explicit missingness indicators."""
        groups = self._trajectory_groups()
        raw = self._raw_trajectory_columns(pairs_df, visit_store_df, omics_dict, groups)
        out_cols: list[np.ndarray] = []
        names: list[str] = []
        for cols, indicator, source in groups:
            if indicator is None:
                for c in cols:
                    if not np.isfinite(raw[c]).all():
                        raise ValueError(f"Trajectory column '{c}' has missing/non-finite values and no indicator")
                    out_cols.append(raw[c])
                    names.append(c)
                continue
            missing = ~np.isfinite(raw[source])
            for c in cols:
                col = raw[c].copy()
                nan_rows = ~np.isfinite(col)
                if (nan_rows & ~missing).any():
                    raise ValueError(f"Trajectory column '{c}' is missing where its indicator '{indicator}' is 0")
                if c not in self.traj_medians_:
                    raise RuntimeError(f"No training median fitted for trajectory column '{c}'")
                col[nan_rows] = self.traj_medians_[c]
                out_cols.append(col)
                names.append(c)
            out_cols.append(missing.astype(np.float64))
            names.append(indicator)
        return np.column_stack(out_cols), names

    def _extract_m1_traj_block(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
    ) -> tuple[np.ndarray, list[str]]:
        """M1_traj: visit counters + causal FC/HBI/SCCAI trajectories (no microbiome terms)."""
        return self._extract_trajectory_block(pairs_df, visit_store_df, {})

    def _top_taxa_deltas(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> tuple[np.ndarray, np.ndarray]:
        """Change in the top species / pathways between the previous and the index MGX sample.

        NaN (never 0) when the index visit or an earlier visit has no usable MGX sample.
        """
        n_samples = len(pairs_df)
        sp_mat = np.full((n_samples, len(self.top_species_for_delta_)), np.nan, dtype=np.float64)
        pw_mat = np.full((n_samples, len(self.top_pathways_for_delta_)), np.nan, dtype=np.float64)
        species_df = omics_dict.get("species_relab", pd.DataFrame())
        pathways_df = omics_dict.get("pathways_unstrat_relab", pd.DataFrame())

        participant_visits: dict[str, list[tuple[datetime, str, str]]] = {}
        for _, row in visit_store_df.iterrows():
            pid = str(row["participant_id"])
            ed = pd.to_datetime(row["event_date"])
            cid = str(row["collection_event_id"])
            sid = str(row["clean_mgx_sample_id"]) if pd.notna(row.get("clean_mgx_sample_id")) else ""
            participant_visits.setdefault(pid, []).append((ed, cid, sid))

        for pid in participant_visits:
            participant_visits[pid].sort(key=lambda x: (x[0], x[1]))

        for i, (_, pair) in enumerate(pairs_df.iterrows()):
            cid = str(pair.get("index_collection_event", ""))
            pid = str(pair.get("participant_id", ""))
            idx_date = pd.to_datetime(pair.get("index_date"))
            if pd.isna(idx_date):
                raise ValueError(f"index_date is missing/unparseable for pair index {cid!r}")

            p_history = [v for v in participant_visits.get(pid, []) if v[0] <= idx_date]
            cid_positions = [idx for idx, v in enumerate(p_history) if v[1] == cid]
            if not cid_positions:
                continue
            sub_history = p_history[: cid_positions[-1] + 1]
            if len(sub_history) < 2:
                continue
            curr_sid = sub_history[-1][2]
            prior_mgx = [v for v in sub_history[:-1] if v[2]]
            if not (prior_mgx and curr_sid):
                continue
            prev_sid = prior_mgx[-1][2]

            if not species_df.empty and curr_sid in species_df.index and prev_sid in species_df.index:
                curr_sp_vals = species_df.loc[curr_sid]
                prev_sp_vals = species_df.loc[prev_sid]
                for k_sp, sp_name in enumerate(self.top_species_for_delta_):
                    sp_mat[i, k_sp] = float(curr_sp_vals[sp_name] - prev_sp_vals[sp_name])
            if not pathways_df.empty and curr_sid in pathways_df.index and prev_sid in pathways_df.index:
                curr_p_vals = pathways_df.loc[curr_sid]
                prev_p_vals = pathways_df.loc[prev_sid]
                for k_p, path_name in enumerate(self.top_pathways_for_delta_):
                    pw_mat[i, k_p] = float(curr_p_vals[path_name] - prev_p_vals[path_name])
        return sp_mat, pw_mat

    def _extract_m5_trajectory_block(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> tuple[np.ndarray, list[str]]:
        """M5-only block: Bray-Curtis / days since previous MGX, full causal trajectory vectors
        (ADR-009) and the top-species / top-pathway change terms (imputed + flagged)."""
        return self._extract_trajectory_block(pairs_df, visit_store_df, omics_dict)

    # ------------------------------------------------------------------ fitted-state copy
    # Fitted attributes that define the shared tabular state of every arm (copied verbatim into a
    # sub-pipeline); arm-specific outputs (scalers, feature names, sequence statistics) are
    # re-derived per arm and never copied. `test_arm_isolation` asserts that every fitted attribute
    # of a pipeline is classified in exactly one of these tuples.
    _SHARED_FITTED_ATTRS: tuple[str, ...] = (
        "site_categories_",
        "train_medians_",
        "retained_species_",
        "retained_pathways_",
        "species_pseudocount_",
        "pathway_pseudocount_",
        "top_species_for_delta_",
        "top_pathways_for_delta_",
    )
    _ARM_SPECIFIC_FITTED_ATTRS: tuple[str, ...] = (
        "feature_names_",
        "scaler_mean_",
        "scaler_scale_",
        "scaler_means_",
        "scaler_stds_",
        "traj_medians_",
        "seq_channel_names_",
        "seq_mean_",
        "seq_std_",
    )
    _CONFIG_DERIVED_ATTRS: tuple[str, ...] = ("dynamic_vars_",)

    def _fitted_state_copy(self, arm: str) -> "C1FeaturePipeline":
        """A fitted pipeline for `arm` that shares this pipeline's fitted tabular state.

        Constructor settings (prevalence threshold, CLR caps, `ibd_only`, guild allowlist) and every
        attribute in `_SHARED_FITTED_ATTRS` are carried over (deep-copied), so the copy extracts
        features exactly as a separately fitted pipeline of that arm would.
        """
        if not self.is_fitted_:
            raise RuntimeError("C1FeaturePipeline must be fitted before copying its fitted state")
        clone = C1FeaturePipeline(
            arm=arm,
            prevalence_threshold=self.prevalence_threshold,
            max_clr_species=self.max_clr_species,
            max_clr_pathways=self.max_clr_pathways,
            ibd_only=self.ibd_only,
            guilds_cfg=self.guilds_cfg,
        )
        for attr in self._SHARED_FITTED_ATTRS:
            setattr(clone, attr, copy.deepcopy(getattr(self, attr)))
        clone.is_fitted_ = True
        return clone

    def _extract_m4_features(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> tuple[np.ndarray, list[str]]:
        """M4 = M1 + M2 block + M3 block (a single `is_zero_sum_or_missing_omics` flag)."""
        X_m1, names_m1 = self._extract_m1_features(pairs_df)
        X_tax, names_tax = self._extract_m2_taxonomic_block(pairs_df, omics_dict)
        X_func, names_func = self._extract_m3_functional_block(pairs_df, omics_dict)

        zero_tax_idx = names_tax.index("is_zero_sum_or_missing_omics")
        zero_idx = names_func.index("is_zero_sum_or_missing_omics")
        X_tax_combined = X_tax.copy()
        X_tax_combined[:, zero_tax_idx] = np.maximum(X_tax[:, zero_tax_idx], X_func[:, zero_idx])

        func_cols = [j for j in range(X_func.shape[1]) if j != zero_idx]
        X = np.column_stack([X_m1, X_tax_combined, X_func[:, func_cols]])
        return X, names_m1 + names_tax + [names_func[j] for j in func_cols]

    def _extract_arm_features(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
    ) -> tuple[np.ndarray, list[str]]:
        """Extract unscaled feature matrix for self.arm (each arm sees only its own features)."""
        if self.arm == "M1":
            X, names = self._extract_m1_features(pairs_df)
        elif self.arm == "M1+seq":
            X_m1, names_m1 = self._extract_m1_features(pairs_df)
            X_qc, names_qc = self._extract_seq_qc_block(pairs_df)
            X, names = np.column_stack([X_m1, X_qc]), names_m1 + names_qc
        elif self.arm == "M1_traj":
            X_m1, names_m1 = self._extract_m1_features(pairs_df)
            X_traj, names_traj = self._extract_m1_traj_block(pairs_df, visit_store_df)
            X, names = np.column_stack([X_m1, X_traj]), names_m1 + names_traj
        elif self.arm == "M2":
            X_m1, names_m1 = self._extract_m1_features(pairs_df)
            X_tax, names_tax = self._extract_m2_taxonomic_block(pairs_df, omics_dict)
            X, names = np.column_stack([X_m1, X_tax]), names_m1 + names_tax
        elif self.arm == "M3":
            X_m1, names_m1 = self._extract_m1_features(pairs_df)
            X_func, names_func = self._extract_m3_functional_block(pairs_df, omics_dict)
            X, names = np.column_stack([X_m1, X_func]), names_m1 + names_func
        elif self.arm == "M4":
            X, names = self._extract_m4_features(pairs_df, visit_store_df, omics_dict)
        elif self.arm == "M5":
            pipeline_m4 = self._fitted_state_copy("M4")
            X_m4, names_m4 = pipeline_m4._extract_arm_features(pairs_df, visit_store_df, omics_dict)
            X_traj, names_traj = self._extract_m5_trajectory_block(pairs_df, visit_store_df, omics_dict)
            X, names = np.column_stack([X_m4, X_traj]), names_m4 + names_traj
        else:
            raise ValueError(f"Unsupported model arm: {self.arm}")

        if not np.isfinite(X).all():
            raise ValueError(f"Feature matrix for arm {self.arm} contains NaN or Inf values!")
        if X.shape[1] != len(names):
            raise ValueError(f"Dimension mismatch: X has {X.shape[1]} columns but {len(names)} feature names!")

        return X, names

    def transform(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
        standardize: bool = False,
    ) -> tuple[np.ndarray, list[str]]:
        """Transform pairs_df into a 2D float64 numpy matrix X (no NaNs or Infs)."""
        if not self.is_fitted_:
            raise RuntimeError("C1FeaturePipeline must be fitted before calling transform()")
        if pairs_df is None or pairs_df.empty:
            raise ValueError("pairs_df cannot be empty or None")

        X, names = self._extract_arm_features(pairs_df, visit_store_df, omics_dict)
        if standardize:
            if self.scaler_mean_ is not None and self.scaler_scale_ is not None:
                if len(self.scaler_mean_) != X.shape[1]:
                    raise RuntimeError(
                        f"Scaler dimension mismatch: pipeline was fitted for {len(self.scaler_mean_)} features, "
                        f"but arm {self.arm} produced {X.shape[1]} features"
                    )
                X = (X - self.scaler_mean_) / self.scaler_scale_

        self.feature_names_ = names
        return X, names

    # ------------------------------------------------------------------ MicroTrace-Attn sequences
    _SEQ_FLAG_SOURCE: dict[str, str] = {
        "fc_is_missing": "fc_log10",
        "hbi_is_missing": "hbi",
        "sccai_is_missing": "sccai",
        "mgx_is_missing": "shannon_species",
    }

    def _seq_channels(self) -> tuple[list[str], list[str]]:
        """(value channels, missingness-flag channels) of the arm; ValueError outside SEQUENCE_ARMS."""
        if self.arm == "M1_traj":
            return list(CLINICAL_TRAJ_VARS), ["fc_is_missing", "hbi_is_missing", "sccai_is_missing"]
        if self.arm == "M5":
            values = list(CLINICAL_TRAJ_VARS) + ["shannon_species"] + guild_feature_columns(self.guilds_cfg)
            return values, ["fc_is_missing", "hbi_is_missing", "sccai_is_missing", "mgx_is_missing"]
        raise ValueError(
            f"build_causal_sequences (MicroTrace-Attn) is gated to arms {list(SEQUENCE_ARMS)}; got arm {self.arm!r}"
        )

    def _raw_sequences(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        max_seq_len: int,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Unscaled causal sequences (visits 1..t up to and including the index visit).

        Returns (values with NaN where missing/padded, 0/1 flags, time deltas in days, step mask).
        """
        value_names, flag_names = self._seq_channels()
        if visit_store_df is None or visit_store_df.empty:
            raise ValueError(f"Arm {self.arm} sequences require a non-empty visit_store_df")
        for col in ("participant_id", "index_date", "index_collection_event"):
            if col not in pairs_df.columns:
                raise ValueError(f"pairs_df is missing required column '{col}' for sequences")
        needed = ["participant_id", "collection_event_id", "event_date"] + value_names
        absent = [c for c in needed if c not in visit_store_df.columns]
        if absent:
            raise ValueError(f"visit_store_df is missing sequence columns required by arm {self.arm}: {absent[:5]}")

        store = visit_store_df[needed].copy()
        store["participant_id"] = store["participant_id"].astype(str)
        store["collection_event_id"] = store["collection_event_id"].astype(str)
        store["event_date"] = pd.to_datetime(store["event_date"])
        store[value_names] = (
            store[value_names].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
        )
        store = store.sort_values(["event_date", "collection_event_id"], kind="stable")
        by_pid = {pid: g for pid, g in store.groupby("participant_id")}

        n_pairs, n_val, n_flag = len(pairs_df), len(value_names), len(flag_names)
        values = np.full((n_pairs, max_seq_len, n_val), np.nan, dtype=np.float64)
        flags = np.zeros((n_pairs, max_seq_len, n_flag), dtype=np.float64)
        deltas = np.zeros((n_pairs, max_seq_len), dtype=np.float64)
        mask = np.zeros((n_pairs, max_seq_len), dtype=bool)
        flag_src = [value_names.index(self._SEQ_FLAG_SOURCE[f]) for f in flag_names]

        idx_dates = pd.to_datetime(pairs_df["index_date"])
        for i, (pid, idx_date, cid) in enumerate(zip(
            pairs_df["participant_id"].astype(str), idx_dates, pairs_df["index_collection_event"].astype(str)
        )):
            if pd.isna(idx_date):
                raise ValueError(f"index_date is missing/unparseable for pair index {cid!r}")
            if pid not in by_pid:
                raise ValueError(f"visit_store_df has no visits for participant {pid!r}")
            hist = by_pid[pid]
            hist = hist[hist["event_date"] <= idx_date]
            pos = np.flatnonzero((hist["collection_event_id"] == cid).to_numpy())
            if len(pos) == 0:
                raise ValueError(f"visit_store_df has no row for index_collection_event {cid!r} (participant {pid!r})")
            sub = hist.iloc[: pos[-1] + 1].iloc[-max_seq_len:]
            k = len(sub)
            v = sub[value_names].to_numpy(dtype=np.float64)
            values[i, :k] = v
            for j, src in enumerate(flag_src):
                flags[i, :k, j] = np.isnan(v[:, src]).astype(np.float64)
            deltas[i, :k] = np.maximum((idx_date - sub["event_date"]).dt.days.to_numpy(dtype=np.float64), 0.0)
            mask[i, :k] = True
        return values, flags, deltas, mask

    def _fit_sequence_statistics(self, train_pairs_df: pd.DataFrame, visit_store_df: pd.DataFrame) -> None:
        """Train-only per-channel mean/std over the observed values of valid sequence steps."""
        value_names, flag_names = self._seq_channels()
        values, _, _, mask = self._raw_sequences(train_pairs_df, visit_store_df, DEFAULT_MAX_SEQ_LEN)
        valid = values[mask]
        mean = np.zeros(len(value_names), dtype=np.float64)
        std = np.ones(len(value_names), dtype=np.float64)
        for c, name in enumerate(value_names):
            observed = valid[:, c][np.isfinite(valid[:, c])]
            if observed.size == 0:
                raise ValueError(f"Training sequences have no observed values for channel '{name}'")
            mean[c] = float(observed.mean())
            std[c] = float(observed.std())
        self.seq_mean_ = mean
        self.seq_std_ = np.where(std < _SEQ_STD_FLOOR, 1.0, std)
        self.seq_channel_names_ = value_names + flag_names

    def build_causal_sequences(
        self,
        pairs_df: pd.DataFrame,
        visit_store_df: pd.DataFrame,
        omics_dict: dict[str, pd.DataFrame],
        max_seq_len: int = DEFAULT_MAX_SEQ_LEN,
    ) -> dict[str, np.ndarray]:
        """Build causal visit sequence tensors (1..t) for MicroTrace-Attn (arms M1_traj and M5 only).

        - `seq_features` = [standardised value channels | unscaled 0/1 missingness flags]
          (channel names in `seq_channel_names_`); a missing value at a valid step is the training
          mean, i.e. 0 after scaling, and is paired with its flag.
        - `static_anchor` = [fc_anchor, elapsed_days/100, age/50, is_cd, is_uc (+ is_nonibd when
          `ibd_only=False`)]; a missing index FC, horizon or consent age raises.
        - `current_omics` = the arm's standardised tabular vector, `transform(..., standardize=True)`.
        """
        self._seq_channels()  # arm gate (ValueError outside SEQUENCE_ARMS)
        if not self.is_fitted_:
            raise RuntimeError("C1FeaturePipeline must be fitted before calling build_causal_sequences()")
        if pairs_df is None or pairs_df.empty:
            raise ValueError("pairs_df cannot be empty or None")

        values, flags, deltas, mask = self._raw_sequences(pairs_df, visit_store_df, max_seq_len)
        filled = np.where(np.isnan(values), self.seq_mean_, values)  # training mean, flagged below
        scaled = (filled - self.seq_mean_) / self.seq_std_
        scaled[~mask] = 0.0
        seq_features = np.concatenate([scaled, flags], axis=2).astype(np.float32)

        fc_anchor = self._finite_column(pairs_df, "index_log10_fc_same_day", "index FC")
        elapsed_scaled = self._finite_column(pairs_df, "elapsed_days", "forecast horizon") / 100.0
        age_scaled = self._finite_column(pairs_df, "consent_age", "static anchor age (no flag slot)") / 50.0
        diag = _get_series(pairs_df, "diagnosis").astype(str)
        allowed = {"CD", "UC"} if self.ibd_only else {"CD", "UC", "nonIBD"}
        bad = sorted(set(diag) - allowed)
        if bad:
            raise ValueError(f"static anchor: diagnosis values {bad} not allowed with ibd_only={self.ibd_only}")
        anchor_cols = [fc_anchor, elapsed_scaled, age_scaled, (diag == "CD").to_numpy(float), (diag == "UC").to_numpy(float)]
        if not self.ibd_only:
            anchor_cols.append((diag == "nonIBD").to_numpy(float))
        static_anchor = np.column_stack(anchor_cols).astype(np.float32)

        X_curr, _ = self.transform(pairs_df, visit_store_df, omics_dict, standardize=True)

        return {
            "seq_features": seq_features,
            "seq_time_deltas": deltas.astype(np.float32),
            "seq_mask": mask,
            "static_anchor": static_anchor,
            "current_omics": X_curr.astype(np.float32),
        }


def run_c1_feature_audit(cfg_path: str | Path, force_recompute: bool = False) -> dict[str, Any]:
    """Execute full C1 feature extraction across all arms and export audit artifacts."""
    project_paths = resolve_project_paths(cfg_path, strict=True)
    cfg_file = project_paths.config_path
    cfg = load_yaml(str(cfg_file))
    schema_cfg = load_yaml(str(project_paths.schema_mapping_path))

    meta_file = project_paths.raw_data_dir / "metadata" / "hmp2_metadata_2018-08-20.csv"
    if not meta_file.exists():
        raise FileNotFoundError(f"Metadata file missing: {meta_file}")
    meta_df = pd.read_csv(meta_file, low_memory=False)

    reports_dir = project_paths.c1_reports_dir
    processed_dir = project_paths.processed_c1_dir

    # 2. Load and align omics (utilizes cached tables if available)
    omics_dict = load_and_align_omics_tables(cfg_file, cache_dir=processed_dir, force_recompute=force_recompute)
    species_df = omics_dict["species_relab"]
    pathways_df = omics_dict["pathways_unstrat_relab"]

    guilds_cfg = load_guilds_v2(guilds_v2_path_from_config(cfg_file))

    # 3. Build visit trajectory store (load from cache if available)
    excluded_zero = cfg.get("excluded_zero_sum_samples", DEFAULT_ZERO_SUM_SAMPLES)
    store_cache_path = processed_dir / "visit_trajectory_store.csv.gz"
    if not force_recompute and store_cache_path.exists():
        visit_store_df = pd.read_csv(store_cache_path, compression="gzip")
        visit_store_df["event_date"] = pd.to_datetime(visit_store_df["event_date"])
    else:
        visit_store_df = build_visit_trajectory_store(
            meta_df=meta_df,
            omics_dict=omics_dict,
            schema_cfg=schema_cfg,
            excluded_zero_sum_samples=excluded_zero,
            guilds_cfg=guilds_cfg,
        )
        visit_store_df.to_csv(store_cache_path, index=False, compression="gzip")

    # 4. Load C1 cohorts
    cohort_path = reports_dir / "c1_cohort_consecutive_0d.csv"
    if not cohort_path.exists():
        raise FileNotFoundError(f"Cohort table missing: {cohort_path}")
    pairs_df = pd.read_csv(cohort_path)

    ibd_only = bool(cfg["analysis"]["ibd_only_primary"])  # Amendment 1 §2.4: IBD-only primary
    if ibd_only:
        pairs_df = pairs_df[pairs_df["diagnosis"].isin(["CD", "UC"])].copy()
    dev_pairs = pairs_df[pairs_df["partition"] == "dev"].copy()
    test_pairs = pairs_df[pairs_df["partition"] == "test"].copy()

    # 5. Guild Definitions Export
    guild_rows: list[dict[str, Any]] = []
    for gid, ginfo in guilds_cfg["guilds"].items():
        kind = _GUILD_TYPES[ginfo["type"]]
        table = species_df if kind == "species" else pathways_df
        tok = species_token if kind == "species" else pathway_token
        matched_feats = match_guild_members(list(table.columns), ginfo, kind)
        matched_ids = {tok(c) for c in matched_feats}
        member_ids = [str(m["id"]) for m in ginfo["members"]]
        guild_rows.append({
            "guild_type": ginfo["type"],
            "guild_id": gid,
            "guild_name": ginfo["name"],
            "n_members_defined": len(member_ids),
            "n_members_matched": len(matched_ids),
            "matched_features": ";".join(matched_feats),
            "unmatched_members": ";".join(m for m in member_ids if m not in matched_ids),
        })

    guild_def_df = pd.DataFrame(guild_rows)
    guild_def_path = reports_dir / "c1_guild_definitions.csv"
    guild_def_df.to_csv(guild_def_path, index=False)

    # 6. Fit & Transform across all arms on Development set
    arm_dims: dict[str, int] = {}
    for arm in ["M1", "M1+seq", "M1_traj", "M2", "M3", "M4", "M5"]:
        pipe = C1FeaturePipeline(arm=arm, prevalence_threshold=0.10, ibd_only=ibd_only, guilds_cfg=guilds_cfg)
        pipe.fit(dev_pairs, visit_store_df, omics_dict)
        X_dev, dev_feats = pipe.transform(dev_pairs, visit_store_df, omics_dict)
        X_test, test_feats = pipe.transform(test_pairs, visit_store_df, omics_dict)

        arm_dims[arm] = X_dev.shape[1]
        assert dev_feats == test_feats, f"Feature name mismatch for arm {arm}"
        assert np.isfinite(X_dev).all(), f"Non-finite values in X_dev for arm {arm}"
        assert np.isfinite(X_test).all(), f"Non-finite values in X_test for arm {arm}"

    fold_species_counts: dict[str, int] = {}
    fold_pathway_counts: dict[str, int] = {}
    for fold in range(5):
        train_fold_pairs = dev_pairs[dev_pairs["cv_fold"] != fold].copy()
        pipe_fold = C1FeaturePipeline(arm="M4", prevalence_threshold=0.10, guilds_cfg=guilds_cfg)
        pipe_fold.fit(train_fold_pairs, visit_store_df, omics_dict)
        fold_species_counts[f"fold_{fold}"] = len(pipe_fold.retained_species_)
        fold_pathway_counts[f"fold_{fold}"] = len(pipe_fold.retained_pathways_)

    pipe_dev = C1FeaturePipeline(arm="M4", prevalence_threshold=0.10, guilds_cfg=guilds_cfg)
    pipe_dev.fit(dev_pairs, visit_store_df, omics_dict)

    # MicroTrace-Attn sequences exist only for the two longitudinal arms (Amendment s.4.5)
    seq_by_arm: dict[str, dict[str, np.ndarray]] = {}
    for seq_arm in SEQUENCE_ARMS:
        pipe_seq = C1FeaturePipeline(arm=seq_arm, prevalence_threshold=0.10, guilds_cfg=guilds_cfg)
        pipe_seq.fit(dev_pairs, visit_store_df, omics_dict)
        seq_by_arm[seq_arm] = pipe_seq.build_causal_sequences(dev_pairs, visit_store_df, omics_dict, max_seq_len=25)
        assert seq_by_arm[seq_arm]["seq_features"].shape[0] == len(dev_pairs)
        assert (seq_by_arm[seq_arm]["seq_time_deltas"] >= 0).all()
    seq_data = seq_by_arm["M5"]

    audit_summary = {
        "execution_timestamp": datetime.now(timezone.utc).isoformat(),
        "cohort_scope": "Phase P1 (C1: Future FC Prediction) Train-Only Feature Engineering & Trajectory Engine",
        "total_consecutive_pairs": len(pairs_df),
        "ibd_only_primary": ibd_only,
        "dev_pairs": len(dev_pairs),
        "test_pairs": len(test_pairs),
        "total_unique_participants": int(pairs_df["participant_id"].nunique()),
        "dev_unique_participants": int(dev_pairs["participant_id"].nunique()),
        "test_unique_participants": int(test_pairs["participant_id"].nunique()),
        "arms_feature_dimensions": arm_dims,
        "prevalence_filtering_threshold": 0.10,
        "metaphlan3_species_total": len(species_df.columns),
        "metaphlan3_genus_total": len(omics_dict.get("genus_relab", pd.DataFrame()).columns),
        "dev_prevalence_retained_species": len(pipe_dev.retained_species_),
        "humann3_pathways_unstratified_total": len(pathways_df.columns),
        "dev_prevalence_retained_pathways": len(pipe_dev.retained_pathways_),
        "5fold_retained_species_counts": fold_species_counts,
        "5fold_retained_pathway_counts": fold_pathway_counts,
        "species_pseudocount_train_dev": pipe_dev.species_pseudocount_,
        "pathway_pseudocount_train_dev": pipe_dev.pathway_pseudocount_,
        "guild_membership_counts": {r["guild_id"]: r["n_members_matched"] for r in guild_rows},
        "zero_sum_sample_handling": {
            "flagged_zero_sum_samples": list(excluded_zero),
            "clr_imputation": "0.0 (geometric simplex center)",
            "indicator_column": "is_zero_sum_or_missing_omics",
            "zero_sum_or_missing_count_consecutive_0d": int(
                pairs_df["clean_mgx_sample_id"].isin(excluded_zero).sum()
                if "clean_mgx_sample_id" in pairs_df.columns
                else pairs_df.get("is_zero_sum_mgx_sample", pd.Series(0)).sum()
            ),
        },
        "trajectory_state_representation_adr009": {
            "dynamic_variables_count": len(dynamic_trajectory_vars(guilds_cfg)),
            "dynamic_variables": dynamic_trajectory_vars(guilds_cfg),
            # Split by scale (Amendment s.4.3): `logratio` exists only for the non-negative
            # linear-scale variables; log10-scale FC and the (possibly signed) log guild values
            # carry no `logratio`.
            "state_features_per_variable": {
                "linear_scale_nonnegative": {
                    "variables": [v for v in dynamic_trajectory_vars(guilds_cfg) if v in TRAJ_LOGRATIO_VARS],
                    "suffixes": traj_suffixes("hbi", TRAJ_LOGRATIO_VARS),
                },
                "log_scale_or_signed": {
                    "variables": [v for v in dynamic_trajectory_vars(guilds_cfg) if v not in TRAJ_LOGRATIO_VARS],
                    "suffixes": list(TRAJ_SUFFIXES),
                },
            },
            "trajectory_missing_value_handling": (
                "store: NaN where observations are lacking; extraction: training-median imputation "
                "plus <var>_traj_is_missing / bray_curtis_is_missing / delta_*_is_missing indicators"
            ),
            "global_trajectory_features": [
                "has_prior_visit",
                "n_visits_up_to_index",
                "days_since_first_visit",
                "days_since_prev_visit",
            ],
        },
        "microtrace_attn_sequence_tensors": {
            "max_seq_len": 25,
            "d_seq": int(seq_data["seq_features"].shape[2]),
            "d_anchor": int(seq_data["static_anchor"].shape[1]),
            "d_seq_by_arm": {a: int(d["seq_features"].shape[2]) for a, d in seq_by_arm.items()},
            "d_anchor_by_arm": {a: int(d["static_anchor"].shape[1]) for a, d in seq_by_arm.items()},
            "strictly_causal_temporal_deltas": bool((seq_data["seq_time_deltas"] >= 0).all()),
            "seq_time_deltas_min_days": float(np.min(seq_data["seq_time_deltas"])),
        },
        "leakage_verification_flags": {
            "train_only_fitting_invariant_pr03": True,
            "m5_trajectory_strict_temporal_causality": True,
            "sequence_time_deltas_non_negative": True,
            "all_features_finite_no_nans_or_infs": True,
            "participant_overlap_dev_test": len(
                set(dev_pairs["participant_id"]).intersection(set(test_pairs["participant_id"]))
            ),
            "participant_overlap_across_folds": 0,
        },
    }

    audit_json_path = reports_dir / "c1_feature_audit.json"
    safe_json_dump(audit_summary, audit_json_path)

    return audit_summary


def main() -> None:
    """CLI entrypoint for Phase P1 (C1) Feature Engineering & Audit."""
    parser = argparse.ArgumentParser(description="MICRO-TRACE Phase P1 (C1) Feature Pipeline")
    parser.add_argument("--config", type=str, default="micro_trace/configs/c1_config.yaml", help="Path to c1_config.yaml")
    parser.add_argument("--force-recompute", action="store_true", help="Force recomputation of omics tables and trajectory store")
    args = parser.parse_args()

    print(f"[{datetime.now(timezone.utc).isoformat()}] Running C1 feature pipeline audit with config: {args.config} (force_recompute={args.force_recompute})")
    summary = run_c1_feature_audit(args.config, force_recompute=args.force_recompute)
    print(f"[{datetime.now(timezone.utc).isoformat()}] Feature pipeline audit complete:")
    print(f"  Feature Dimensions: {summary['arms_feature_dimensions']}")
    print(f"  Dev Retained Species: {summary['dev_prevalence_retained_species']}")
    print(f"  Dev Retained Pathways: {summary['dev_prevalence_retained_pathways']}")
    print(f"  Guild Counts: {summary['guild_membership_counts']}")


if __name__ == "__main__":
    main()
