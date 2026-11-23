"""Configuration and safe data loading utilities."""
import os
import gzip
import json
import math
from dataclasses import dataclass
from datetime import date, datetime
from pathlib import Path
from typing import Any

import numpy as np
import yaml
import pandas as pd

# <repo root>/micro_trace/src/micro_trace/loading/__init__.py -> parents[4] is the repo root.
# Derived from the package location, never from the current working directory.
REPO_ROOT: Path = Path(__file__).resolve().parents[4]
DEFAULT_C1_CONFIG: Path = REPO_ROOT / "micro_trace" / "configs" / "c1_config.yaml"


def resolve_repo_path(path: str | Path, strict: bool = True) -> Path:
    """Resolve `path` against the repository root (absolute paths are kept as given).

    With strict=True a missing path raises FileNotFoundError naming it. There are no
    candidate lists and no current-working-directory lookup.
    """
    if path is None or str(path) == "":
        raise ValueError("Empty path passed to resolve_repo_path")
    p = Path(path)
    resolved = (p if p.is_absolute() else REPO_ROOT / p).resolve()
    if strict and not resolved.exists():
        raise FileNotFoundError(f"Required path does not exist: {resolved} (configured as {path!s})")
    return resolved


def to_json_safe(obj: Any) -> Any:
    """Recursively convert `obj` to strictly JSON-serialisable Python values.

    - dict keys -> str; bool / np.bool_ are matched BEFORE the int checks (True stays true).
    - np.integer -> int; float / np.floating -> float, non-finite (nan, +/-inf) -> None.
    - np.ndarray / tuple / list / set-free sequences -> list; datetime / pd.Timestamp -> ISO string.
    - Path -> str. None, str pass through. Anything else raises TypeError (no silent str()).
    """
    if obj is None or isinstance(obj, str):
        return obj
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        value = float(obj)
        return value if math.isfinite(value) else None
    if obj is pd.NaT:
        return None
    if isinstance(obj, (pd.Timestamp, datetime, date)):
        return obj.isoformat()
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): to_json_safe(v) for k, v in obj.items()}
    if isinstance(obj, np.ndarray):
        return [to_json_safe(v) for v in obj.tolist()]
    if isinstance(obj, (list, tuple)):
        return [to_json_safe(v) for v in obj]
    raise TypeError(f"Object of type {type(obj).__name__} is not JSON serialisable by to_json_safe")


def safe_json_dumps(obj: Any, **kwargs: Any) -> str:
    """Strict JSON string: to_json_safe + allow_nan=False. Defaults indent=2, sort_keys=True."""
    options: dict[str, Any] = {"indent": 2, "sort_keys": True}
    options.update(kwargs)
    options["allow_nan"] = False
    return json.dumps(to_json_safe(obj), **options)


def safe_json_dump(obj: Any, path: str | Path, **kwargs: Any) -> None:
    """Write `obj` to `path` as strict JSON (UTF-8), see safe_json_dumps for options."""
    Path(path).write_text(safe_json_dumps(obj, **kwargs), encoding="utf-8")


@dataclass(frozen=True)
class ProjectPaths:
    repo_root: Path
    config_path: Path
    schema_mapping_path: Path
    raw_data_dir: Path
    processed_c1_dir: Path
    c1_reports_dir: Path
    data_quality_dir: Path


_REQUIRED_PATH_KEYS = ("raw_data_dir", "processed_c1_dir", "c1_reports_dir", "schema_mapping_path")


def resolve_project_paths(cfg_path: str | Path | None = None, strict: bool = True) -> ProjectPaths:
    """Resolve every project path named in c1_config.yaml relative to the repository root.

    - cfg_path=None -> <repo_root>/micro_trace/configs/c1_config.yaml; relative cfg_path is
      taken relative to the repo root.
    - All four `paths:` keys (raw_data_dir, processed_c1_dir, c1_reports_dir,
      schema_mapping_path) are required; a missing key raises KeyError.
    - strict=True: config, schema, raw-data dir, processed dir and reports dir must already
      exist, else FileNotFoundError naming the path (output dirs are NOT created here).
    - data_quality_dir is derived as <c1_reports_dir parent>/data_quality and is never
      validated here; the writer that uses it creates it.
    """
    config_path = DEFAULT_C1_CONFIG if cfg_path is None else resolve_repo_path(cfg_path, strict=False)
    if strict and not config_path.is_file():
        raise FileNotFoundError(f"Config file not found: {config_path}")
    cfg = load_yaml(str(config_path))
    paths_cfg = cfg.get("paths")
    if not isinstance(paths_cfg, dict):
        raise ValueError(f"{config_path}: missing mapping at 'paths'")
    missing = [k for k in _REQUIRED_PATH_KEYS if not paths_cfg.get(k)]
    if missing:
        raise KeyError(f"{config_path}: missing required paths keys {missing}")
    reports = resolve_repo_path(paths_cfg["c1_reports_dir"], strict=strict)
    return ProjectPaths(
        repo_root=REPO_ROOT,
        config_path=config_path,
        schema_mapping_path=resolve_repo_path(paths_cfg["schema_mapping_path"], strict=strict),
        raw_data_dir=resolve_repo_path(paths_cfg["raw_data_dir"], strict=strict),
        processed_c1_dir=resolve_repo_path(paths_cfg["processed_c1_dir"], strict=strict),
        c1_reports_dir=reports,
        data_quality_dir=reports.parent / "data_quality",
    )

def load_yaml(path: str) -> dict:
    if not os.path.exists(path):
        raise FileNotFoundError(f"YAML configuration file not found: {path}")
    with open(path, "r", encoding="utf-8") as f:
        data = yaml.safe_load(f)
    if not isinstance(data, dict):
        raise ValueError(f"Invalid YAML structure in {path}: expected mapping.")
    return data

def load_metadata(raw_dir: str, schema_cfg: dict) -> pd.DataFrame:
    rel_path = schema_cfg.get("metadata_table")
    if not rel_path:
        raise ValueError("Missing 'metadata_table' in schema_mapping configuration.")
    fp = os.path.join(raw_dir, rel_path)
    if not os.path.exists(fp):
        raise FileNotFoundError(f"Metadata table not found at {fp}")
    df = pd.read_csv(fp, low_memory=False)
    if df.empty:
        raise ValueError(f"Metadata table at {fp} is empty (0 rows).")
    return df

def read_omics_header_and_stats(fp: str, suffix_strip: str = "", max_rows: int = 5000) -> dict:
    """Read header sample IDs and compute prevalence/zero stats on up to max_rows features."""
    if not os.path.exists(fp):
        return {"exists": False, "sample_ids": [], "raw_sample_cols": [], "n_features": 0}
    op = gzip.open if fp.endswith(".gz") else open
    sample_cols_raw = []
    n_features = 0
    non_zero_counts = []
    col_sums = None
    unmapped_rows = 0
    stratified_rows = 0
    unstratified_rows = 0
    tax_levels = {"k__": 0, "p__": 0, "c__": 0, "o__": 0, "f__": 0, "g__": 0, "s__": 0, "t__": 0}

    with op(fp, "rt", encoding="utf-8", errors="ignore") as f:
        header_line = f.readline()
        if not header_line:
            return {"exists": True, "sample_ids": [], "raw_sample_cols": [], "n_features": 0}
        cols = header_line.rstrip("\r\n").split("\t")
        # Exclude first column (feature ID) and trailing 'taxonomy' column if present
        has_trailing_tax = (cols[-1].lower() == "taxonomy")
        sample_cols_raw = cols[1:-1] if has_trailing_tax else cols[1:]
        n_samples = len(sample_cols_raw)
        col_sums = [0.0] * n_samples

        for line in f:
            n_features += 1
            parts = line.rstrip("\r\n").split("\t")
            feat_name = parts[0]
            if feat_name in ("UNKNOWN", "UNMAPPED", "UNINTEGRATED", "UNGROUPED") or feat_name.startswith(("UNMAPPED", "UNINTEGRATED", "UNGROUPED")):
                unmapped_rows += 1
            if "|" in feat_name:
                stratified_rows += 1
            else:
                unstratified_rows += 1
            # Check lowest taxonomic rank in MetaPhlAn strings
            if "k__" in feat_name:
                last_clade = feat_name.split("|")[-1]
                prefix = last_clade[:3]
                if prefix in tax_levels:
                    tax_levels[prefix] += 1

            if n_features <= max_rows and n_samples > 0:
                vals = parts[1:-1] if has_trailing_tax else parts[1:]
                nz = 0
                for idx, v in enumerate(vals):
                    try:
                        fv = float(v)
                        if fv > 0.0:
                            nz += 1
                            col_sums[idx] += fv
                    except ValueError:
                        pass
                non_zero_counts.append(nz / n_samples)

    clean_ids = []
    for c in sample_cols_raw:
        if suffix_strip and c.endswith(suffix_strip):
            clean_ids.append(c[:-len(suffix_strip)])
        else:
            clean_ids.append(c)

    import numpy as np
    prev_arr = np.array(non_zero_counts) if non_zero_counts else np.array([])
    sums_arr = np.array(col_sums) if col_sums else np.array([])
    return {
        "exists": True,
        "raw_sample_cols": sample_cols_raw,
        "sample_ids": clean_ids,
        "n_samples": len(clean_ids),
        "n_features": n_features,
        "n_features_sampled": len(non_zero_counts),
        "unmapped_or_ungrouped_rows": unmapped_rows,
        "stratified_rows": stratified_rows,
        "unstratified_rows": unstratified_rows,
        "tax_levels": tax_levels,
        "mean_prevalence": float(np.mean(prev_arr)) if prev_arr.size > 0 else 0.0,
        "median_prevalence": float(np.median(prev_arr)) if prev_arr.size > 0 else 0.0,
        "zero_fraction": float(1.0 - np.mean(prev_arr)) if prev_arr.size > 0 else 1.0,
        "prev_ge_1pct": int(np.sum(prev_arr >= 0.01)) if prev_arr.size > 0 else 0,
        "prev_ge_5pct": int(np.sum(prev_arr >= 0.05)) if prev_arr.size > 0 else 0,
        "prev_ge_10pct": int(np.sum(prev_arr >= 0.10)) if prev_arr.size > 0 else 0,
        "prev_ge_20pct": int(np.sum(prev_arr >= 0.20)) if prev_arr.size > 0 else 0,
        "col_sum_median": float(np.median(sums_arr)) if sums_arr.size > 0 else 0.0,
        "col_sum_min": float(np.min(sums_arr)) if sums_arr.size > 0 else 0.0,
        "col_sum_max": float(np.max(sums_arr)) if sums_arr.size > 0 else 0.0,
    }
