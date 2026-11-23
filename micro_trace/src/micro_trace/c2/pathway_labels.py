"""T-4.0: freeze bacterial / non-bacterial labels per HMP2 pathway (Amendment 1 §11.2 P-2).

The label depends only on the pathway ID (MetaCyc taxonomic range via gapseq's meta_pwy.tbl and
the NCBI taxonomy), never on HMP2 abundances or outcomes. Rule (frozen 2026-11-23):
  - ID absent from meta_pwy.tbl or empty taxrange -> "range_unavailable"
  - has_bacteria and not engineered -> "bacterial"; otherwise "non_bacterial_or_engineered"
  - engineered = a hierarchy class frame containing "Engineered" OR a MetaCyc name containing
    "(engineered" (both case-insensitive); name clause added 2026-11-23 before any C2 result
    (orchestrator decision), because no hierarchy frame contains "Engineered"
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import re
from pathlib import Path

BACTERIA, ARCHAEA, EUKARYOTA = 2, 2157, 2759

REPO_ROOT = Path(__file__).resolve().parents[4]
HMP2_PATHABUNDANCES = REPO_ROOT / "DataSet/hmp2/products/HMP2/MGX/2018-05-04/pathabundances_3.tsv.gz"
META_PWY = REPO_ROOT / "DataSet/metacyc_gapseq/meta_pwy.tbl"
TAXDIR = REPO_ROOT / "DataSet/ncbi_taxonomy"
OUTPUT_CSV = REPO_ROOT / "micro_trace/configs/pathway_taxonomic_labels.csv"

COLUMNS = [
    "pathway_id", "label", "has_bacteria", "has_archaea", "has_eukaryota",
    "engineered", "n_range_taxa", "unresolved_taxa", "metacyc_name",
]
_TAX_FRAME = re.compile(r"^\|TAX-(\d+)\|$")


def pathway_id(feature: str) -> str:
    return feature.split(":", 1)[0].strip()


def read_pathway_ids(path: Path) -> list[str]:
    """Sorted unique unstratified pathway IDs (no '|' rows, excluding UNMAPPED/UNINTEGRATED*)."""
    ids: set[str] = set()
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        next(fh)  # header
        for line in fh:
            feat = line.split("\t", 1)[0]
            if "|" in feat:
                continue
            pid = pathway_id(feat)
            if pid == "UNMAPPED" or pid.startswith("UNINTEGRATED"):
                continue
            ids.add(pid)
    return sorted(ids)


def parse_taxrange(taxrange: str | None) -> list[int]:
    if not taxrange:
        return []
    out = []
    for frame in taxrange.split(","):
        m = _TAX_FRAME.match(frame.strip())
        if m is None:
            raise ValueError(f"unrecognised taxrange frame: {frame!r}")
        out.append(int(m.group(1)))
    return out


def engineered_frames(hierarchy: str | None) -> list[str]:
    if not hierarchy:
        return []
    frames = [f.strip().strip("|") for f in hierarchy.split(",")]
    return [f for f in frames if "engineered" in f.lower()]


def name_is_engineered(name: str | None) -> bool:
    return bool(name) and "(engineered" in name.lower()


def _read_dmp(path: Path) -> list[list[str]]:
    if not path.exists():
        raise FileNotFoundError(path)
    with open(path, encoding="utf-8") as fh:
        return [[c.strip() for c in line.rstrip("\n").split("\t|")] for line in fh]


def load_nodes(path: Path) -> dict[int, int]:
    """tax_id -> parent tax_id from nodes.dmp."""
    return {int(r[0]): int(r[1]) for r in _read_dmp(path)}


def load_merged(path: Path) -> dict[int, int]:
    """old tax_id -> new tax_id from merged.dmp."""
    return {int(r[0]): int(r[1]) for r in _read_dmp(path)}


def is_descendant(taxid: int, ancestor: int, nodes: dict[int, int]) -> bool:
    cur = taxid
    for _ in range(len(nodes) + 1):
        if cur == ancestor:
            return True
        parent = nodes[cur]
        if parent == cur:
            return False
        cur = parent
    raise ValueError(f"cycle in taxonomy at {taxid}")


def label_pathway(pid: str, row: dict | None, nodes: dict[int, int], merged: dict[int, int]) -> dict:
    out = {
        "pathway_id": pid, "label": "range_unavailable", "has_bacteria": False,
        "has_archaea": False, "has_eukaryota": False, "engineered": False,
        "n_range_taxa": 0, "unresolved_taxa": "",
        "metacyc_name": "" if row is None else row["name"],
    }
    taxa = [] if row is None else parse_taxrange(row["taxrange"])
    if not taxa:
        return out
    resolved, unresolved = [], []
    for t in taxa:
        if t not in nodes and t in merged:
            t = merged[t]
        (resolved if t in nodes else unresolved).append(t)
    out["has_bacteria"] = any(is_descendant(t, BACTERIA, nodes) for t in resolved)
    out["has_archaea"] = any(is_descendant(t, ARCHAEA, nodes) for t in resolved)
    out["has_eukaryota"] = any(is_descendant(t, EUKARYOTA, nodes) for t in resolved)
    out["engineered"] = bool(engineered_frames(row["hierarchy"])) or name_is_engineered(row["name"])
    out["n_range_taxa"] = len(taxa)
    out["unresolved_taxa"] = ";".join(str(t) for t in unresolved)
    ok = out["has_bacteria"] and not out["engineered"]
    out["label"] = "bacterial" if ok else "non_bacterial_or_engineered"
    return out


def load_meta_pwy(path: Path) -> dict[str, dict]:
    if not path.exists():
        raise FileNotFoundError(path)
    with open(path, encoding="utf-8", newline="") as fh:
        return {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def build_labels() -> list[dict]:
    ids = read_pathway_ids(HMP2_PATHABUNDANCES)
    meta = load_meta_pwy(META_PWY)
    nodes = load_nodes(TAXDIR / "nodes.dmp")
    merged = load_merged(TAXDIR / "merged.dmp")
    return [label_pathway(p, meta.get(p), nodes, merged) for p in ids]


def write_csv(rows: list[dict], path: Path) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (str(v).lower() if isinstance(v, bool) else v) for k, v in r.items()})


def main() -> None:
    rows = build_labels()
    write_csv(rows, OUTPUT_CSV)
    digest = hashlib.sha256(OUTPUT_CSV.read_bytes()).hexdigest()
    print(f"wrote {OUTPUT_CSV} rows={len(rows)} sha256={digest}")


if __name__ == "__main__":
    main()
