"""T-4.0: frozen bacterial / non-bacterial pathway labels (Amendment 1 P-2)."""
from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest

from micro_trace.c2 import pathway_labels as pl

# Synthetic tree: 1 root; 2 Bacteria; 2157 Archaea; 2759 Eukaryota; 10 child of 2; 11 child of 10;
# 20 child of 2759; 30 child of 1 (none of the three domains).
NODES = {1: 1, 2: 1, 2157: 1, 2759: 1, 10: 2, 11: 10, 20: 2759, 30: 1}
MERGED = {99: 11}


def _row(pid, hierarchy, taxrange, name="n"):
    return {"id": pid, "name": name, "hierarchy": hierarchy, "taxrange": taxrange}


def test_lineage_membership_descendants():
    assert pl.is_descendant(11, 2, NODES)
    assert pl.is_descendant(2, 2, NODES)
    assert not pl.is_descendant(20, 2, NODES)
    assert pl.is_descendant(20, 2759, NODES)
    assert not pl.is_descendant(30, 2, NODES)


def test_parse_taxrange():
    assert pl.parse_taxrange("|TAX-2|,|TAX-1239|") == [2, 1239]
    assert pl.parse_taxrange("") == []
    assert pl.parse_taxrange(None) == []


def test_parse_taxrange_rejects_unknown_frame():
    with pytest.raises(ValueError):
        pl.parse_taxrange("|Bacteria|")


def test_pathway_id_parsing_exact():
    assert pl.pathway_id("PWY-7392: taxadiene biosynthesis (engineered)") == "PWY-7392"
    assert pl.pathway_id("CALVIN-PWY: Calvin-Benson: cycle") == "CALVIN-PWY"
    assert pl.pathway_id("  PWY-1 : x") == "PWY-1"


def test_label_bacteria_only():
    r = pl.label_pathway("A", _row("A", "|Pathways|", "|TAX-11|"), NODES, MERGED)
    assert r["label"] == "bacterial" and r["has_bacteria"] and not r["has_eukaryota"]


def test_label_eukaryota_only():
    r = pl.label_pathway("A", _row("A", "|Pathways|", "|TAX-20|"), NODES, MERGED)
    assert r["label"] == "non_bacterial_or_engineered"
    assert r["has_eukaryota"] and not r["has_bacteria"]


def test_label_bacteria_but_engineered_class():
    r = pl.label_pathway(
        "A", _row("A", "|Pathways|,|Engineered-Pathways|", "|TAX-2|,|TAX-2759|"), NODES, MERGED
    )
    assert r["engineered"] and r["has_bacteria"]
    assert r["label"] == "non_bacterial_or_engineered"


def test_label_missing_or_empty_range():
    assert pl.label_pathway("A", None, NODES, MERGED)["label"] == "range_unavailable"
    r = pl.label_pathway("A", _row("A", "|Pathways|", ""), NODES, MERGED)
    assert r["label"] == "range_unavailable"


def test_merged_taxid_resolved_and_unresolved_recorded():
    r = pl.label_pathway("A", _row("A", "|P|", "|TAX-99|"), NODES, MERGED)
    assert r["has_bacteria"] and r["unresolved_taxa"] == ""
    r = pl.label_pathway("A", _row("A", "|P|", "|TAX-2759|,|TAX-777|"), NODES, MERGED)
    assert r["unresolved_taxa"] == "777" and r["has_eukaryota"] and not r["has_bacteria"]
    assert r["n_range_taxa"] == 2


def test_label_bacteria_but_engineered_name():
    row = _row("A", "|Pathways|", "|TAX-2|", name="taxadiene biosynthesis (Engineered)")
    r = pl.label_pathway("A", row, NODES, MERGED)
    assert r["engineered"] and r["has_bacteria"]
    assert r["label"] == "non_bacterial_or_engineered"
    row = _row("A", "|Pathways|", "|TAX-2|", name="L-ascorbate biosynthesis VIII (engineered pathway)")
    assert pl.label_pathway("A", row, NODES, MERGED)["engineered"]
    r = pl.label_pathway("A", _row("A", "|Pathways|", "|TAX-2|", name="plain"), NODES, MERGED)
    assert r["label"] == "bacterial"


def test_engineered_frames_case_insensitive():
    assert pl.engineered_frames("|A|,|ENGINEERED-x|,|y|") == ["ENGINEERED-x"]
    assert pl.engineered_frames("|A|") == []


def test_read_pathway_ids_from_gz(tmp_path: Path):
    p = tmp_path / "p.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("Feature\\Sample\ts1\nUNMAPPED\t1\nUNINTEGRATED\t1\nUNINTEGRATED|g__X.s__Y\t1\n")
        fh.write("PWY-1: a b\t1\nPWY-1|g__X.s__Y\t1\nAAA-PWY: z\t1\n")
    assert pl.read_pathway_ids(p) == ["AAA-PWY", "PWY-1"]


def test_missing_input_raises(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        pl.read_pathway_ids(tmp_path / "nope.tsv.gz")
    with pytest.raises(FileNotFoundError):
        pl.load_nodes(tmp_path / "nodes.dmp")


@pytest.mark.requires_raw_data
def test_generated_csv_shape():
    p = pl.OUTPUT_CSV
    assert p.exists(), "run python -m micro_trace.c2.pathway_labels first"
    df = pd.read_csv(p, keep_default_na=False)
    assert len(df) == 476
    assert df["pathway_id"].is_unique
    assert list(df["pathway_id"]) == sorted(df["pathway_id"])
    assert set(df["label"]) <= {"bacterial", "non_bacterial_or_engineered", "range_unavailable"}
    assert list(df.columns) == [
        "pathway_id", "label", "has_bacteria", "has_archaea", "has_eukaryota",
        "engineered", "n_range_taxa", "unresolved_taxa", "metacyc_name",
    ]
