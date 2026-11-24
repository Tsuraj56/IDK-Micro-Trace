from __future__ import annotations

import pandas as pd
import pytest

from micro_trace.loading import resolve_project_paths
from micro_trace.reporting import build_paper_tables as b


def test_fill_block_replaces_only_its_block_and_is_idempotent():
    text = "a\n<!-- BEGIN TABLE 1 -->\nold\n<!-- END TABLE 1 -->\nb"
    once = b.fill_block(text, 1, "| x |")
    assert once == "a\n<!-- BEGIN TABLE 1 -->\n| x |\n<!-- END TABLE 1 -->\nb"
    assert b.fill_block(once, 1, "| x |") == once
    with pytest.raises(ValueError):
        b.fill_block(text, 2, "| x |")


def test_md_table_refuses_empty_cells_and_pick_refuses_ambiguity():
    with pytest.raises(ValueError):
        b.md_table(pd.DataFrame({"a": [1.0, None]}))
    df = pd.DataFrame({"k": ["x", "x"], "v": [1, 2]})
    with pytest.raises(ValueError):
        b.pick(df, k="x")
    assert b.pick(df, v=2)["k"] == "x"


def test_committed_manuscript_tables_match_the_sources(tmp_path):
    root = resolve_project_paths(None, strict=True).repo_root
    ms = tmp_path / "manuscript.md"
    src = (root / "docs/manuscript/manuscript.md").read_text(encoding="utf-8")
    ms.write_text(src, encoding="utf-8", newline="\n")
    (tmp_path / "tables").mkdir()
    b.build(root, ms, tmp_path / "tables")
    assert ms.read_text(encoding="utf-8") == src
    for name in ("tableS3.md", "tableS4.md"):
        assert (tmp_path / "tables" / name).read_text(encoding="utf-8") == (root / "docs/manuscript/tables" / name).read_text(encoding="utf-8")
