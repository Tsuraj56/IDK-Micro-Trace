"""Supplementary Table S2: treatments, covariate missingness and microbiome summary (IBD development pairs only).

Writes `reports/c1/dev_descriptives.json`, `docs/manuscript/tables/tableS2.{csv,md}` (Phase 7 revision, ledger I-051).
No test-partition row is used: pairs come from `load_dev_pairs`. Run: python -m micro_trace.reporting.dev_descriptives
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from micro_trace.loading import resolve_project_paths, safe_json_dump
from micro_trace.reporting.build_manuscript_assets import DEFAULT_OUT, DEFAULT_REPORTS, Inputs, Table, _section, num, write_table

REL = "c1/dev_descriptives.json"
TREATMENTS = ("antibiotics", "immunosuppressants")
MISSING = ("hbi", "sccai", "Bowel frequency during the day", "Abdominal pain", "General wellbeing", "consent_age",
           "age_at_diagnosis", "sex_male", "site_name", "antibiotics", "immunosuppressants", "log_read_depth")
TOP_N = 10


def compute(pairs: pd.DataFrame, species: pd.DataFrame) -> dict[str, Any]:
    out: dict[str, Any] = {"n_pairs": int(len(pairs)), "treatments": {}, "missing": {}, "microbiome": {}}
    groups = {"all": pairs} | {d: g for d, g in pairs.groupby("diagnosis")}
    for name, g in groups.items():
        out["treatments"][name] = {"n_pairs": int(len(g))} | {t: int((g[t] == 1).sum()) for t in TREATMENTS}
        out["missing"][name] = {"n_pairs": int(len(g))} | {c: int(g[c].isna().sum()) for c in MISSING}
    ids = pairs["index_mgx_sample_id"].astype(str)
    prof = species.loc[ids]
    valid = (prof.sum(axis=1) > 0).to_numpy()
    prof = prof[valid]
    rel = prof.div(prof.sum(axis=1), axis=0).to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        shannon = -np.nansum(np.where(rel > 0, rel * np.log(rel), 0.0), axis=1)
    rich = (rel > 0).sum(axis=1)
    mean = pd.Series(rel.mean(axis=0), index=[c.split("|s__")[-1] for c in prof.columns]).sort_values(ascending=False)
    prev = pd.Series((rel > 0).mean(axis=0), index=[c.split("|s__")[-1] for c in prof.columns])
    q = lambda v: [float(x) for x in np.percentile(v, [25, 50, 75])]  # noqa: E731
    out["microbiome"] = {"index_visits": int(len(ids)), "with_valid_species_profile": int(valid.sum()),
                         "shannon_q25_q50_q75": q(shannon), "species_richness_q25_q50_q75": q(rich),
                         "top_species": [{"species": s, "mean_relative_abundance": float(mean[s]), "prevalence": float(prev[s])}
                                         for s in mean.index[:TOP_N]]}
    return out


def build_table(inp: Inputs) -> Table:
    d = inp.json(REL)

    def treatments():
        return [{"group": k, "pairs": v["n_pairs"]} | {t: f"{v[t]} ({100 * v[t] / v['n_pairs']:.1f}%)" for t in TREATMENTS}
                for k, v in d["treatments"].items()], ["Status recorded at the index visit."]

    def missing():
        return [{"variable": c} | {f"{k} (n={v['n_pairs']})": v[c] for k, v in d["missing"].items()} for c in MISSING], \
            ["Number of pairs with the variable missing at the index visit. HBI is a CD index and SCCAI a UC index."]

    def micro():
        m = d["microbiome"]
        rows = [{"measure": "Shannon diversity (natural log)", "q25": num(m["shannon_q25_q50_q75"][0], 2), "median": num(m["shannon_q25_q50_q75"][1], 2), "q75": num(m["shannon_q25_q50_q75"][2], 2)},
                {"measure": "species richness", "q25": num(m["species_richness_q25_q50_q75"][0], 0), "median": num(m["species_richness_q25_q50_q75"][1], 0), "q75": num(m["species_richness_q25_q50_q75"][2], 0)}]
        return rows, [f"{m['with_valid_species_profile']} of {m['index_visits']} index visits have a non-empty species profile."]

    def top():
        return [{"species": s["species"], "mean relative abundance": num(s["mean_relative_abundance"]), "prevalence": num(s["prevalence"], 3)}
                for s in d["microbiome"]["top_species"]], ["Ten species with the highest mean relative abundance."]

    return Table("tableS2", "Supplementary Table S2. Treatments, missing data and microbiome summary (IBD development pairs)", [
        _section(inp, "Treatments", treatments), _section(inp, "Missing data", missing),
        _section(inp, "Microbiome diversity", micro), _section(inp, "Most abundant species", top)],
        ["IBD development index visits only; the test partition is not used."])


def main() -> None:
    from micro_trace.c1.run_c1_v2 import load_dev_pairs
    paths = resolve_project_paths(None, strict=True)
    species = pd.read_csv(paths.processed_c1_dir / "species_relab.csv.gz", index_col=0)
    safe_json_dump(compute(load_dev_pairs(population="ibd"), species), DEFAULT_REPORTS / REL, indent=2)
    print([str(p) for p in write_table(build_table(Inputs(DEFAULT_REPORTS)), Path(DEFAULT_OUT) / "tables")])


if __name__ == "__main__":
    main()
