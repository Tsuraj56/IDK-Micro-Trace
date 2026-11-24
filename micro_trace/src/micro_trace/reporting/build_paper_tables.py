"""Compact manuscript tables (1 to 5) and Supplementary Tables S3 and S4, built only from committed report files.

Writes `docs/manuscript/tables/tableS3.md|csv`, `tableS4.md|csv`, `paper_tables_provenance.json`, and fills the
`<!-- BEGIN TABLE n -->` / `<!-- END TABLE n -->` blocks of `docs/manuscript/manuscript.md`. Standard library only for
the text blocks; pandas reads the sources. Post hoc and exploratory values keep those labels.

Run:  python -m micro_trace.reporting.build_paper_tables
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from micro_trace.loading import resolve_project_paths

ARM_LABEL = {
    "B0": "Training mean (B0)", "Persistence": "Persistence", "LAD_AR1": "LAD AR(1)", "LAD_AR1_horizon": "LAD AR(1)+horizon",
    "OLS_AR1": "OLS AR(1)", "OLS_AR1_horizon": "OLS AR(1)+horizon", "M1__nested": "M1 clinical", "M1+seq__nested": "M1+seq",
    "M1_traj__nested": "M1_traj clinical + history", "M2__nested": "M2 taxonomy", "M3__nested": "M3 pathways",
    "M4__nested": "M4 taxonomy + pathways", "M5__nested": "M5 both + history", "M1": "M1 clinical", "M2": "M2 taxonomy",
}
ORDER = [k for k in ARM_LABEL if k not in ("M1", "M2")]
GROUPS = ("CD", "UC", "nonIBD")
FAMILIES = ("species", "pathway", "guild")
SPECIES = ("Barnesiella_intestinihominis", "Fusicatenibacter_saccharivorans", "Dialister_invisus")


def md_table(df: pd.DataFrame) -> str:
    if df.isna().any().any():
        raise ValueError(f"empty cell in a rendered table: {df.columns[df.isna().any()].tolist()}")
    rows = [list(df.columns), ["---"] * df.shape[1], *df.astype(str).values.tolist()]
    return "\n".join("| " + " | ".join(r) + " |" for r in rows)


def fill_block(text: str, n: int, table: str) -> str:
    begin, end = f"<!-- BEGIN TABLE {n} -->", f"<!-- END TABLE {n} -->"
    if text.count(begin) != 1 or text.count(end) != 1:
        raise ValueError(f"manuscript needs exactly one marker pair for table {n}")
    i, j = text.index(begin) + len(begin), text.index(end)
    return f"{text[:i]}\n{table}\n{text[j:]}"


class Sources:
    """Reads source files and records their SHA-256."""

    def __init__(self, root: Path) -> None:
        self.root, self.hashes = root, {}

    def _track(self, rel: str) -> Path:
        p = self.root / rel
        self.hashes[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
        return p

    def csv(self, rel: str, **kw) -> pd.DataFrame:
        return pd.read_csv(self._track(rel), **kw)

    def json(self, rel: str) -> dict:
        return json.loads(self._track(rel).read_text(encoding="utf-8"))


def pick(df: pd.DataFrame, **eq) -> pd.Series:
    m = pd.Series(True, index=df.index)
    for k, v in eq.items():
        m &= df[k] == v
    if m.sum() != 1:
        raise ValueError(f"{int(m.sum())} rows match {eq}")
    return df.loc[m].iloc[0]


def table1(s: Sources) -> pd.DataFrame:
    t = s.csv("docs/manuscript/tables/table1.csv", dtype=str, keep_default_na=False)
    lab = {"Participants": "Participants", "Visit pairs": "Visit pairs"}
    out = []
    for r in t.itertuples():
        name = lab.get(r.characteristic, r.characteristic if r.level == "development only" else f"{r.characteristic.split(' (')[0]}: {r.level}")
        if r.characteristic == "Diagnosis (pairs)":
            name = f"Visit pairs: {r.level}"
        cells = ["n/r" if c.startswith("not reported") else c for c in (r.dev_ibd, r.dev_all, r.test_ibd_post_hoc, r.test_all_post_hoc)]
        out.append([name, *cells])
    return pd.DataFrame(out, columns=["Characteristic", "Development, IBD (primary)", "Development, all", "Test, IBD", "Test, all"])


def table2(s: Sources) -> tuple[pd.DataFrame, pd.DataFrame]:
    t = s.csv("docs/manuscript/tables/table2.csv", dtype=str, keep_default_na=False)
    d = s.csv("micro_trace/reports/c1_v2/analysis/c1_rq1d.csv")
    d = d[(d["population"] == "ibd") & (d["stratum"] == "overall") & (d["threshold"] == 0.3)].set_index("model_id")
    dev = t[t["section"].str.startswith("Development pooled")].set_index("model")
    test = t[t["section"].str.startswith("Test MAE") & (t["block"] == "primary IBD")].set_index("model")
    rows = []
    for m in ORDER:
        key = m.removesuffix("__nested")
        if m == "Persistence":
            da = "n/a"
        else:
            da = f"{100 * d.loc[m, 'directional_accuracy']:.1f}" if m in d.index else "-"
        rows.append([ARM_LABEL[m], dev.loc[m, "pooled_oof_mae (95% CI)"], da, test.loc[key, "mae (95% CI)"] if key in test.index else "-"])
    a = pd.DataFrame(rows, columns=["Model", "Development MAE (95% CI)", "Up/down accuracy, % (development)", "Test MAE (95% CI), post hoc"])
    con = t[t["section"].str.startswith("Confirmatory")]
    tc = t[t["section"].str.startswith("Test contrasts") & (t["block"] == "primary IBD")].set_index("contrast")
    mde = t[t["section"].str.startswith("Minimum") & (t["set"] == "primary_ibd")].set_index("contrast")
    b = pd.DataFrame([[r["contrast"].replace("LAD_AR1_horizon", "LAD AR(1)+horizon").replace("LAD_AR1", "LAD AR(1)"), r["delta_mae (95% CI)"], r["p_holm"],
                       tc.loc[r["contrast"], "test_delta_mae (95% CI)"] if r["contrast"] in tc.index else "not in locked suite",
                       mde.loc[r["contrast"], "mde_test"]] for _, r in con.iterrows()],
                     columns=["Contrast (candidate vs reference)", "Development difference in MAE (95% CI)", "Holm p", "Test difference (95% CI), post hoc", "Test MDE"])
    return a, b


def table3(s: Sources) -> pd.DataFrame:
    t = s.csv("docs/manuscript/tables/table3.csv", dtype=str, keep_default_na=False)
    fam = t[t["section"].str.startswith("RQ2a by family")].set_index("family")
    rep = t[t["section"].str.startswith("Test replication")]
    rows = []
    for f, name in (("species", "Species"), ("pathway", "Pathways"), ("guild", "Guilds")):
        r = rep[rep["item"].str.startswith(f"all {f} ")].iloc[0]
        rows.append([name, fam.loc[f, "n_tested"], fam.loc[f, "hits_fdr<0.05"], fam.loc[f, "hits_fdr<0.10"], fam.loc[f, "lowest_fdr"], r["pearson_r_beta"], r["sign_concordance"]])
    return pd.DataFrame(rows, columns=["Family", "Tested", "FDR < 0.05", "FDR < 0.10", "Lowest FDR", "Development-test Pearson r of effects (post hoc)", "Sign concordance (post hoc)"])


def table4(s: Sources) -> pd.DataFrame:
    t = s.csv("docs/manuscript/tables/table4.csv", dtype=str, keep_default_na=False)
    rows = []
    for sec, part, pop, name in (("Interval systems on development", "development", "primary IBD", "Development, IBD"),
                                 ("Interval systems on development", "development", "all-participant sensitivity", "Development, all"),
                                 ("Interval systems on the test", "test (post hoc)", "primary IBD", "Test, IBD (post hoc)"),
                                 ("Interval systems on the test", "test (post hoc)", "all-participant sensitivity", "Test, all (post hoc)")):
        r = pick(t[t["section"].str.startswith(sec)], partition=part, population=pop, system="U0 (reported)")
        rows.append([name, f"{r['n_pairs']} / {r['n_participants']}", r["coverage_participant_weighted (95% CI)"], r["coverage_visit (95% CI)"].split(" ")[0],
                     f"{r['median_width_log10']}; {r['median_width_ug_per_g']}", r["spanning_50_and_250_visit"]])
    sub = t[t["section"] == "Coverage by diagnosis and index-FC stratum (development)"]
    names = {"diagnosis=CD": "Development, CD", "diagnosis=UC": "Development, UC", "index_fc_stratum=<50": "Development, index FC < 50",
             "index_fc_stratum=50_to_<250": "Development, index FC 50 to < 250", "index_fc_stratum=>=250": "Development, index FC >= 250"}
    for k, name in names.items():
        r = pick(sub, population="primary IBD", subgroup=k)
        rows.append([name, f"{r['n_pairs']} / {r['n_participants']}", r["coverage_pw (95% CI)"], r["coverage_visit"], "-", "-"])
    return pd.DataFrame(rows, columns=["Set", "Pairs / participants", "Participant-weighted coverage (95% CI)", "Visit coverage", "Median width: log10; ug/g", "Share spanning 50 and 250 ug/g"])


def table5(s: Sources) -> pd.DataFrame:
    m = s.csv("micro_trace/reports/exploratory_subtype/c1_metrics.csv")
    rows = []
    for k in ("Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1__nested", "M1_traj__nested", "M2__nested", "M3__nested", "M4__nested", "M5__nested"):
        rows.append([ARM_LABEL[k], *(f"{pick(m, group=g, model_id=k)['mae']:.3f}" for g in GROUPS)])
    head = {g: f"{g} ({pick(m, group=g, model_id='Persistence')['n_participants']} participants, {pick(m, group=g, model_id='Persistence')['n_pairs']} pairs)" for g in GROUPS}
    return pd.DataFrame(rows, columns=["Model trained on one group", *(head[g] for g in GROUPS)])


def table_s3(s: Sources) -> list[tuple[str, str, pd.DataFrame]]:
    m = s.csv("micro_trace/reports/exploratory_subtype/c1_metrics.csv")
    c = s.csv("micro_trace/reports/exploratory_subtype/c1_contrasts.csv")
    o = s.csv("micro_trace/reports/c1_v2/primary/c1_oof_predictions.csv.gz")
    dx = s.csv("micro_trace/reports/c1/split_audit_80_20.csv").set_index("participant_id")["diagnosis"]
    o["ae"] = (o["y_true"] - o["prediction"]).abs()
    o["dx"] = o["participant_id"].map(dx)
    a = o[o["population"] == "all"].groupby(["model_id", "dx"])["ae"].mean().unstack()
    pooled = pd.DataFrame([[ARM_LABEL[k], *(f"{a.loc[k, g]:.4f}" for g in GROUPS)] for k in ORDER], columns=["Model trained on all 75", *GROUPS])
    q = o[(o["population"] == "ibd") & o["model_id"].str.endswith("__QuantileRegressor(0.5)")].groupby("model_id")["ae"].mean()
    n = o[(o["population"] == "ibd") & o["model_id"].str.endswith("__nested")].groupby("model_id")["ae"].mean()
    arms = ("M1", "M1+seq", "M1_traj", "M2", "M3", "M4", "M5")
    fixed = pd.DataFrame([[x, f"{q[f'{x}__QuantileRegressor(0.5)']:.4f}", f"{n[f'{x}__nested']:.4f}"] for x in arms], columns=["Arm", "Family fixed: QuantileRegressor(0.5)", "Nested family selection"])
    sep = pd.DataFrame([[g, ARM_LABEL[k], f"{r['mae']:.4f} [{r['ci_low']:.4f}, {r['ci_high']:.4f}]", "n/a" if k == "Persistence" else f"{100 * r['direction_accuracy']:.1f}", f"{r['pooled_model_mae_same_pairs']:.4f}"]
                        for g in GROUPS for k in ORDER for r in [pick(m, group=g, model_id=k)]],
                       columns=["Group", "Model", "MAE (95% CI)", "Up/down accuracy, %", "MAE of the pooled model on the same pairs"])
    con = pd.DataFrame([[r["group"], f"{r['candidate'].removesuffix('__nested')} vs {r['reference'].removesuffix('__nested')}", f"{r['delta_mae']:.4f} [{r['ci_low']:.4f}, {r['ci_high']:.4f}]", f"{r['p']:.3f}", f"{r['p_holm_within_group']:.3f}"] for _, r in c.iterrows()],
                       columns=["Group", "Contrast", "Difference in MAE (95% CI)", "p", "Holm p within group"])
    return [("Error by group, models trained on all 75 participants (pre-specified form; descriptive)", "Pooled out-of-fold MAE on log10(FC+1). No between-group test.", pooled),
            ("Microbiome arms with the model family held fixed (IBD development; descriptive, post hoc)", "Nested differences between arms include the family each arm selected; this view removes that component.", fixed),
            ("Separate models per group (POST HOC, EXPLORATORY, development only)", "Participant-bootstrap intervals. The pooled model is the IBD model for CD and UC and the 75-participant model for nonIBD.", sep),
            ("Contrasts within group (POST HOC, EXPLORATORY, development only)", "MAE(reference) minus MAE(candidate); positive favours the candidate. Holm over the six contrasts of each group, for information only.", con)]


def table_s4(s: Sources) -> list[tuple[str, str, pd.DataFrame]]:
    sup = s.json("micro_trace/reports/c2_v2/supplement/c2_supplement_summary.json")["subgroups"]
    names = {"cd": "CD", "uc": "UC", "nonibd": "nonIBD", "nonibd_minus_H4009": "nonIBD without one influential participant"}
    if set(sup) != set(names):
        raise ValueError(f"unexpected supplement subgroups {sorted(sup)}")
    same = pd.DataFrame([[names[k], sup[k]["cohort"]["visits"], sup[k]["cohort"]["participants"], f, v["n_tested"], v["hits_fdr_0.05"], v["hits_fdr_0.10"]]
                         for k in names for f in FAMILIES for v in [sup[k]["families"][f]]],
                        columns=["Group", "Visits", "Participants", "Family", "Tested", "FDR < 0.05", "FDR < 0.10"])
    runs = {"CD": "CD", "UC": "UC", "nonIBD": "nonIBD", "nonIBD_minus_H4009": "nonIBD without participant A", "nonIBD_minus_E5002": "nonIBD without participant B"}
    nxt, sp = [], []
    for k, label in runs.items():
        d = s.csv(f"micro_trace/reports/exploratory_subtype/c2_next_visit_{k}.csv")
        for f in FAMILIES:
            x = d[d["family"] == f]
            nxt.append([label, int(d["n_participants"].max()), f, len(x), int(x["se"].isna().sum()), int((x["se"] > 1).sum()), int((x["cov_type_used"] == "robust").sum()), int((x["fdr_bh"] < 0.05).sum()), f"{x['fdr_bh'].min():.3f}"])
        if k in GROUPS:
            fam = d[d["family"] == "species"].sort_values("p_normal", kind="stable").copy()
            n = len(fam)
            fam["q"] = (fam["p_normal"].fillna(1.0) * n / np.arange(1, n + 1))[::-1].cummin()[::-1].clip(upper=1.0)
            for name in SPECIES:
                r = fam[fam["feature"].str.endswith(f"s__{name}")]
                if len(r) != 1:
                    raise ValueError(f"{name} not unique in {k}")
                r = r.iloc[0]
                sp.append([name.replace("_", " "), k, f"{r['coef']:.3f}", f"{r['fdr_bh']:.3f}", f"{r['q']:.3f}"])
    nxt = pd.DataFrame(nxt, columns=["Group", "Participants", "Family", "Features", "No usable SE", "SE above 1", "Fallback covariance", "FDR < 0.05 (t)", "Lowest FDR (t)"])
    sp = pd.DataFrame(sp, columns=["Species", "Group", "Effect per SD on next-visit change", "FDR, t reference (primary here)", "FDR, normal reference"])
    inter = s.csv("micro_trace/reports/c2_v2/rq2c/c2_rq2c_interaction.csv")
    inter = inter[inter["fdr_bh"] < 0.10].sort_values("fdr_bh")
    slopes = s.csv("micro_trace/reports/c2_v2/rq2c/c2_rq2c_slopes.csv").set_index("feature")
    it = pd.DataFrame([[r["feature"].split("s__")[-1].replace("_", " "), f"{r['coef']:.3f} [{r['ci_low']:.3f}, {r['ci_high']:.3f}]", f"{r['fdr_bh']:.4f}", f"{slopes.loc[r['feature'], 'slope_cd']:.3f}", f"{slopes.loc[r['feature'], 'slope_uc']:.3f}"] for _, r in inter.iterrows()],
                      columns=["Species", "Interaction, UC vs CD (95% CI)", "FDR", "CD slope", "UC slope"])
    return [("Same-visit models per group (pre-specified supplement; no FDR-based claim)", "Within-participant REML models (Section 2.4) fitted in each group.", same),
            ("CD/UC interaction in next-visit models (RQ2c; exploratory)", "All species with interaction FDR below 0.10 among 119.", it),
            ("Next-visit models per group (POST HOC, EXPLORATORY, development only)", "Features with no usable standard error stay in the correction with p = 1. Participants A and B are the two influential nonIBD participants named in the repository.", nxt),
            ("Three species flagged in an earlier analysis of the same participants (POST HOC, EXPLORATORY)", "The earlier analysis is superseded; the same participants were used, so this is not independent evidence.", sp)]


def write_sections(name: str, title: str, secs: list[tuple[str, str, pd.DataFrame]], out: Path) -> None:
    md = [f"# {title}", ""]
    for head, note, df in secs:
        md += [f"### {head}", "", f"- {note}", "", md_table(df), ""]
    (out / f"{name}.md").write_text("\n".join(md).rstrip() + "\n", encoding="utf-8", newline="\n")
    pd.concat([df.assign(section=h)[["section", *df.columns]] for h, _, df in secs], ignore_index=True).to_csv(out / f"{name}.csv", index=False, lineterminator="\n")


def build(root: Path, manuscript: Path, out: Path) -> dict:
    s = Sources(root)
    a, b = table2(s)
    blocks = {1: md_table(table1(s)), 2: f"**A. Error by model**\n\n{md_table(a)}\n\n**B. Confirmatory contrasts**\n\n{md_table(b)}", 3: md_table(table3(s)), 4: md_table(table4(s)), 5: md_table(table5(s))}
    text = manuscript.read_text(encoding="utf-8")
    for n, block in blocks.items():
        text = fill_block(text, n, block)
    write_sections("tableS3", "Supplementary Table S3. C1 by group and by model family", table_s3(s), out)
    write_sections("tableS4", "Supplementary Table S4. C2 by group", table_s4(s), out)
    manuscript.write_text(text, encoding="utf-8", newline="\n")
    prov = {"builder": "micro_trace.reporting.build_paper_tables", "outputs": ["manuscript.md tables 1-5", "tableS3", "tableS4"], "sources_sha256": dict(sorted(s.hashes.items()))}
    (out.parent / "paper_tables_provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8", newline="\n")
    return prov


def main() -> None:
    root = resolve_project_paths(None, strict=True).repo_root
    build(root, root / "docs/manuscript/manuscript.md", root / "docs/manuscript/tables")


if __name__ == "__main__":
    main()
