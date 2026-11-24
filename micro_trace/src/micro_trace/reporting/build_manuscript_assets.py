"""Manuscript tables (CSV + Markdown) and figures (PNG + PDF), built only from committed outputs.

Every number in every table and figure is read from the committed analysis outputs under
``micro_trace/reports`` at build time; nothing is hard-coded. Every source file that feeds an asset
is recorded in ``assets_provenance.json`` together with its SHA-256.

Test-partition values are always labelled "post hoc": the frozen locked run crashed before producing
results, so the valid test results come from the post hoc run. The C2 test replication is shown with
the status read from the inputs and is never estimated here.

Run:  python -m micro_trace.reporting.build_manuscript_assets [--reports-dir D] [--out-dir D]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

# --------------------------------------------------------------------------------------------
# Errors and constants
# --------------------------------------------------------------------------------------------


class MissingInputError(FileNotFoundError):
    """A committed input file required by the builder is absent."""


class InputContractError(ValueError):
    """An input file violates an invariant the builder relies on."""


NA = "NA"  # explicit marker for a value that the input itself reports as missing / not reported
DEV = "development"
TEST = "test (post hoc)"
TEST_C2 = "test (post hoc, run 3, within-participant estimator; beta only, no test inference)"
PKG_ROOT = Path(__file__).resolve().parents[3]  # micro_trace/
DEFAULT_REPORTS = PKG_ROOT / "reports"
DEFAULT_OUT = PKG_ROOT.parent / "docs" / "manuscript"

# Input registry (paths relative to the reports directory).
FLOW = "c1/cohort_demographics_and_flow.json"
FINAL_MODEL = "c1_v2/final_model.json"
C1_METRICS = "c1_v2/analysis/c1_metrics.csv"
C1_CONTRASTS = "c1_v2/analysis/c1_contrasts.csv"
C1_RQ1B = "c1_v2/analysis/c1_rq1b.json"
C1_RQ1D = "c1_v2/analysis/c1_rq1d.csv"
C1_MDE = "c1_v2/analysis/c1_mde.csv"
C2_ALL = "c2_v2/c2_lme_all.csv"
C2_SUMMARY = "c2_v2/c2_summary.json"
C2_ROBUST = "c2_v2/robustness/c2_robustness_summary.json"
C2_LLOQ = "c2_v2/robustness/c2_lme_lloq.csv"
C2_ALL75 = "c2_v2/robustness/c2_lme_all75.csv"
C2_HALF = "c2_v2/robustness/c2_halfsample_frequency.csv"
C2_LOO = "c2_v2/robustness/c2_loo_primary_hits.csv"
C2_RQ2B = "c2_v2/rq2b/c2_rq2b_summary.json"
C2_RQ2C = "c2_v2/rq2c/c2_rq2c_summary.json"
C3_METRICS = "c3_v2/c3_metrics.json"
C3_SUBGROUP = "c3_v2/c3_subgroup_audit.csv"
C3_RISK = "c3_v2/c3_risk_coverage.csv"
C3_RQ3B = "c3_v2/c3_rq3b.json"
T_METRICS = "test_v2/post_hoc/test_metrics.json"
T_CONTRASTS = "test_v2/post_hoc/test_contrasts.csv"
T_RQ1B = "test_v2/post_hoc/test_rq1b.json"
T_C3 = "test_v2/post_hoc/test_c3.json"
# Owner decision: the C2 one-shot replication is the post hoc run 3 (within-participant estimator).
T_C2 = "test_v2/post_hoc/post_hoc/post_hoc/post_hoc/test_c2_replication.json"
T_LOG = "test_v2/post_hoc/test_run_log.json"
T_MANIFEST = "freeze_manifest_post_hoc.json"

KEY_C1_MODELS = ["Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1__nested"]
KEY_RQ1D_MODELS = KEY_C1_MODELS + ["M2__nested"]
RISE_THRESHOLD = 0.3  # Amendment 1: Rise = delta log10(FC+1) >= +0.30
SENS_SETS = [("lloq", "P-1 (calprotectin floor)"), ("p4_229", "P-4 (medication-stable pairs)"),
             ("all", "all-participant (IBD + nonIBD)")]
POP_LABEL = {"ibd": "primary IBD", "all": "all-participant sensitivity",
             "primary_ibd": "primary IBD", "sensitivity_all": "all-participant sensitivity"}
OKABE = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "verm": "#D55E00", "sky": "#56B4E9",
         "purple": "#CC79A7", "grey": "#666666", "black": "#000000"}

# --------------------------------------------------------------------------------------------
# Input access with provenance tracking
# --------------------------------------------------------------------------------------------


class Inputs:
    """Read-only access to the committed outputs; records which files each asset touched."""

    def __init__(self, root: Path):
        self.root = Path(root)
        self._json: dict[str, object] = {}
        self._csv: dict[str, pd.DataFrame] = {}
        self._sha: dict[str, str] = {}
        self.accessed: list[str] = []

    def _path(self, rel: str) -> Path:
        p = self.root / rel
        if not p.is_file():
            raise MissingInputError(f"required input not found: {rel} (reports dir: {self.root})")
        return p

    def _touch(self, rel: str) -> Path:
        p = self._path(rel)
        if rel not in self._sha:
            self._sha[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
        self.accessed.append(rel)
        return p

    def json(self, rel: str):
        p = self._touch(rel)
        if rel not in self._json:
            self._json[rel] = json.loads(p.read_text(encoding="utf-8"))
        return self._json[rel]

    def csv(self, rel: str) -> pd.DataFrame:
        p = self._touch(rel)
        if rel not in self._csv:
            self._csv[rel] = pd.read_csv(p)
        return self._csv[rel].copy()

    def mark(self) -> int:
        return len(self.accessed)

    def sources_since(self, mark: int) -> list[dict]:
        rels = sorted(set(self.accessed[mark:]))
        return [{"path": f"reports/{r}", "sha256": self._sha[r]} for r in rels]


# --------------------------------------------------------------------------------------------
# Formatting helpers
# --------------------------------------------------------------------------------------------


def _isnull(x) -> bool:
    if x is None or x is pd.NA:
        return True
    try:
        return bool(isinstance(x, (float, np.floating)) and math.isnan(x))
    except TypeError:
        return False


def num(x, nd: int = 4) -> str:
    return NA if _isnull(x) else f"{float(x):.{nd}f}"


def cnt(x) -> str:
    return NA if _isnull(x) else str(int(x))


def pval(x) -> str:
    if _isnull(x):
        return NA
    return "<0.001" if float(x) < 0.001 else f"{float(x):.3f}"


def yn(x) -> str:
    if _isnull(x):
        return NA
    if isinstance(x, str):
        return "yes" if x.strip().lower() == "true" else "no"
    return "yes" if bool(x) else "no"


def est_ci(v, lo, hi, nd: int = 4) -> str:
    if _isnull(v):
        return NA
    return f"{num(v, nd)} [{num(lo, nd)}, {num(hi, nd)}]"


def ci_dict(d: dict, nd: int = 4) -> str:
    return est_ci(d["value"], d["ci_low"], d["ci_high"], nd)


def short_feature(family: str, feature: str, limit: int = 60) -> str:
    if family == "species" and "s__" in feature:
        return feature.split("s__")[-1].replace("_", " ")
    return feature if len(feature) <= limit else feature[: limit - 3] + "..."


def _is_false(series: pd.Series) -> pd.Series:
    return series.map(lambda v: str(v).strip().lower() == "false")


# --------------------------------------------------------------------------------------------
# Table containers and writers
# --------------------------------------------------------------------------------------------


@dataclass
class Section:
    title: str
    rows: list[dict]
    notes: list[str] = field(default_factory=list)
    sources: list[dict] = field(default_factory=list)


@dataclass
class Table:
    key: str
    title: str
    sections: list[Section]
    footnotes: list[str]


def _section(inp: Inputs, title: str, fn: Callable[[], tuple[list[dict], list[str]]]) -> Section:
    mark = inp.mark()
    rows, notes = fn()
    if not rows:
        raise InputContractError(f"section '{title}' is empty: the inputs contain no matching rows")
    return Section(title, rows, notes, inp.sources_since(mark))


def _columns(sections: list[Section]) -> list[str]:
    cols: list[str] = []
    for s in sections:
        for r in s.rows:
            for c in r:
                if c not in cols:
                    cols.append(c)
    return cols


def write_table(tbl: Table, out_dir: Path) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    cols = _columns(tbl.sections)
    csv_path, md_path = out_dir / f"{tbl.key}.csv", out_dir / f"{tbl.key}.md"
    with csv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["section"] + cols)
        for s in tbl.sections:
            for r in s.rows:
                w.writerow([s.title] + [str(r.get(c, "")) for c in cols])
    lines = [f"# {tbl.title}", ""]
    for s in tbl.sections:
        scols = [c for c in cols if any(c in r for r in s.rows)]
        lines += [f"### {s.title}", ""]
        for n in s.notes:
            lines.append(f"- {n}")
        if s.notes:
            lines.append("")
        lines.append("| " + " | ".join(scols) + " |")
        lines.append("|" + "|".join("---" for _ in scols) + "|")
        for r in s.rows:
            lines.append("| " + " | ".join(str(r.get(c, "")).replace("|", "\\|") for c in scols) + " |")
        lines.append("")
    lines += [f"_{f}_" for f in tbl.footnotes]
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return [csv_path, md_path]


# --------------------------------------------------------------------------------------------
# Post hoc guard and shared facts
# --------------------------------------------------------------------------------------------


def post_hoc_footnote(inp: Inputs) -> str:
    """Validate that every test input is flagged post hoc; return the footnote text."""
    log = inp.json(T_LOG)
    man = inp.json(T_MANIFEST)
    if log.get("post_hoc") is not True:
        raise InputContractError(f"{T_LOG} is not flagged post_hoc = true; refusing to label it as test evidence")
    for rel in (T_METRICS, T_RQ1B, T_C3, T_C2):
        if inp.json(rel).get("post_hoc") is not True:
            raise InputContractError(f"{rel} is not flagged post_hoc = true")
    tc = inp.csv(T_CONTRASTS)
    if not tc["post_hoc"].map(lambda v: str(v).lower() == "true").all():
        raise InputContractError(f"{T_CONTRASTS} contains rows not flagged post_hoc")
    commit = str(man["git_commit"])[:7]
    return (f"Test-partition values are post hoc: the original frozen locked run failed before writing results; "
            f"the valid test results come from the post hoc run (commit {commit}) with the fitted model "
            f"artifacts byte-identical, except the C2 replication in Table 3, which comes from the later post hoc run 3 "
            f"({T_C2}). No test significance is claimed.")


def c2_replication_status(rep: dict) -> tuple[str, int]:
    """Return (status, n_fitted). The status is 'pending' while no test estimate was fitted."""
    n_fitted = sum(int(f["n_test_fitted"]) for f in rep["families"].values())
    any_beta = any(not _isnull(f.get("beta_test")) for f in rep["features"])
    if n_fitted == 0:
        if any_beta:
            raise InputContractError("replication input reports no fitted models but contains test estimates")
        return "pending", 0
    return "available", n_fitted


# --------------------------------------------------------------------------------------------
# Table 1
# --------------------------------------------------------------------------------------------


def build_table1(inp: Inputs) -> Table:
    d = inp.json(FLOW)
    demo = d["demographics"]
    cols = [("dev_ibd", demo["dev"]["ibd"]), ("dev_all", demo["dev"]["all"]),
            ("test_ibd_post_hoc", demo["test"]["ibd"]), ("test_all_post_hoc", demo["test"]["all"])]

    def row(char, level, fn):
        r = {"characteristic": char, "level": level}
        for name, pop in cols:
            r[name] = fn(pop)
        return r

    def pct(n, pop):
        return f"{int(n)} ({100.0 * int(n) / int(pop['n_participants']):.1f}%)"

    def cat_rows(char, key):
        levels: list[str] = []
        for _, pop in cols:
            for lv in pop[key]:
                if lv not in levels:
                    levels.append(lv)
        return [row(char, lv, lambda p, lv=lv, key=key: pct(p[key][lv], p) if lv in p[key] else "-") for lv in levels]

    def counts():
        return [row("Participants", "n", lambda p: cnt(p["n_participants"])),
                row("Visit pairs", "n", lambda p: cnt(p["n_pairs"]))], []

    def diag():
        rows = cat_rows("Diagnosis (participants)", "by_diagnosis")
        levels = [r["level"] for r in rows]
        for lv in levels:
            rows.append(row("Diagnosis (pairs)", lv,
                            lambda p, lv=lv: cnt(p["pairs_by_diagnosis"][lv]) if lv in p["pairs_by_diagnosis"] else "-"))
        return rows, ["'-' = diagnosis not part of that population."]

    def fc_horizon():
        fc, hz = d["fc_dev"], d["horizon_days_dev"]

        def med(m, iqr, nd):
            return f"{num(m, nd)} ({num(iqr[0], nd)}-{num(iqr[1], nd)})"
        notr = "not reported (no test outcomes)"
        rows = [
            {"characteristic": "Index FC, ug/g, median (IQR)", "level": "development only",
             "dev_ibd": med(fc["ibd"]["index_fc_median_ug_g"], fc["ibd"]["index_fc_iqr_ug_g"], 1),
             "dev_all": med(fc["all"]["index_fc_median_ug_g"], fc["all"]["index_fc_iqr_ug_g"], 1),
             "test_ibd_post_hoc": notr, "test_all_post_hoc": notr},
            {"characteristic": "Pair horizon, days, median (IQR)", "level": "development only",
             "dev_ibd": med(hz["ibd"]["median"], hz["ibd"]["iqr"], 0),
             "dev_all": med(hz["all"]["median"], hz["all"]["iqr"], 0),
             "test_ibd_post_hoc": notr, "test_all_post_hoc": notr}]
        return rows, []

    secs = [
        _section(inp, "Cohort size by partition", counts),
        _section(inp, "Diagnosis (CD / UC; nonIBD in the all-participant columns)", diag),
        _section(inp, "Age group", lambda: (cat_rows("Age group (participants)", "by_age_group"),
                                              ["'missing' = age not recorded (test partition only)."])),
        _section(inp, "Sex", lambda: (cat_rows("Sex (participants)", "by_sex"), [])),
        _section(inp, "Study site", lambda: (cat_rows("Study site (participants)", "by_site"), [])),
        _section(inp, "Index calprotectin and pair horizon (development only)", fc_horizon),
    ]
    foot = ["Table 1 reports counts only; no test outcomes are shown. Test columns (post hoc footnote): "
            "counts of the sealed 18-participant test partition, shown for cohort description only.",
            "Age and sex are not cross-tabulated by subtype in the committed flow file."]
    return Table("table1", "Table 1. Cohort characteristics by partition", secs, foot)


# --------------------------------------------------------------------------------------------
# Table 2 (C1)
# --------------------------------------------------------------------------------------------


def _check_delta_convention(metrics: pd.DataFrame, contrasts: pd.DataFrame) -> None:
    """delta_mae must equal MAE(reference) - MAE(candidate) so the table footnote is true."""
    m = metrics[(metrics["source"] == "primary") & (metrics["population"] == "ibd")].set_index("model_id")["mae"]
    for r in contrasts.to_dict("records"):
        for name in (r["reference"], r["candidate"]):
            if name not in m.index:
                raise InputContractError(f"contrast {r['contrast']}: model {name} missing from {C1_METRICS}")
        implied = float(m[r["reference"]]) - float(m[r["candidate"]])
        if abs(implied - float(r["delta_mae"])) > 1e-9:
            raise InputContractError(
                f"contrast {r['contrast']}: delta_mae {r['delta_mae']} != MAE(reference) - MAE(candidate) = {implied}")


def build_table2(inp: Inputs) -> Table:
    phf = post_hoc_footnote(inp)

    def dev_mae():
        m = inp.csv(C1_METRICS)
        sel = m[(m["source"] == "primary") & (m["population"] == "ibd") & m["selection"].isin(["baseline", "nested"])]
        fm = inp.json(FINAL_MODEL)
        rows = [{"partition": DEV, "model": r["model_id"], "arm": r["arm"], "selected_family": r["family"],
                 "n_pairs": cnt(r["n_pairs"]), "n_participants": cnt(r["n_participants"]),
                 "pooled_oof_mae (95% CI)": est_ci(r["mae"], r["mae_ci_low"], r["mae_ci_high"])}
                for r in sel.to_dict("records")]
        return rows, [f"Final model selected on development: {fm['model_id']} (pooled OOF MAE {num(fm['oof_mae'])}, "
                      f"95% CI {num(fm['bootstrap_ci_95'][0])}-{num(fm['bootstrap_ci_95'][1])}).",
                      "MAE on log10(FC+1); pooled out-of-fold, participant-grouped; IBD development (CD+UC)."]

    def contrast_rows(set_name: str, label: str) -> list[dict]:
        c = inp.csv(C1_CONTRASTS)
        sel = c[(c["set"] == set_name) & (c["tier"] == "confirmatory") & _is_false(c["weighted_1_over_mp"])]
        return [{"partition": DEV, "analysis": label, "contrast": r["contrast"], "n_pairs": cnt(r["n_pairs"]),
                 "delta_mae (95% CI)": est_ci(r["delta_mae"], r["ci_low"], r["ci_high"]), "p": pval(r["p"]),
                 "p_holm": pval(r["p_holm"]), "win": yn(r["win"])} for r in sel.to_dict("records")]

    def confirmatory():
        c = inp.csv(C1_CONTRASTS)
        prim = c[(c["set"] == "primary_ibd") & (c["tier"] == "confirmatory") & _is_false(c["weighted_1_over_mp"])]
        _check_delta_convention(inp.csv(C1_METRICS), prim)
        return contrast_rows("primary_ibd", "primary IBD"), [
            "delta_mae = MAE(reference) - MAE(candidate), log10(FC+1); positive favours the candidate.",
            "Six confirmatory contrasts, Holm-adjusted; win = the candidate is better (positive delta_mae) and the Holm-adjusted test is significant; as read from the input flag."]

    def sensitivity():
        rows: list[dict] = []
        for key, label in SENS_SETS:
            rows += contrast_rows(key, label)
        return rows, ["Same confirmatory contrasts under the pre-specified sensitivity populations."]

    def rq1b():
        j = inp.json(C1_RQ1B)["ibd"]
        rows = []
        for stratum, lab in (("overall", "all pairs"), ("index_fc_lt_250", "index FC < 250 (new flare)")):
            for mid in KEY_C1_MODELS:
                m = j[stratum]["models"][mid]
                rows.append({"partition": DEV, "stratum": lab, "model": mid, "n_pairs": cnt(m["n_pairs"]),
                             "events (FC>=250 next visit)": cnt(m["events"]),
                             "auroc (95% CI)": est_ci(m["auroc"], m["auroc_ci_low"], m["auroc_ci_high"], 3),
                             "brier (95% CI)": est_ci(m["brier"], m["brier_ci_low"], m["brier_ci_high"], 3)})
        return rows, ["RQ1b: Platt-calibrated probability of next-visit FC >= 250 ug/g, IBD development."]

    def rq1d():
        d = inp.csv(C1_RQ1D)
        d = d[(d["population"] == "ibd") & np.isclose(d["threshold"].astype(float), RISE_THRESHOLD)]
        rows = []
        for stratum, lab in (("overall", "all pairs"), ("index_fc_lt_250", "index FC < 250")):
            for mid in KEY_RQ1D_MODELS:
                sel = d[(d["stratum"] == stratum) & (d["model_id"] == mid)]
                if len(sel) != 1:
                    raise InputContractError(f"RQ1d: expected one row for {stratum}/{mid}, found {len(sel)}")
                r = sel.iloc[0]
                rows.append({"partition": DEV, "stratum": lab, "model": mid, "n_true_rise": cnt(r["n_true_rise"]),
                             "n_pred_rise": cnt(r["n_pred_rise"]),
                             "balanced_accuracy (95% CI)": est_ci(r["balanced_accuracy"], r["balanced_accuracy_ci_low"],
                                                                  r["balanced_accuracy_ci_high"], 3),
                             "rise_sensitivity (95% CI)": est_ci(r["rise_sensitivity"], r["rise_sensitivity_ci_low"],
                                                                 r["rise_sensitivity_ci_high"], 3)})
        return rows, [f"RQ1d: three-class direction (Rise = delta log10(FC+1) >= +{RISE_THRESHOLD:.2f}), IBD development."]

    def test_mae():
        j = inp.json(T_METRICS)["blocks"]
        rows = []
        for block, bl in j.items():
            for mid, m in bl["models"].items():
                rows.append({"partition": TEST, "block": POP_LABEL[block], "model": mid, "n_pairs": cnt(m["n_pairs"]),
                             "n_participants": cnt(m["n_participants"]),
                             "mae (95% CI)": ci_dict(m["mae_ci"]),
                             "mae_participant_weighted (95% CI)": ci_dict(m["mae_participant_weighted_ci"])})
        return rows, ["Locked suite members only (Persistence, LAD AR(1), LAD AR(1)+horizon, M1, M2); post hoc run."]

    def test_contrasts():
        t = inp.csv(T_CONTRASTS)
        t = t[_is_false(t["weighted_1_over_mp"])]
        rows = [{"partition": TEST, "block": POP_LABEL[r["block"]], "contrast": r["contrast"],
                 "n_pairs": cnt(r["n_pairs"]), "test_delta_mae (95% CI)": est_ci(r["test_delta_mae"], r["ci_low"], r["ci_high"]),
                 "dev_delta_mae": num(r["dev_delta_mae"]), "p_unadjusted_descriptive": pval(r["p_unadjusted_descriptive"]),
                 "same_sign_as_dev": yn(r["same_sign_as_dev"])} for r in t.to_dict("records")]
        note = sorted(set(t["replication_note"].astype(str)))
        return rows, [f"Replication note from the input: {'; '.join(note)}.", "Same sign refers to the point estimates only."]

    def mde():
        m = inp.csv(C1_MDE)
        rows = [{"partition": "development-derived design quantity", "set": r["set"], "contrast": r["contrast"],
                 "delta_mae_dev": num(r["delta_mae_dev"]), "mde_test": num(r["mde_test"]),
                 "g_dev": cnt(r["g_dev"]), "g_test": cnt(r["g_test"])} for r in m.to_dict("records")]
        return rows, ["Minimum detectable effect on the test partition at its participant count."]

    secs = [_section(inp, "Development pooled out-of-fold MAE: baselines and nested arms", dev_mae),
            _section(inp, "Confirmatory paired contrasts (development)", confirmatory),
            _section(inp, "Sensitivity analyses of the confirmatory contrasts (development)", sensitivity),
            _section(inp, "RQ1b probability of next-visit FC >= 250 (development)", rq1b),
            _section(inp, "RQ1d direction of change (development)", rq1d),
            _section(inp, "Test MAE per locked suite member (post hoc)", test_mae),
            _section(inp, "Test contrasts with same-sign replication flag (post hoc)", test_contrasts),
            _section(inp, "Minimum detectable effect (MDE)", mde)]
    return Table("table2", "Table 2. C1: forecasting beyond today's fecal calprotectin", secs, [phf])


# --------------------------------------------------------------------------------------------
# Table 3 (C2)
# --------------------------------------------------------------------------------------------


def _find_row(df: pd.DataFrame, family: str, feature: str):
    sel = df[(df["family"] == family) & (df["feature"] == feature)]
    return sel.iloc[0] if len(sel) else None


def build_table3(inp: Inputs) -> Table:
    phf = post_hoc_footnote(inp)
    alpha = float(inp.json(C2_RQ2B)["alpha"])

    def hits():
        lme = inp.csv(C2_ALL)
        sel = lme[lme["fdr_bh"] < alpha].sort_values(["fdr_bh", "p_within"])
        labels = {(x["family"], x["feature"]): x for x in inp.json(C2_ROBUST)["labels"]}
        lloq, a75, half = inp.csv(C2_LLOQ), inp.csv(C2_ALL75), inp.csv(C2_HALF)

        def variant(df, fam, feat):
            r = _find_row(df, fam, feat)
            if r is None:
                return "not tested"
            return f"{est_ci(r['beta_within'], r['ci_low'], r['ci_high'], 3)}, FDR {num(r['fdr_bh'], 3)}, " \
                   f"{'hit' if float(r['fdr_bh']) < alpha else 'not a hit'}"
        rows = []
        for r in sel.to_dict("records"):
            key = (r["family"], r["feature"])
            if key not in labels:
                raise InputContractError(f"hit {key} has no robustness label in {C2_ROBUST}")
            lab = labels[key]
            h = _find_row(half, *key)
            if h is None:
                raise InputContractError(f"hit {key} missing from {C2_HALF}")
            failing = lab.get("failing_checks")
            rows.append({
                "partition": DEV, "family": r["family"], "feature": short_feature(*key),
                "beta_within (95% CI)": est_ci(r["beta_within"], r["ci_low"], r["ci_high"], 3),
                "fdr_bh": num(r["fdr_bh"], 3), "robustness_label": lab["label"],
                "failing_checks": NA if _isnull(failing) or failing == "" else failing,
                "loo_min_abs_beta": num(lab["loo_min_abs_beta"], 3), "loo_max_fdr": num(lab["loo_max_fdr"], 3),
                "loo_drops_supported": f"{cnt(lab['loo_n_supported'])}/{cnt(lab['loo_n_drops'])}",
                "half_sample_frequency": f"{num(h['frequency'], 2)} ({cnt(h['n_selected'])}/{cnt(h['n_retained'])})",
                "P-1 floor": variant(lloq, *key), "75 participants": variant(a75, *key)})
        return rows, [f"Primary RQ2a hits: BH-FDR < {alpha}; beta is per within-participant SD of CLR abundance on "
                      "log10(FC+1). Labels follow the frozen robustness rule (robust or method-sensitive)."]

    def families():
        lme = inp.csv(C2_ALL)
        s = inp.json(C2_SUMMARY)["families"]
        rows = []
        for fam, f in s.items():
            sub = lme[lme["family"] == fam]
            if sub.empty:
                raise InputContractError(f"family {fam} absent from {C2_ALL}")
            n_hits = int((sub["fdr_bh"] < alpha).sum())
            if n_hits != int(f["hits_fdr_0.05"]):
                raise InputContractError(f"family {fam}: {n_hits} hits in {C2_ALL} vs {f['hits_fdr_0.05']} in {C2_SUMMARY}")
            low = float(sub["fdr_bh"].min())
            rows.append({"partition": DEV, "family": fam, "n_tested": cnt(f["n_tested"]),
                         f"hits_fdr<{alpha}": cnt(f["hits_fdr_0.05"]), "hits_fdr<0.10": cnt(f["hits_fdr_0.10"]),
                         "lowest_fdr": num(low, 3),
                         "statement": f"0 hits (lowest FDR {num(low, 3)})" if n_hits == 0 else f"{n_hits} hit(s)"})
        return rows, []

    def rq2b():
        j = inp.json(C2_RQ2B)
        status = str(j["status"])
        text = (f"not run ({cnt(j['n_rq2a_pathway_hits'])} pathway hits)" if status.startswith("not_run")
                else f"status: {status}")
        return [{"partition": DEV, "analysis": "RQ2b species-stratified pathway contributions", "status": text,
                 "pathways_tested_in_rq2a": cnt(j["n_rq2a_pathways_tested"])}], []

    def rq2c():
        j = inp.json(C2_RQ2C)
        rows = []
        for kind in ("main", "interaction"):
            for fam, f in j[kind].items():
                rows.append({"partition": DEV, "analysis": f"RQ2c GEE {kind}", "family": fam,
                             "n_features": cnt(f["n_features"]), f"hits_fdr<{alpha}": cnt(f["hits_fdr_0.05"]),
                             "hits_fdr<0.10": cnt(f["hits_fdr_0.10"])})
        cs = j["cross_subtype"]
        rows.append({"partition": DEV, "analysis": "RQ2c cross-subtype permutation", "family": "all",
                     "n_features": cnt(cs["n_features"]), "permutation_r": num(cs["r_obs"], 3),
                     "permutation_p": num(cs["p_perm"], 3), "B": cnt(cs["B"])})
        return rows, [f"RQ2c is exploratory (status in input: {j['status']})."]

    def replication():
        rep = inp.json(T_C2)
        status, n_fit = c2_replication_status(rep)
        raw = ", ".join(sorted({str(f["status_test"]) for f in rep["features"]}))
        conc = rep["dev_hits_sign_concordance"]
        rows = [{"partition": TEST_C2, "item": "replication status",
                 "status": status if status == "pending" else f"{status} ({raw})",
                 "n_test_participants": cnt(rep["n_test_participants"]), "n_test_models_fitted": cnt(n_fit),
                 "sign_concordant_hits": f"{cnt(conc['n_concordant'])}/{cnt(conc['n_testable'])} testable of {cnt(conc['n_hits'])}",
                 "detail": str(rep["scope"])}]
        for h in rep["dev_hits"]:
            est = num(h["beta_test"], 4) if status != "pending" and not _isnull(h["beta_test"]) else status
            rows.append({"partition": TEST_C2, "item": f"dev hit {short_feature(h['family'], h['feature'])}",
                         "status": f"{status} (input status_test: {h['status_test']})",
                         "beta_dev": num(h["beta_dev"], 4), "beta_test": est,
                         "sign_concordant": yn(h["sign_concordant"])})
        for fam, f in rep["families"].items():
            rows.append({"partition": TEST_C2, "item": f"all {fam} features (descriptive agreement)",
                         "n_test_models_fitted": f"{cnt(f['n_test_fitted'])}/{cnt(f['n_dev_tested'])}",
                         "pearson_r_beta": num(f["pearson_r_beta_within"], 3),
                         "spearman_r_beta": num(f["spearman_r_beta_within"], 3),
                         "sign_concordance": num(f["sign_concordance_all_features"], 3)})
        return rows, ["Test beta estimates only (run 3, within-participant estimator); no test-set inference or FDR "
                      "at N = 13. Status values are read from the input; a status of pending would show no estimate."]

    secs = [_section(inp, "RQ2a primary hits with robustness (development)", hits),
            _section(inp, "RQ2a by family: hits and lowest FDR (development)", families),
            _section(inp, "RQ2b (development)", rq2b),
            _section(inp, "RQ2c exploratory GEE (development)", rq2c),
            _section(inp, "Test replication of the RQ2a hits (post hoc)", replication)]
    return Table("table3", "Table 3. C2: within-participant markers of inflammation", secs, [phf])


# --------------------------------------------------------------------------------------------
# Table 4 (C3)
# --------------------------------------------------------------------------------------------


def _sys_row(partition: str, pop: str, name: str, role: str, s: dict) -> dict:
    d = s["participant_coverage_distribution"]
    return {"partition": partition, "population": POP_LABEL[pop], "system": name, "role": role,
            "n_pairs": cnt(s["n_pairs"]), "n_participants": cnt(s["n_participants"]),
            "coverage_visit (95% CI)": ci_dict(s["coverage_visit_level"], 3),
            "coverage_participant_weighted (95% CI)": ci_dict(s["coverage_participant_weighted"], 3),
            "median_participant_coverage (95% CI)": est_ci(d["median"], d["median_ci_low"], d["median_ci_high"], 3),
            "median_width_log10": num(s["median_width_log10"], 3),
            "median_width_ug_per_g": num(s["median_width_ug_per_g"], 0),
            "spanning_50_and_250_visit": num(s["share_spanning_50_and_250"]["visit"]["value"], 3),
            "spanning_50_and_250_pw": num(s["share_spanning_50_and_250"]["participant_weighted"]["value"], 3)}


def _gate_text(g: dict) -> str:
    return f"{g['status']} (Spearman {num(g['spearman'], 4)}; threshold {num(g['threshold'], 2)})"


def _dropped_rows(partition: str, pop: str, gate: dict) -> list[dict]:
    txt = _gate_text(gate)
    blank = {"n_pairs": NA, "n_participants": NA}
    return [dict({"partition": partition, "population": POP_LABEL[pop], "system": "U3 width-based abstention",
                  "role": txt}, **blank)]


def build_table4(inp: Inputs) -> Table:
    phf = post_hoc_footnote(inp)
    strata = ("overall", "diagnosis=", "index_fc_stratum=")

    def dev_systems():
        j = inp.json(C3_METRICS)
        rows = []
        for pop in ("ibd", "all"):
            p = j[pop]
            rows.append(_sys_row(DEV, pop, "U0 (reported)", "reported method", p["systems"]["U0|final"]))
            rows.append(_sys_row(DEV, pop, "U0 (Persistence reference)", "reference", p["systems"]["U0|Persistence"]))
            rows.append(_sys_row(DEV, pop, "U2 locally weighted", _gate_text(p["spearman_gate"]), p["systems"]["U2|final"]))
            rows += _dropped_rows(DEV, pop, p["spearman_gate"])
        return rows, ["U0 is the reported method; U2 and U3 are dropped by the Spearman gate (scale estimate does "
                      "not rank error); U2 intervals are shown for transparency only.",
                      "Coverage target 0.90; participant-weighted coverage uses 1/m_p weights; widths on log10(FC+1) "
                      "and in ug/g."]

    def test_systems():
        j = inp.json(T_C3)["blocks"]
        rows = []
        for block, b in j.items():
            rows.append(_sys_row(TEST, block, "U0 (reported)", "reported method", b["systems"]["U0|final"]))
            rows.append(_sys_row(TEST, block, "U0 (Persistence reference)", "reference", b["systems"]["U0|Persistence"]))
            rows += _dropped_rows(TEST, block, b["frozen"]["spearman_gate"])
        return rows, ["U2 and U3 were dropped on development and are not applied to the test partition."]

    def dev_sub():
        sg = inp.csv(C3_SUBGROUP)
        sg = sg[(sg["system"] == "U0") & (sg["model"] == "final") & sg["subgroup"].map(lambda s: s.startswith(strata))]
        rows = [{"partition": DEV, "population": POP_LABEL[r["population"]], "subgroup": r["subgroup"],
                 "n_pairs": cnt(r["n_pairs"]), "n_participants": cnt(r["n_participants"]),
                 "coverage_visit": num(r["coverage_visit"], 3),
                 "coverage_pw (95% CI)": est_ci(r["coverage_pw"], r["coverage_pw_ci_low"], r["coverage_pw_ci_high"], 3),
                 "mean_width_log10_pw": num(r["mean_width_log10_pw"], 3), "mean_width_ug_pw": num(r["mean_width_ug_pw"], 0)}
                for r in sg.to_dict("records")]
        return rows, ["U0 final-model intervals by diagnosis and by index-FC stratum (ug/g)."]

    def test_sub():
        j = inp.json(T_C3)["blocks"]
        rows = []
        for block, b in j.items():
            for r in b["subgroups"]:
                if r["system"] == "U0" and r["model"] == "final" and r["subgroup"].startswith(strata):
                    rows.append({"partition": TEST, "population": POP_LABEL[block], "subgroup": r["subgroup"],
                                 "n_pairs": cnt(r["n_pairs"]), "n_participants": cnt(r["n_participants"]),
                                 "coverage_visit": num(r["coverage_visit"], 3),
                                 "coverage_pw (95% CI)": est_ci(r["coverage_pw"], r["coverage_pw_ci_low"],
                                                                r["coverage_pw_ci_high"], 3),
                                 "mean_width_log10_pw": num(r["mean_width_log10_pw"], 3),
                                 "mean_width_ug_pw": num(r["mean_width_ug_pw"], 0)})
        return rows, ["Small strata: intervals are descriptive."]

    def dev_brier():
        j = inp.json(C3_RQ3B)
        rows = []
        for pop in ("ibd", "all"):
            for model, strata_d in j[pop].items():
                for stratum, v in strata_d.items():
                    rows.append({"partition": DEV, "population": POP_LABEL[pop], "model": model,
                                 "stratum": "all pairs" if stratum == "overall" else "index FC < 250",
                                 "n_pairs": cnt(v["n_pairs"]), "n_events": cnt(v["n_events"]),
                                 "brier (95% CI)": ci_dict(v["brier"], 3),
                                 "brier_constant_prevalence": num(v["brier_constant_prevalence"], 3)})
        return rows, ["RQ3b: Brier score of the Platt-calibrated P(FC >= 250 ug/g)."]

    def test_brier():
        j = inp.json(T_RQ1B)["blocks"]
        rows = []
        for block, models in j.items():
            for model, d in models.items():
                for stratum, v in d["fc_ge_250"].items():
                    b = v["brier"]
                    rows.append({"partition": TEST, "population": POP_LABEL[block], "model": model,
                                 "stratum": "all pairs" if stratum == "overall" else "index FC < 250",
                                 "n_pairs": cnt(v["n_pairs"]), "n_events": cnt(v["n_events"]),
                                 "brier (95% CI)": est_ci(b["value"], b["ci_low"], b["ci_high"], 3),
                                 "brier_constant_prevalence": num(v["brier_constant_prevalence"], 3)})
        return rows, ["Test CIs are not reported (fewer than 10 events: point metrics only)."]

    def dev_aurc():
        j = inp.json(C3_METRICS)
        rows = []
        for pop in ("ibd", "all"):
            r = j[pop]["rq3c"]
            lo, hi = r["acceptance_range_observed"]
            rows.append({"partition": DEV, "population": POP_LABEL[pop], "u3_status": r["status"],
                         "aurc_final (95% CI)": est_ci(r["aurc_final"]["value"], *r["aurc_final"]["ci"], 4),
                         "aurc_persistence (95% CI)": est_ci(r["aurc_persistence"]["value"], *r["aurc_persistence"]["ci"], 4),
                         "aurc_persistence_minus_final (95% CI)": est_ci(r["aurc_persistence_minus_final"]["value"],
                                                                         *r["aurc_persistence_minus_final"]["ci"], 4),
                         "observed_acceptance_range": f"{num(lo, 3)}-{num(hi, 3)}"})
        return rows, ["RQ3c: area under the risk-coverage curve (MAE on log10(FC+1)); U3 abstention was dropped by the gate."]

    def test_aurc():
        j = inp.json(T_C3)["blocks"]
        rows = []
        for block, b in j.items():
            if "rq3c" in b:
                r = b["rq3c"]
                rows.append({"partition": TEST, "population": POP_LABEL[block],
                             "aurc_final": num(r["aurc_final"]["value"], 4)})
            else:
                rows.append({"partition": TEST, "population": POP_LABEL[block],
                             "aurc_final": "not computed in the post hoc test run"})
        return rows, []

    secs = [_section(inp, "Interval systems on development", dev_systems),
            _section(inp, "Interval systems on the test partition (post hoc)", test_systems),
            _section(inp, "Coverage by diagnosis and index-FC stratum (development)", dev_sub),
            _section(inp, "Coverage by diagnosis and index-FC stratum (test, post hoc)", test_sub),
            _section(inp, "RQ3b Brier score (development)", dev_brier),
            _section(inp, "RQ3b Brier score (test, post hoc)", test_brier),
            _section(inp, "RQ3c area under the risk-coverage curve (development)", dev_aurc),
            _section(inp, "RQ3c area under the risk-coverage curve (test, post hoc)", test_aurc)]
    return Table("table4", "Table 4. C3: participant-grouped cross-conformal intervals", secs, [phf])


# --------------------------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------------------------


def _style() -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                         "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.dpi": 300, "figure.dpi": 100})


def _save(fig, stem: Path) -> list[Path]:
    stem.parent.mkdir(parents=True, exist_ok=True)
    png, pdf = stem.with_suffix(".png"), stem.with_suffix(".pdf")
    fig.savefig(png, dpi=300, metadata={"Software": None})
    fig.savefig(pdf, metadata={"Creator": None, "Producer": None, "CreationDate": None})
    plt.close(fig)
    return [png, pdf]


def fig1(inp: Inputs, out: Path) -> list[Path]:
    f = inp.json(FLOW)["flow"]
    if int(f["dev_participants"]) + int(f["test_participants"]) != int(f["participants_with_consecutive_pair"]):
        raise InputContractError("flow: dev + test participants != participants with a consecutive pair")
    if int(f["pairs_dev"]) + int(f["pairs_test"]) != int(f["pairs_total"]):
        raise InputContractError("flow: dev + test pairs != total pairs")
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    box = dict(boxstyle="round,pad=0.5", fc="white", ec=OKABE["black"], lw=0.9)

    def put(x, y, text, ec=OKABE["black"], fc="white"):
        ax.text(x, y, text, ha="center", va="center", bbox=dict(boxstyle="round,pad=0.5", fc=fc, ec=ec, lw=0.9))

    def arrow(x0, y0, x1, y1):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=OKABE["black"], lw=0.9))

    steps = [("HMP2/IBDMDB participants with metadata", f["metadata_participants"]),
             ("Participants with at least one fecal calprotectin event", f["participants_with_any_fc_event"]),
             ("Participants with a 0-day stool metagenome-FC visit", f["participants_with_0d_mgx_fc_visit"]),
             ("Participants with at least one consecutive pair", f["participants_with_consecutive_pair"])]
    ys = [0.93, 0.77, 0.61, 0.45]
    for i, ((lab, n), y) in enumerate(zip(steps, ys)):
        put(0.40, y, f"{lab}\nn = {int(n)}")
        if i:
            arrow(0.40, ys[i - 1] - 0.045, 0.40, y + 0.045)
            put(0.86, (ys[i - 1] + y) / 2, f"Excluded\nn = {int(steps[i - 1][1]) - int(n)}", ec=OKABE["grey"])
            arrow(0.40, (ys[i - 1] + y) / 2, 0.77, (ys[i - 1] + y) / 2)
    put(0.24, 0.27, f"Development partition\n{int(f['dev_participants'])} participants, {int(f['pairs_dev'])} pairs",
        ec=OKABE["blue"])
    put(0.72, 0.27, f"Test partition (sealed; post hoc evaluation)\n{int(f['test_participants'])} participants, "
                    f"{int(f['pairs_test'])} pairs", ec=OKABE["verm"])
    arrow(0.40, 0.405, 0.24, 0.32)
    arrow(0.40, 0.405, 0.72, 0.32)
    put(0.24, 0.09, f"Primary IBD development (CD + UC)\n{int(f['ibd_dev_participants'])} participants, "
                    f"{int(f['ibd_dev_pairs'])} pairs", ec=OKABE["blue"])
    put(0.72, 0.09, f"IBD test (post hoc)\n{int(f['ibd_test_participants'])} participants, "
                    f"{int(f['ibd_test_pairs'])} pairs", ec=OKABE["verm"])
    arrow(0.24, 0.225, 0.24, 0.145)
    arrow(0.72, 0.225, 0.72, 0.145)
    ax.set_title("Participant and visit-pair flow", loc="left")
    return _save(fig, out)


def fig2(inp: Inputs, out: Path) -> list[Path]:
    c = inp.csv(C1_CONTRASTS)
    dev = c[(c["set"] == "primary_ibd") & (c["tier"] == "confirmatory") & _is_false(c["weighted_1_over_mp"])]
    t = inp.csv(T_CONTRASTS)
    t = t[(t["block"] == "primary_ibd") & _is_false(t["weighted_1_over_mp"])]
    tmap = {r["contrast"]: r for r in t.to_dict("records")}
    post_hoc_footnote(inp)
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    recs = dev.to_dict("records")
    ypos = {r["contrast"]: len(recs) - i for i, r in enumerate(recs)}
    for r in recs:
        y = ypos[r["contrast"]]
        ax.errorbar(r["delta_mae"], y + 0.12, xerr=[[r["delta_mae"] - r["ci_low"]], [r["ci_high"] - r["delta_mae"]]],
                    fmt="o", color=OKABE["blue"], capsize=3, ms=5, label="Development (95% CI)")
        ax.text(1.02, y + 0.12, f"Holm p = {pval(r['p_holm'])}", transform=ax.get_yaxis_transform(), va="center", fontsize=7)
        if r["contrast"] in tmap:
            ax.plot(tmap[r["contrast"]]["test_delta_mae"], y - 0.18, marker="D", mfc="white", mec=OKABE["verm"],
                    ms=5, ls="none", label="Test, point estimate (post hoc)")
    ax.axvline(0, color=OKABE["grey"], lw=0.8, ls="--")
    ax.set_yticks(list(ypos.values()))
    ax.set_yticklabels(list(ypos.keys()))
    ax.set_ylim(0.3, len(recs) + 0.7)
    ax.set_xlabel("Paired change in MAE, reference minus candidate (log10(FC+1) units)\nright of zero favours the candidate")
    ax.set_title("Confirmatory contrasts: microbiome arms and clinical comparators", loc="left")
    h, lab = ax.get_legend_handles_labels()
    uniq = dict(zip(lab, h))
    ax.legend(uniq.values(), uniq.keys(), loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False)
    fig.subplots_adjust(left=0.2, right=0.82, bottom=0.3)
    return _save(fig, out)


def fig3(inp: Inputs, out: Path) -> list[Path]:
    lme = inp.csv(C2_ALL)
    alpha = float(inp.json(C2_RQ2B)["alpha"])
    top = lme[lme["family"].isin(["species", "pathway"])].sort_values(["fdr_bh", "p_within"]).head(10)
    status, _ = c2_replication_status(inp.json(T_C2))
    loo = inp.csv(C2_LOO)
    prim = lme[(lme["fdr_bh"] < alpha)].sort_values("fdr_bh")
    if prim.empty:
        raise InputContractError("no primary RQ2a hit available for the leave-one-participant-out panel")
    fam0, feat0 = prim.iloc[0]["family"], prim.iloc[0]["feature"]
    loo = loo[(loo["family"] == fam0) & (loo["feature"] == feat0)].sort_values("beta_within")
    if loo.empty:
        raise InputContractError("LOO input has no rows for the primary hit")
    fig, (a, b) = plt.subplots(2, 1, figsize=(7.2, 7.4), gridspec_kw={"height_ratios": [1.5, 1]})
    recs = top.to_dict("records")
    ys = np.arange(len(recs))[::-1]
    for y, r in zip(ys, recs):
        col = OKABE["blue"] if r["family"] == "species" else OKABE["orange"]
        filled = float(r["fdr_bh"]) < alpha
        a.errorbar(r["beta_within"], y, xerr=[[r["beta_within"] - r["ci_low"]], [r["ci_high"] - r["beta_within"]]],
                   fmt="o", color=col, mfc=col if filled else "white", capsize=3, ms=5)
        a.text(1.01, y, f"FDR {num(r['fdr_bh'], 3)}", transform=a.get_yaxis_transform(), va="center", fontsize=7)
    a.axvline(0, color=OKABE["grey"], lw=0.8, ls="--")
    a.set_yticks(ys)
    a.set_yticklabels([short_feature(r["family"], r["feature"], 38) for r in recs])
    a.set_xlabel("Within-participant effect on log10(FC+1) per within-participant SD (95% CI)")
    a.set_title(f"A. Strongest within-participant associations\n(species blue, pathways orange; filled = FDR < {alpha})", loc="left")
    a.text(0.0, -0.22, f"Test replication (post hoc one-shot, N = 13): {status}.", transform=a.transAxes, fontsize=7)
    sup = loo["fdr_bh"] < alpha
    x = np.arange(len(loo))
    b.scatter(x[sup.values], loo["beta_within"].values[sup.values], color=OKABE["blue"], s=14, label=f"FDR < {alpha}")
    b.scatter(x[~sup.values], loo["beta_within"].values[~sup.values], color=OKABE["verm"], s=14, marker="s",
              label=f"FDR >= {alpha}")
    full = lme[(lme["family"] == fam0) & (lme["feature"] == feat0)].iloc[0]["beta_within"]
    b.axhline(full, color=OKABE["grey"], lw=0.8, ls="--", label="Full-sample estimate")
    b.set_xlabel("Dropped participant (ordered by estimate)")
    b.set_ylabel("Within-participant effect")
    b.set_title(f"B. Leave-one-participant-out: {short_feature(fam0, feat0)}\n"
                f"(max FDR {num(loo['fdr_bh'].max(), 3)}, min |effect| {num(loo['beta_within'].abs().min(), 3)})",
                loc="left")
    b.legend(frameon=False, loc="lower right")
    fig.subplots_adjust(left=0.40, right=0.88, hspace=0.6, bottom=0.08, top=0.92)
    return _save(fig, out)


def fig4(inp: Inputs, out: Path) -> list[Path]:
    rc = inp.csv(C3_RISK)
    rc = rc[(rc["population"] == "ibd") & (rc["group"] == "overall")].sort_values("observed_acceptance")
    if rc.empty:
        raise InputContractError("risk-coverage input has no overall IBD rows")
    gate = inp.json(C3_METRICS)["ibd"]["spearman_gate"]
    fm = inp.json(FINAL_MODEL)["model_id"]
    cal = inp.json(C3_RQ3B)["ibd"][fm]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.6))
    x = rc["observed_acceptance"].values
    a.fill_between(x, rc["mae_final_ci_low"], rc["mae_final_ci_high"], color=OKABE["blue"], alpha=0.15, lw=0)
    a.plot(x, rc["mae_final"], "o-", color=OKABE["blue"], ms=4, label=f"Final model ({fm})")
    a.plot(x, rc["mae_persistence"], "s--", color=OKABE["orange"], ms=4, label="Persistence")
    a.set_xlabel("Fraction of forecasts retained")
    a.set_ylabel("MAE, log10(FC+1)")
    a.set_title("A. Risk-coverage (development)", loc="left")
    a.text(0.02, 0.03, f"U3 abstention dropped by gate (Spearman {num(gate['spearman'], 3)})\n"
                       "curve is descriptive; 95% bootstrap band", transform=a.transAxes, fontsize=6.5, va="bottom")
    a.legend(frameon=False, loc="upper right")
    b.plot([0, 1], [0, 1], color=OKABE["grey"], lw=0.8, ls="--", label="Perfect calibration")
    for stratum, col, lab, mk in (("overall", OKABE["blue"], "All pairs", "o"),
                                  ("index_fc_lt_250", OKABE["verm"], "Index FC < 250", "s")):
        bins = pd.DataFrame(cal[stratum]["calibration_curve_10_equal_count_bins"])
        b.plot(bins["mean_predicted"], bins["observed_rate"], marker=mk, color=col, ms=4, lw=1, label=lab)
    b.set_xlabel("Predicted P(next FC >= 250 ug/g)")
    b.set_ylabel("Observed fraction (equal-count bins)")
    b.set_title("B. Calibration (development)", loc="left")
    b.set_xlim(0, 1)
    b.set_ylim(0, 1)
    b.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    return _save(fig, out)


# --------------------------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------------------------


def build_all(reports_dir: Path = DEFAULT_REPORTS, out_dir: Path = DEFAULT_OUT) -> dict:
    reports_dir, out_dir = Path(reports_dir), Path(out_dir)
    _style()
    inp = Inputs(reports_dir)
    assets: dict[str, dict] = {}
    files: list[Path] = []
    for builder in (build_table1, build_table2, build_table3, build_table4):
        mark = inp.mark()
        tbl = builder(inp)
        written = write_table(tbl, out_dir / "tables")
        files += written
        assets[tbl.key] = {"title": tbl.title, "files": [f"tables/{p.name}" for p in written],
                           "sources": inp.sources_since(mark),
                           "sections": {s.title: {"sources": s.sources} for s in tbl.sections}}
    for key, fn in (("fig1", fig1), ("fig2", fig2), ("fig3", fig3), ("fig4", fig4)):
        mark = inp.mark()
        written = fn(inp, out_dir / "figures" / key)
        files += written
        assets[key] = {"files": [f"figures/{p.name}" for p in written], "sources": inp.sources_since(mark)}
    prov = {"generated_by": "micro_trace.reporting.build_manuscript_assets",
            "sources_relative_to": "micro_trace/ (reports/...)", "assets": assets}
    (out_dir / "assets_provenance.json").write_text(json.dumps(prov, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    return prov


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reports-dir", type=Path, default=DEFAULT_REPORTS)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    ns = ap.parse_args(argv)
    prov = build_all(ns.reports_dir, ns.out_dir)
    print(f"built {len(prov['assets'])} assets into {ns.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
