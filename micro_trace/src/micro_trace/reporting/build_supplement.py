"""Supplementary Table S1 (Phase 7 revision, ledger I-051), built only from committed outputs.

Sections: final-model equation, RQ1c error strata, agreement/calibration, share of intervals containing 150 ug/g,
and software versions. Also writes `reports/c1_v2/final_model_coefficients.json` from the frozen artifacts
(development fits only). Run:  python -m micro_trace.reporting.build_supplement
"""
from __future__ import annotations

import json
import sys
import tomllib
from pathlib import Path

import joblib
import numpy as np

from micro_trace.evaluation import freeze
from micro_trace.loading import safe_json_dump
from micro_trace.reporting.build_manuscript_assets import (
    DEFAULT_OUT, DEFAULT_REPORTS, InputContractError, Inputs, Table, _section, est_ci, num, write_table,
)

COEF_REL = "c1_v2/final_model_coefficients.json"
MODELS = ("Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1__nested", "M2__nested")
PACKAGES = ("numpy", "pandas", "scipy", "scikit-learn", "statsmodels", "joblib", "matplotlib", "torch")
TERMS = ("y_index", "log1p_elapsed_days", "y_index_x_log1p_elapsed_days")


def write_coefficients(reports_dir: Path) -> Path:
    """Intercept and slopes of the frozen LAD AR(1)+horizon fits, with the artifact hashes."""
    main_mod = sys.modules["__main__"]  # artifacts were pickled while `freeze` ran as __main__ (I-045)
    for name in ("FittedMember", "ProbabilityArtifact", "SigmaArtifact"):
        setattr(main_mod, name, getattr(freeze, name))
    out: dict = {"model": "LAD_AR1_horizon", "target": "next-visit log10(FC+1)", "terms": list(TERMS), "blocks": {}}
    for block in ("primary_ibd", "sensitivity_all"):
        rel = f"freeze/artifacts/{block}/LAD_AR1_horizon.joblib"
        member = joblib.load(Path(reports_dir) / rel)
        coef = np.asarray(member.model.coef_, dtype=float)
        if coef.shape != (len(TERMS),):
            raise InputContractError(f"{rel}: expected {len(TERMS)} coefficients, got {coef.shape}")
        out["blocks"][block] = {
            "intercept": float(member.model.intercept_),
            "coefficients": dict(zip(TERMS, coef.tolist())),
            "n_training_participants": len(set(member.training_participants)),
            "artifact": f"reports/{rel}",
            "artifact_sha256": freeze.sha256_file(Path(reports_dir) / rel),
        }
    path = Path(reports_dir) / COEF_REL
    safe_json_dump(out, path, indent=2)
    return path


def lock_versions(lock_path: Path) -> list[dict]:
    pk = {p["name"]: p["version"] for p in tomllib.loads(Path(lock_path).read_text(encoding="utf-8"))["package"]}
    missing = [n for n in PACKAGES if n not in pk]
    if missing:
        raise InputContractError(f"uv.lock has no entry for {missing}")
    return [{"package": n, "version": pk[n]} for n in PACKAGES]


def build_table_s1(inp: Inputs, lock_path: Path) -> Table:
    def equation():
        rows = []
        for block, b in inp.json(COEF_REL)["blocks"].items():
            row = {"fit": block, "training participants": b["n_training_participants"], "intercept": num(b["intercept"])}
            rows.append(row | {t: num(b["coefficients"][t]) for t in TERMS})
        return rows, ["y_next = intercept + sum(coefficient x term) on the log10(FC+1) scale; fitted on all development pairs."]

    def strata():
        d = inp.csv("c1_v2/analysis/c1_rq1c_strata.csv")
        d = d[d["model_id"].isin(MODELS)].sort_values(["variable", "stratum", "model_id"])
        rows = []
        for r in d.itertuples():
            est = est_ci(r.mae, r.mae_ci_low, r.mae_ci_high) if r.ci_allowed else f"{num(r.mae)} (CI withheld: <10 rule)"
            rows.append({"variable": r.variable, "stratum": r.stratum, "model": r.model_id, "pairs": r.n_pairs,
                         "participants": r.n_participants, "MAE [95% CI]": est})
        return rows, ["IBD development pairs, out of fold. Descriptive; no between-stratum test was pre-specified."]

    def agreement():
        d = inp.csv("c1_v2/analysis/c1_metrics.csv")
        d = d[(d["source"] == "primary") & (d["population"] == "ibd") & d["model_id"].isin(MODELS)].sort_values("model_id")
        rows = [{"model": r.model_id, "3-class agreement (50/250)": num(r.agree_3class),
                 "4-class agreement (50/150/250)": num(r.agree_4class),
                 "median absolute error (ug/g)": num(r.median_ae_ugg, 1), "OLS calibration slope": num(r.ols_cal_slope),
                 "OLS calibration intercept": num(r.ols_cal_intercept)} for r in d.itertuples()]
        return rows, ["IBD development pairs, out of fold."]

    def contains150():
        systems = inp.json("c3_v2/c3_metrics.json")["ibd"]["systems"]
        rows = []
        for key in ("U0|final", "U0|Persistence"):
            v = systems[key]["share_containing_150"]
            rows.append({"interval": key.replace("|", " ")} | {
                f"share containing 150 ug/g, {w}": est_ci(v[w]["value"], v[w]["ci_low"], v[w]["ci_high"])
                for w in ("visit", "participant_weighted")})
        return rows, ["IBD development pairs."]

    return Table("tableS1", "Supplementary Table S1. Final model, error strata, agreement, and software", [
        _section(inp, "Final model equation", equation),
        _section(inp, "RQ1c error by stratum", strata),
        _section(inp, "Agreement and calibration", agreement),
        _section(inp, "Intervals containing 150 ug/g", contains150),
        _section(inp, "Software versions (uv.lock)", lambda: (lock_versions(lock_path), [])),
    ], ["Development results only; no test value appears in this table."])


def build(reports_dir: Path = DEFAULT_REPORTS, out_dir: Path = DEFAULT_OUT, lock_path: Path | None = None) -> dict:
    inp = Inputs(Path(reports_dir))
    tbl = build_table_s1(inp, lock_path or Path(reports_dir).parent / "uv.lock")
    files = write_table(tbl, Path(out_dir) / "tables")
    prov = {"generated_by": "micro_trace.reporting.build_supplement", "files": [f"tables/{p.name}" for p in files],
            "sources": inp.sources_since(0)}
    (Path(out_dir) / "supplement_provenance.json").write_bytes((json.dumps(prov, indent=2, sort_keys=True) + "\n").encode())
    return prov


if __name__ == "__main__":
    write_coefficients(DEFAULT_REPORTS)
    print(build())
