from __future__ import annotations

import json

import pandas as pd
import pytest

from micro_trace.reporting import build_supplement as bs
from micro_trace.reporting.build_manuscript_assets import InputContractError


@pytest.fixture
def root(tmp_path):
    r = tmp_path / "reports"
    (r / "c1_v2/analysis").mkdir(parents=True)
    (r / "c3_v2").mkdir()
    coef = {"intercept": 1.0, "coefficients": dict(zip(bs.TERMS, [0.5, -0.2, 0.1])), "n_training_participants": 3}
    (r / bs.COEF_REL).write_text(json.dumps({"blocks": {"primary_ibd": coef}}))
    base = {"variable": "site", "model_id": "LAD_AR1", "n_pairs": 5, "mae_ci_low": 0.1, "mae_ci_high": 0.3, "mae_w": 0.2}
    pd.DataFrame([
        base | {"stratum": "big", "n_participants": 12, "mae": 0.25, "ci_allowed": True},
        base | {"stratum": "small", "n_participants": 3, "mae": 0.41, "ci_allowed": False},
        base | {"stratum": "big", "model_id": "M5__nested", "n_participants": 12, "mae": 0.9, "ci_allowed": True},
    ]).to_csv(r / "c1_v2/analysis/c1_rq1c_strata.csv", index=False)
    m = {"model_id": "LAD_AR1", "agree_3class": 0.6, "agree_4class": 0.5, "median_ae_ugg": 30.0,
         "ols_cal_slope": 0.7, "ols_cal_intercept": 0.4}
    pd.DataFrame([m | {"source": "primary", "population": "ibd"},
                  m | {"source": "primary", "population": "all", "agree_3class": 0.9}]
                 ).to_csv(r / "c1_v2/analysis/c1_metrics.csv", index=False)
    e = {"value": 0.8, "ci_low": 0.7, "ci_high": 0.9}
    s = {"share_containing_150": {"visit": e, "participant_weighted": e}}
    (r / "c3_v2/c3_metrics.json").write_text(json.dumps({"ibd": {"systems": {"U0|final": s, "U0|Persistence": s}}}))
    (tmp_path / "uv.lock").write_text("\n".join(f'[[package]]\nname = "{p}"\nversion = "1.0"' for p in bs.PACKAGES))
    return r


def test_values_come_from_inputs_and_small_strata_lose_their_ci(root, tmp_path):
    bs.build(root, tmp_path / "out")
    md = (tmp_path / "out/tables/tableS1.md").read_text(encoding="utf-8")
    assert "0.4100 (CI withheld: <10 rule)" in md and "0.2500 [0.1000, 0.3000]" in md
    assert "M5__nested" not in md and "| 0.9000 |" not in md  # unlisted model and other population excluded
    first = (tmp_path / "out/tables/tableS1.csv").read_bytes()
    bs.build(root, tmp_path / "out")
    assert (tmp_path / "out/tables/tableS1.csv").read_bytes() == first


def test_missing_input_and_missing_package_raise(root, tmp_path):
    (tmp_path / "uv.lock").write_text('[[package]]\nname = "numpy"\nversion = "1"')
    with pytest.raises(InputContractError):
        bs.build(root, tmp_path / "out")
    (root / "c3_v2/c3_metrics.json").unlink()
    with pytest.raises(FileNotFoundError):
        bs.build(root, tmp_path / "out")
