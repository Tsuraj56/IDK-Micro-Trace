"""Web layer tests: zero test-partition exposure, C3 reproduction, simulator API behaviour."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("fastapi")

ROOT = Path(__file__).resolve().parents[2]
REPORTS = ROOT / "micro_trace" / "reports"
BUNDLE = REPORTS / "webapp" / "simulator_bundle.joblib"
SITE_DATA = ROOT / "web" / "public" / "data" / "site_data.json"

pytestmark = [
    pytest.mark.requires_raw_data,
    pytest.mark.skipif(not BUNDLE.exists() or not SITE_DATA.exists(),
                       reason="run `python -m micro_trace.webapp.export` first"),
]


@pytest.fixture(scope="module")
def test_ids() -> set[str]:
    consec = pd.read_csv(REPORTS / "c1" / "c1_cohort_consecutive_0d.csv", low_memory=False)
    ids = set(consec.loc[consec["partition"] == "test", "participant_id"])
    assert len(ids) == 18
    return ids


@pytest.fixture(scope="module")
def client():
    from fastapi.testclient import TestClient
    from micro_trace.webapp.api import app
    return TestClient(app)


def test_site_data_never_contains_test_participants(test_ids):
    text = SITE_DATA.read_text(encoding="utf-8")
    leaked = [pid for pid in test_ids if pid in text]
    assert leaked == []
    site = json.loads(text)
    assert sum(site["cohort"]["testLockedByDx"].values()) == 18
    assert len(site["simulator"]["participants"]) == 75


def test_bundle_is_dev_only(test_ids):
    import joblib
    b = joblib.load(BUNDLE)
    assert set(b["pairs"]["participant_id"]).isdisjoint(test_ids)
    assert len(b["pairs"]) == 371 and len(b["bundles"]) == 5


def test_baseline_reproduces_c3_point_predictions():
    audit = json.loads((REPORTS / "webapp" / "export_audit.json").read_text(encoding="utf-8"))
    assert audit["n_rows"] == audit["c3_rows"] == 371
    assert audit["max_abs_diff_y_pred"] < 1e-9
    assert 0.88 <= audit["local_u2_coverage"] <= 0.93


def test_api_refuses_test_participants(client, test_ids):
    listed = {p["id"] for p in client.get("/api/participants").json()}
    assert listed.isdisjoint(test_ids) and len(listed) == 75
    for pid in sorted(test_ids)[:5]:
        assert client.post("/api/simulate", json={"participant_id": pid}).status_code == 404
        assert client.get(f"/api/participants/{pid}").status_code == 404


def test_simulate_baseline_matches_static_and_reacts_to_sliders(client):
    site = json.loads(SITE_DATA.read_text(encoding="utf-8"))
    part = site["simulator"]["participants"][0]
    visit = part["visits"][-1]
    base = client.post("/api/simulate", json={"participant_id": part["id"], "pair_index": visit["pairIndex"]}).json()
    assert np.isclose(base["c1"]["yHat"], visit["baseline"]["yHat"], atol=1e-4)
    assert base["c3"]["lo"] < base["c1"]["yHat"] < base["c3"]["hi"]
    assert base["c4"]["status"] == "placeholder"

    same = client.post("/api/simulate", json={"participant_id": part["id"], "pair_index": visit["pairIndex"],
                                              **visit["features"]}).json()
    assert np.isclose(same["c1"]["yHat"], base["c1"]["yHat"], atol=1e-6)

    hi_fc = client.post("/api/simulate", json={"participant_id": part["id"], "pair_index": visit["pairIndex"],
                                               "current_fc": 2.6}).json()
    lo_fc = client.post("/api/simulate", json={"participant_id": part["id"], "pair_index": visit["pairIndex"],
                                               "current_fc": 0.8}).json()
    assert hi_fc["c1"]["yHat"] > lo_fc["c1"]["yHat"]
    assert hi_fc["c3"]["gate"]["tier"] in {"accept", "caution", "abstain"}
