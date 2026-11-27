"""Web layer tests (Phase 8): IBD-development-only exposure, pseudonymised relative-day data, frozen-final-model
simulator, strict /api/simulate validation, CORS allowlist, U0-only C3 schema."""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("fastapi")

ROOT = Path(__file__).resolve().parents[2]
REPORTS = ROOT / "micro_trace" / "reports"
BUNDLE = REPORTS / "webapp" / "simulator_bundle.joblib"
SITE_DATA = ROOT / "web" / "public" / "data" / "site_data.json"
FINAL_MODEL = REPORTS / "c1_v2" / "final_model.json"

needs_artifacts = pytest.mark.skipif(
    not BUNDLE.exists() or not SITE_DATA.exists(), reason="run `python -m micro_trace.webapp.export` first")
raw_data = pytest.mark.requires_raw_data

RAW_ID = re.compile(r"[CHMP]\d{4}")
ISO_DATE = re.compile(r"\d{4}-\d{2}-\d{2}")
PSEUDO = re.compile(r"^P\d{2}$")


# ---------------------------------------------------------------- pure unit tests (no artifacts) ----------

def test_pseudonyms_follow_sorted_original_ids():
    from micro_trace.webapp.export import pseudonymise
    m = pseudonymise(["M2026", "C3006", "H4007", "C3006"])
    assert m == {"C3006": "P01", "H4007": "P02", "M2026": "P03"}


def test_relative_days_start_at_zero_and_match_elapsed():
    from micro_trace.webapp.export import add_relative_days
    df = pd.DataFrame({
        "participant_id": ["a", "a", "b"],
        "index_date": ["2014-03-14", "2014-03-28", "2015-01-01"],
        "future_date": ["2014-03-28", "2014-04-15", "2015-01-10"],
        "elapsed_days": [14, 18, 9],
    })
    out = add_relative_days(df)
    assert out["index_day"].tolist() == [0, 14, 0]
    assert out["future_day"].tolist() == [14, 32, 9]
    df.loc[0, "elapsed_days"] = 13
    with pytest.raises(ValueError, match="elapsed_days"):
        add_relative_days(df)


def test_validate_overrides_accepts_in_bounds_values():
    from micro_trace.webapp.simulator import SLIDER_SCHEMA, validate_overrides
    out = validate_overrides({"current_fc": 1.5, "elapsed_days": 30}, SLIDER_SCHEMA)
    assert out == {"current_fc": 1.5, "elapsed_days": 30.0}
    assert validate_overrides({}, SLIDER_SCHEMA) == {}


@pytest.mark.parametrize("bad", [
    {"scfa_butyrate": 1.0},                      # unknown key (retired microbiome slider)
    {"current_fc": float("nan")},
    {"current_fc": float("inf")},
    {"elapsed_days": float("-inf")},
    {"current_fc": 4.01},
    {"current_fc": -0.01},
    {"elapsed_days": 0.5},
    {"elapsed_days": 366},
    {"current_fc": True},                        # bool is not a number here
    {"current_fc": "1.0"},
])
def test_validate_overrides_rejects(bad):
    from micro_trace.webapp.simulator import SLIDER_SCHEMA, validate_overrides
    with pytest.raises(ValueError):
        validate_overrides(bad, SLIDER_SCHEMA)


def test_cors_default_allowlist_and_env_override():
    from micro_trace.webapp.api import DEFAULT_CORS_ORIGINS, cors_origins
    assert cors_origins(None) == list(DEFAULT_CORS_ORIGINS)
    assert cors_origins("") == list(DEFAULT_CORS_ORIGINS)
    assert set(DEFAULT_CORS_ORIGINS) == {
        "http://localhost:5173", "http://127.0.0.1:5173", "http://localhost:4173", "http://127.0.0.1:4173"}
    assert cors_origins("https://a.example, https://b.example ") == ["https://a.example", "https://b.example"]
    with pytest.raises(ValueError, match="wildcard"):
        cors_origins("*")


def test_cors_preflight_follows_allowlist():
    from fastapi.testclient import TestClient
    from micro_trace.webapp.api import make_app
    c = TestClient(make_app(["http://localhost:5173"]))
    ok = c.options("/api/health", headers={"Origin": "http://localhost:5173", "Access-Control-Request-Method": "GET"})
    assert ok.headers.get("access-control-allow-origin") == "http://localhost:5173"
    bad = c.options("/api/health", headers={"Origin": "http://evil.example", "Access-Control-Request-Method": "GET"})
    assert "access-control-allow-origin" not in bad.headers


def test_simulate_rejects_bad_overrides_before_loading_anything():
    from fastapi.testclient import TestClient
    from micro_trace.webapp.api import make_app
    c = TestClient(make_app(["http://localhost:5173"]))
    for body in (
        {"participant_id": "P01", "overrides": {"scfa_butyrate": 1.0}},
        {"participant_id": "P01", "overrides": {"current_fc": 99.0}},
        {"participant_id": "P01", "overrides": {"elapsed_days": 0}},
    ):
        assert c.post("/api/simulate", json=body).status_code == 422
    raw = '{"participant_id": "P01", "overrides": {"current_fc": NaN}}'
    assert c.post("/api/simulate", content=raw, headers={"Content-Type": "application/json"}).status_code == 422
    raw = '{"participant_id": "P01", "overrides": {"elapsed_days": Infinity}}'
    assert c.post("/api/simulate", content=raw, headers={"Content-Type": "application/json"}).status_code == 422


def test_slider_schema_has_only_live_inputs_of_the_final_model():
    from micro_trace.webapp.simulator import SLIDER_SCHEMA
    assert set(SLIDER_SCHEMA) == {"current_fc", "elapsed_days"}
    assert SLIDER_SCHEMA["current_fc"]["min"] == 0.0 and SLIDER_SCHEMA["current_fc"]["max"] == 4.0
    assert SLIDER_SCHEMA["elapsed_days"]["min"] == 1 and SLIDER_SCHEMA["elapsed_days"]["max"] == 365


# ---------------------------------------------------------------- artifact tests -----------------------------

@pytest.fixture(scope="module")
def split() -> pd.DataFrame:
    return pd.read_csv(REPORTS / "c1" / "split_audit_80_20.csv",
                       usecols=["participant_id", "diagnosis", "is_ibd", "partition"])


@pytest.fixture(scope="module")
def site() -> dict:
    return json.loads(SITE_DATA.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def client():
    from fastapi.testclient import TestClient
    from micro_trace.webapp.api import make_app
    return TestClient(make_app(["http://localhost:5173"]))


@needs_artifacts
def test_site_data_has_no_raw_ids_or_calendar_dates(split):
    text = SITE_DATA.read_text(encoding="utf-8")
    assert RAW_ID.findall(text) == []
    assert ISO_DATE.findall(text) == []
    leaked = [pid for pid in split["participant_id"] if pid in text]
    assert leaked == []


@needs_artifacts
def test_site_data_is_ibd_development_only_with_count_only_test_stubs(site, split):
    ibd = split[split["is_ibd"]]
    n_dev = int(((ibd["partition"] == "dev")).sum())
    n_test = int(((ibd["partition"] == "test")).sum())
    assert (n_dev, n_test) == (56, 13)
    parts = site["simulator"]["participants"]
    assert len(parts) == 56
    assert all(PSEUDO.match(p["id"]) for p in parts)
    assert {p["dx"] for p in parts} == {"CD", "UC"}
    assert sum(len(p["visits"]) for p in parts) == 286
    threads = site["cohort"]["threads"]
    dev = [t for t in threads if t["partition"] == "dev"]
    test = [t for t in threads if t["partition"] == "test"]
    assert len(dev) == 56 and len(test) == 13 and len(threads) == 69
    assert all(set(t) == {"dx", "partition"} for t in test)
    assert sorted(t["dx"] for t in test) == ["CD"] * 8 + ["UC"] * 5
    assert {t["dx"] for t in threads} == {"CD", "UC"}
    assert "nonIBD" not in SITE_DATA.read_text(encoding="utf-8")
    c = site["counts"]
    assert (c["devParticipants"], c["devPairs"], c["devCd"], c["devUc"]) == (56, 286, 34, 22)
    assert (c["testParticipants"], c["testCd"], c["testUc"]) == (13, 8, 5)


@needs_artifacts
def test_site_data_relative_days_only(site):
    for p in site["simulator"]["participants"]:
        days = [v["indexDay"] for v in p["visits"]]
        assert days == sorted(days) and days[0] == 0
        for v in p["visits"]:
            assert isinstance(v["indexDay"], int) and isinstance(v["futureDay"], int)
            assert v["futureDay"] - v["indexDay"] == v["elapsedDays"]
            assert "indexDate" not in v and "futureDate" not in v


@needs_artifacts
def test_c3_block_is_u0_only(site):
    c3 = site["c3"]
    assert c3["conformalMode"] == "U0"
    assert len(c3["rows"]) == 286
    for r in c3["rows"]:
        assert r["u0Lo"] is not None and r["u0Hi"] is not None and r["u0Lo"] < r["u0Hi"]
        assert r["u2Lo"] is None and r["u2Hi"] is None and r["rej"] is None
        assert "indexFc" in r and "futureFc" not in r and "fc" not in r
    assert c3["riskCoverage"] == []


@needs_artifacts
def test_site_slider_schema_matches_simulator(site):
    from micro_trace.webapp.simulator import SLIDER_SCHEMA
    schema = site["simulator"]["sliderSchema"]
    assert set(schema) == set(SLIDER_SCHEMA)
    for k, s in schema.items():
        assert s["min"] == SLIDER_SCHEMA[k]["min"] and s["max"] == SLIDER_SCHEMA[k]["max"]
        assert s["min"] <= s["uiMin"] < s["uiMax"] <= s["max"]
    for p in site["simulator"]["participants"]:
        for v in p["visits"]:
            assert set(v["features"]) == set(schema)
            assert "drivers" not in v["baseline"]


@needs_artifacts
def test_bundle_is_ibd_dev_only_and_pseudonymised(split):
    import joblib
    b = joblib.load(BUNDLE)
    pairs = b["pairs"]
    assert len(pairs) == 286 and len(b["q_u0"]) == 5
    assert set(pairs["participant_id"]) == {f"P{i:02d}" for i in range(1, 57)}
    assert set(pairs["diagnosis"]) == {"CD", "UC"}
    assert not any(c in pairs.columns for c in ("index_date", "future_date", "pair_id"))
    assert b["final_model_id"] == json.loads(FINAL_MODEL.read_text(encoding="utf-8"))["model_id"]


@needs_artifacts
def test_export_audit_reproduces_c3_u0_intervals():
    audit = json.loads((REPORTS / "webapp" / "export_audit.json").read_text(encoding="utf-8"))
    assert audit["n_rows"] == audit["c3_rows"] == 286
    assert audit["max_abs_diff_y_hat"] < 1e-9
    assert audit["max_abs_diff_lower"] < 1e-9 and audit["max_abs_diff_upper"] < 1e-9
    assert audit["test_partition_status"].startswith("not loaded")


@needs_artifacts
def test_api_lists_only_pseudonymised_ibd_dev_participants(client, split):
    listed = client.get("/api/participants").json()
    assert len(listed) == 56 and all(PSEUDO.match(p["id"]) for p in listed)
    assert {p["dx"] for p in listed} == {"CD", "UC"}
    assert sum(p["nPairs"] for p in listed) == 286
    assert client.get("/api/health").json()["dev_participants"] == 56
    text = json.dumps(client.get("/api/participants/P01").json())
    assert RAW_ID.findall(text) == [] and ISO_DATE.findall(text) == []
    for pid in split["participant_id"].head(80):          # raw ids (dev, test, nonIBD) are all unknown to the API
        assert client.get(f"/api/participants/{pid}").status_code == 404
        assert client.post("/api/simulate", json={"participant_id": pid}).status_code == 404


@needs_artifacts
@raw_data
def test_simulator_equals_frozen_final_model_on_dev_pairs(client, site):
    """Independent recomputation through the C3 adapter (final_model_from_json) + per-fold q_u0 from c3_summary."""
    from micro_trace.c1.run_c1_v2 import _outer_rows, _targets, load_dev_pairs
    from micro_trace.c3.conformal import final_model_from_json
    dev = load_dev_pairs()
    y_index, y_next, _ = _targets(dev)
    elapsed = dev["elapsed_days"].to_numpy(dtype=float)
    pred = final_model_from_json(FINAL_MODEL).bind(y_index, elapsed, y_next)
    q = {r["fold"]: r["q_u0"] for r in json.loads((REPORTS / "c3_v2" / "c3_summary.json").read_text())["fold_records"]["ibd"]}
    pseudo = {pid: f"P{i + 1:02d}" for i, pid in enumerate(sorted(dev["participant_id"].unique()))}
    checked = 0
    for k in range(5):
        rows_tr, rows_va = _outer_rows(dev, k)
        yh = pred(rows_tr, rows_va)
        for j in rows_va[::13]:
            got = client.post("/api/simulate", json={"participant_id": pseudo[dev.at[j, "participant_id"]],
                                                     "pair_index": int(j)}).json()
            expect = float(yh[list(rows_va).index(j)])
            assert math.isclose(got["c1"]["yHat"], expect, abs_tol=1e-9)
            assert math.isclose(got["c3"]["lo"], expect - q[k], abs_tol=1e-9)
            assert math.isclose(got["c3"]["hi"], expect + q[k], abs_tol=1e-9)
            checked += 1
    assert checked >= 20


@needs_artifacts
def test_simulate_every_slider_is_live_and_response_has_no_flare_or_c4(client, site):
    part = site["simulator"]["participants"][0]
    visit = part["visits"][-1]
    base_req = {"participant_id": part["id"], "pair_index": visit["pairIndex"]}
    base = client.post("/api/simulate", json=base_req).json()
    assert np.isclose(base["c1"]["yHat"], visit["baseline"]["yHat"], atol=1e-6)
    assert base["c3"]["lo"] < base["c1"]["yHat"] < base["c3"]["hi"] and base["c3"]["mode"] == "U0"
    assert base["c2"] == {"drivers": None, "available": False,
                          "reason": "The final model is an autoregressive baseline on two inputs (today's calprotectin and the days to the next visit): it has no microbiome features to rank."}
    assert "c4" not in base and "gate" not in base["c3"]
    same = client.post("/api/simulate", json={**base_req, "overrides": visit["features"]}).json()
    assert np.isclose(same["c1"]["yHat"], base["c1"]["yHat"], atol=1e-9)
    schema = site["simulator"]["sliderSchema"]
    for key, s in schema.items():
        lo = client.post("/api/simulate", json={**base_req, "overrides": {key: s["uiMin"]}}).json()
        hi = client.post("/api/simulate", json={**base_req, "overrides": {key: s["uiMax"]}}).json()
        assert not np.isclose(lo["c1"]["yHat"], hi["c1"]["yHat"], atol=1e-6), f"dead slider {key}"
    hi_fc = client.post("/api/simulate", json={**base_req, "overrides": {"current_fc": 2.6}}).json()
    lo_fc = client.post("/api/simulate", json={**base_req, "overrides": {"current_fc": 0.8}}).json()
    assert hi_fc["c1"]["yHat"] > lo_fc["c1"]["yHat"]


@needs_artifacts
def test_simulate_rejects_pair_of_another_participant(client, site):
    a, b = site["simulator"]["participants"][:2]
    r = client.post("/api/simulate", json={"participant_id": a["id"], "pair_index": b["visits"][0]["pairIndex"]})
    assert r.status_code == 400


# ---------------------------------------------------------------- ML model & frontend serving tests ----------

FREEZE_RECORD = REPORTS / "freeze" / "freeze_record.json"
needs_freeze = pytest.mark.skipif(not FREEZE_RECORD.exists(), reason="frozen models not found in reports/freeze")


@needs_freeze
def test_models_endpoint_lists_all_five_frozen_models(client):
    res = client.get("/api/models")
    assert res.status_code == 200
    models = res.json()["models"]
    ids = [m["modelId"] for m in models]
    assert ids == ["Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1", "M2"]
    by_id = {m["modelId"]: m for m in models}
    assert by_id["LAD_AR1_horizon"]["isFinal"] is True
    assert by_id["LAD_AR1_horizon"]["hasU0Interval"] is True
    assert by_id["LAD_AR1_horizon"]["hasPlattProbabilities"] is True
    assert by_id["M1"]["nFeatures"] == 30
    assert by_id["M2"]["nFeatures"] == 156


@needs_freeze
def test_model_schema_returns_features_for_arms_and_404_for_unknown(client):
    m1 = client.get("/api/models/M1")
    assert m1.status_code == 200
    assert len(m1.json()["features"]) == 30

    m2 = client.get("/api/models/M2")
    assert m2.status_code == 200
    assert len(m2.json()["features"]) == 156

    assert client.get("/api/models/NONEXISTENT").status_code == 404


@needs_freeze
def test_predict_works_for_all_models_and_both_fc_scales(client):
    for mid in ("Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1", "M2"):
        r = client.post("/api/predict", json={"model_id": mid, "current_fc": 1.0, "elapsed_days": 56.0})
        assert r.status_code == 200, mid
        body = r.json()
        assert body["modelId"] == mid
        assert math.isfinite(body["prediction"]["yHat"])
        assert math.isfinite(body["prediction"]["fcUgG"])

    # current_fc=1.0 log10(FC+1) == current_fc_ug_g=9.0 ug/g
    r_log = client.post("/api/predict", json={"model_id": "LAD_AR1_horizon", "current_fc": 1.0, "elapsed_days": 42}).json()
    r_ugg = client.post("/api/predict", json={"model_id": "LAD_AR1_horizon", "current_fc_ug_g": 9.0, "elapsed_days": 42}).json()
    assert math.isclose(r_log["prediction"]["yHat"], r_ugg["prediction"]["yHat"], abs_tol=1e-9)
    assert r_log["interval"]["available"] is True
    assert r_log["interval"]["lo"] < r_log["prediction"]["yHat"] < r_log["interval"]["hi"]
    assert r_log["probabilities"]["available"] is True
    assert 0.0 < r_log["probabilities"]["fcGe250"]["calibrated"] < 1.0
    assert 0.0 < r_log["probabilities"]["rise030"]["calibrated"] < 1.0

    # M1 responds to clinical feature overrides
    m1_a = client.post("/api/predict", json={"model_id": "M1", "current_fc": 2.0, "elapsed_days": 56, "features": {"general_wellbeing": 0.0}}).json()
    m1_b = client.post("/api/predict", json={"model_id": "M1", "current_fc": 2.0, "elapsed_days": 56, "features": {"general_wellbeing": 4.0}}).json()
    assert not math.isclose(m1_a["prediction"]["yHat"], m1_b["prediction"]["yHat"], abs_tol=1e-9)


@needs_freeze
def test_predict_validation_and_compare_endpoint(client):
    # Invalid inputs -> 422
    for bad in (
        {"model_id": "LAD_AR1_horizon", "elapsed_days": 56},  # missing FC
        {"model_id": "LAD_AR1_horizon", "current_fc": 1.0, "current_fc_ug_g": 9.0, "elapsed_days": 56},  # both
        {"model_id": "LAD_AR1_horizon", "current_fc": 4.5, "elapsed_days": 56},  # out of bounds
        {"model_id": "LAD_AR1_horizon", "current_fc": 1.0, "elapsed_days": 0},   # out of bounds
        {"model_id": "LAD_AR1_horizon", "current_fc": 1.0, "elapsed_days": 56, "features": {"hbi": 2.0}},  # baseline w/ features
        {"model_id": "M1", "current_fc": 1.0, "elapsed_days": 56, "features": {"unknown_col": 1.0}},
    ):
        assert client.post("/api/predict", json=bad).status_code == 422

    assert client.post("/api/predict", json={"model_id": "NOPE", "current_fc": 1.0, "elapsed_days": 56}).status_code == 404

    cmp_res = client.post("/api/predict/compare", json={"current_fc_ug_g": 120.0, "elapsed_days": 56, "features": {"hbi": 3.0}})
    assert cmp_res.status_code == 200
    cmp_body = cmp_res.json()
    assert [m["modelId"] for m in cmp_body["models"]] == ["Persistence", "LAD_AR1", "LAD_AR1_horizon", "M1", "M2"]


def test_static_frontend_serving_and_api_404_isolation(tmp_path):
    from fastapi.testclient import TestClient
    from micro_trace.webapp.api import make_app

    (tmp_path / "assets").mkdir()
    (tmp_path / "index.html").write_text("<html><body>MICRO-TRACE</body></html>", encoding="utf-8")
    (tmp_path / "assets" / "app.js").write_text("console.log('ok');", encoding="utf-8")

    c = TestClient(make_app(["http://localhost:5173"], dist_dir=tmp_path))
    root = c.get("/")
    assert root.status_code == 200
    assert "MICRO-TRACE" in root.text

    asset = c.get("/assets/app.js")
    assert asset.status_code == 200
    assert "immutable" in asset.headers.get("cache-control", "")

    spa = c.get("/chapters/c3")
    assert spa.status_code == 200
    assert "MICRO-TRACE" in spa.text

    missing_api = c.get("/api/does-not-exist")
    assert missing_api.status_code == 404
    assert missing_api.headers["content-type"].startswith("application/json")

    traversal = c.get("/../secret.txt")
    assert traversal.status_code in (200, 404)
    assert "secret" not in traversal.text
