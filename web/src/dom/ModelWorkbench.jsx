import { useCallback, useEffect, useMemo, useRef, useState } from "react";

const fmtFc = (v) => `${Math.round(v)} µg/g`;
const fmtPct = (v) => `${(v * 100).toFixed(1)}%`;
const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));

const PRIORITY_FEATURES = [
  "diagnosis_CD",
  "diagnosis_UC",
  "hbi",
  "sccai",
  "general_wellbeing",
  "abdominal_pain",
  "bowel_frequency",
  "antibiotics_yes",
  "immunosuppressants_yes",
  "consent_age",
  "sex_male",
];

function sortFeatures(features) {
  const rank = new Map(PRIORITY_FEATURES.map((n, i) => [n, i]));
  return [...features].sort((a, b) => {
    const ra = rank.has(a.name) ? rank.get(a.name) : 999;
    const rb = rank.has(b.name) ? rank.get(b.name) : 999;
    return ra - rb || a.name.localeCompare(b.name);
  });
}

export default function ModelWorkbench() {
  const [models, setModels] = useState([]);
  const [online, setOnline] = useState(null);
  const [mode, setMode] = useState("single"); // "single" | "compare"
  const [modelId, setModelId] = useState("LAD_AR1_horizon");

  const [fcUgG, setFcUgG] = useState(120);
  const [days, setDays] = useState(56);

  const [schemas, setSchemas] = useState({});
  const [overrides, setOverrides] = useState({});
  const [featFilter, setFeatFilter] = useState("");

  const [result, setResult] = useState(null);
  const [compareResult, setCompareResult] = useState(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState(null);

  const abortRef = useRef(null);
  const timerRef = useRef(0);

  useEffect(() => {
    let active = true;
    fetch("/api/models")
      .then((r) => {
        if (!r.ok) throw new Error(`HTTP ${r.status}`);
        return r.json();
      })
      .then((data) => {
        if (!active) return;
        const list = data.models ?? [];
        setModels(list);
        const fin = list.find((m) => m.isFinal);
        if (fin) setModelId(fin.modelId);
        setOnline(true);
      })
      .catch(() => {
        if (active) setOnline(false);
      });
    return () => { active = false; };
  }, []);

  const selectedModel = useMemo(
    () => models.find((m) => m.modelId === modelId) ?? null,
    [models, modelId]
  );

  const schemaTargetId = mode === "compare" ? "M2" : (selectedModel?.kind === "arm" ? modelId : null);

  useEffect(() => {
    if (!online || !schemaTargetId || schemas[schemaTargetId]) return;
    fetch(`/api/models/${encodeURIComponent(schemaTargetId)}`)
      .then((r) => (r.ok ? r.json() : null))
      .then((s) => {
        if (s) setSchemas((prev) => ({ ...prev, [schemaTargetId]: s }));
      })
      .catch(() => {});
  }, [online, schemaTargetId, schemas]);

  const activeSchema = schemaTargetId ? schemas[schemaTargetId] : null;
  const editableFeatures = useMemo(() => {
    const raw = activeSchema?.features ?? [];
    const filtered = raw.filter((f) => f.name !== "index_log10_fc" && f.name !== "elapsed_days");
    return sortFeatures(filtered);
  }, [activeSchema]);

  const cleanOverrides = useMemo(() => {
    if (!schemaTargetId) return {};
    const validNames = new Set(editableFeatures.map((f) => f.name));
    const out = {};
    for (const [k, v] of Object.entries(overrides)) {
      if (validNames.has(k) && Number.isFinite(v)) out[k] = v;
    }
    return out;
  }, [overrides, editableFeatures, schemaTargetId]);

  const runPrediction = useCallback(async () => {
    if (!online) return;
    abortRef.current?.abort();
    const ac = new AbortController();
    abortRef.current = ac;
    setLoading(true);
    setError(null);
    const safeFc = clamp(Number.isFinite(fcUgG) ? fcUgG : 0, 0, 9999);
    const safeDays = clamp(Math.round(Number.isFinite(days) ? days : 56), 1, 365);
    try {
      if (mode === "compare") {
        const r = await fetch("/api/predict/compare", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          signal: ac.signal,
          body: JSON.stringify({ current_fc_ug_g: safeFc, elapsed_days: safeDays, features: cleanOverrides }),
        });
        const body = await r.json();
        if (!r.ok) throw new Error(body.detail || `HTTP ${r.status}`);
        setCompareResult(body);
      } else {
        const r = await fetch("/api/predict", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          signal: ac.signal,
          body: JSON.stringify({
            model_id: modelId,
            current_fc_ug_g: safeFc,
            elapsed_days: safeDays,
            features: selectedModel?.kind === "arm" ? cleanOverrides : {},
          }),
        });
        const body = await r.json();
        if (!r.ok) throw new Error(body.detail || `HTTP ${r.status}`);
        setResult(body);
      }
    } catch (e) {
      if (e.name !== "AbortError") setError(e.message || "Prediction failed");
    } finally {
      if (!ac.signal.aborted) setLoading(false);
    }
  }, [online, mode, modelId, selectedModel, fcUgG, days, cleanOverrides]);

  useEffect(() => {
    if (!online) return;
    clearTimeout(timerRef.current);
    timerRef.current = setTimeout(runPrediction, 120);
    return () => clearTimeout(timerRef.current);
  }, [runPrediction, online]);

  const fcLogSlider = Math.log10(clamp(fcUgG, 0, 9999) + 1);
  const visibleFeatures = useMemo(() => {
    const q = featFilter.trim().toLowerCase();
    if (!q) return editableFeatures.slice(0, 12);
    return editableFeatures.filter((f) => f.name.toLowerCase().includes(q)).slice(0, 24);
  }, [editableFeatures, featFilter]);

  return (
    <div className="sim-card" data-lenis-prevent>
      <div className="mw-head">
        <h2 id="sim-h">Live ML Models</h2>
        {selectedModel && mode === "single" && (
          <span className="mw-badge">
            {selectedModel.isFinal ? "Final model" : selectedModel.kind === "baseline" ? "Baseline" : `${selectedModel.nFeatures} features`}
          </span>
        )}
      </div>
      <p className="intro">
        Run the 5 frozen IBD-development models directly from the backend: baselines (Persistence, LAD AR(1), LAD AR(1)+horizon) and regularized arms (M1 clinical, M2 clinical + taxonomy).
      </p>

      {online === false && (
        <p className="sim-note" role="alert">
          Backend offline. Start the server with <code>run-website.bat</code> or <code>uvicorn micro_trace.webapp.api:app --port 8000</code> and reload.
        </p>
      )}

      <div className="mw-tabs" role="tablist" aria-label="Prediction mode">
        <button type="button" role="tab" aria-selected={mode === "single"} onClick={() => setMode("single")}>
          Single model
        </button>
        <button type="button" role="tab" aria-selected={mode === "compare"} onClick={() => setMode("compare")}>
          Compare all 5
        </button>
      </div>

      {mode === "single" && (
        <label style={{ display: "grid", gap: 6 }}>
          Model
          <select value={modelId} onChange={(e) => setModelId(e.target.value)} disabled={!online}>
            {models.map((m) => (
              <option key={m.modelId} value={m.modelId}>
                {m.modelId}{m.isFinal ? " (Final)" : ""}{m.nFeatures ? ` · ${m.nFeatures} feat` : ""}
              </option>
            ))}
          </select>
        </label>
      )}

      <div>
        <div className="mw-num-row">
          <label htmlFor="mw-fc">Today&apos;s fecal calprotectin (µg/g)</label>
          <input
            id="mw-fc-num"
            className="mw-input num"
            type="number"
            min={0}
            max={9999}
            step={1}
            value={fcUgG}
            disabled={!online}
            onChange={(e) => setFcUgG(clamp(Number(e.target.value) || 0, 0, 9999))}
          />
        </div>
        <input
          id="mw-fc"
          type="range"
          min={0}
          max={4}
          step={0.02}
          value={fcLogSlider}
          disabled={!online}
          onChange={(e) => setFcUgG(Math.round(Math.max(0, 10 ** Number(e.target.value) - 1)))}
        />
      </div>

      <div>
        <div className="mw-num-row">
          <label htmlFor="mw-days">Days to next visit</label>
          <input
            id="mw-days-num"
            className="mw-input num"
            type="number"
            min={1}
            max={365}
            step={1}
            value={days}
            disabled={!online}
            onChange={(e) => setDays(clamp(Math.round(Number(e.target.value) || 1), 1, 365))}
          />
        </div>
        <input
          id="mw-days"
          type="range"
          min={1}
          max={365}
          step={1}
          value={days}
          disabled={!online}
          onChange={(e) => setDays(Number(e.target.value))}
        />
      </div>

      {schemaTargetId && editableFeatures.length > 0 && (
        <details className="mw-features">
          <summary>
            Optional {schemaTargetId} feature overrides ({Object.keys(cleanOverrides).length} set, {editableFeatures.length} available)
          </summary>
          <div className="mw-feat-body">
            <div className="mw-feat-bar">
              <input
                type="search"
                className="mw-input"
                placeholder="Filter features (e.g. hbi, Faecalibacterium)..."
                value={featFilter}
                onChange={(e) => setFeatFilter(e.target.value)}
              />
              {Object.keys(cleanOverrides).length > 0 && (
                <button type="button" className="gate" style={{ border: 0, cursor: "pointer" }} onClick={() => setOverrides({})}>
                  Reset
                </button>
              )}
            </div>
            <div className="mw-feat-list">
              {visibleFeatures.map((f) => {
                const hasVal = Object.prototype.hasOwnProperty.call(overrides, f.name);
                const val = hasVal ? overrides[f.name] : Number(f.defaultValue.toFixed(4));
                return (
                  <label key={f.name} className="mw-feat-item">
                    <span title={f.name}>{f.name}</span>
                    <input
                      type="number"
                      step="any"
                      className="mw-input num"
                      value={val}
                      onChange={(e) => {
                        const next = Number(e.target.value);
                        setOverrides((prev) => ({ ...prev, [f.name]: next }));
                      }}
                    />
                  </label>
                );
              })}
            </div>
          </div>
        </details>
      )}

      {error && <p className="sim-note" role="alert">{error}</p>}

      {mode === "single" && result && (
        <dl className="sim-out" aria-live="polite">
          <div className="o">
            <dt>Next-visit FC</dt>
            <dd>
              <span className="big num">{fmtFc(result.prediction.fcUgG)}</span>
              {loading && <span className="small"> · updating…</span>}
              <br />
              <span className="num">
                log10(FC+1) = {result.prediction.yHat.toFixed(3)} (Δ {result.prediction.deltaLog10 >= 0 ? "+" : ""}{result.prediction.deltaLog10.toFixed(3)})
              </span>
            </dd>
          </div>
          <div className="o">
            <dt>90% U0 interval</dt>
            <dd className="num">
              {result.interval.available ? (
                <>
                  {fmtFc(result.interval.loUgG)} to {fmtFc(result.interval.hiUgG)}
                  {result.interval.spans50and250 && <><br /><span className="small">Spans both 50 and 250 µg/g cutoffs.</span></>}
                </>
              ) : (
                <span className="small">{result.interval.reason}</span>
              )}
            </dd>
          </div>
          <div className="o">
            <dt>Flare risk</dt>
            <dd className="num">
              {result.probabilities.available ? (
                <>
                  P(FC ≥ 250) = {fmtPct(result.probabilities.fcGe250.calibrated)} · P(rise ≥ 0.30) = {fmtPct(result.probabilities.rise030.calibrated)}
                </>
              ) : (
                <span className="small">{result.probabilities.reason}</span>
              )}
            </dd>
          </div>
          {result.features && (
            <div className="o">
              <dt>Features</dt>
              <dd className="small">
                {result.features.supplied.length} supplied, {result.features.defaultedCount} defaulted to training mean
              </dd>
            </div>
          )}
        </dl>
      )}

      {mode === "compare" && compareResult && (
        <div className="mw-table-wrap" aria-live="polite">
          <table className="mw-table num">
            <thead>
              <tr>
                <th>Model</th>
                <th>Forecast</th>
                <th>90% U0</th>
                <th>P(≥250)</th>
              </tr>
            </thead>
            <tbody>
              {compareResult.models.map((m) => (
                <tr key={m.modelId}>
                  <td>{m.modelId}</td>
                  <td>{fmtFc(m.prediction.fcUgG)}</td>
                  <td>{m.interval.available ? `${Math.round(m.interval.loUgG)}–${Math.round(m.interval.hiUgG)}` : "—"}</td>
                  <td>{m.probabilities.available ? fmtPct(m.probabilities.fcGe250.calibrated) : "—"}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}

      <p id="sim-caveat" className="sim-note">
        {(result?.caveat || compareResult?.caveat) ?? "Associational research models fitted on IBD development data only. Research use only, not for clinical decisions."}
      </p>
    </div>
  );
}
