import { useEffect, useMemo, useRef, useState } from "react";
import { ui, useUI } from "../world/store";
import { log2fc } from "../world/data";
import { simulator as copy } from "../content/story";

const fmtFc = (v) => `${Math.round(v)} µg/g`;
const LOG10_50 = Math.log10(51), LOG10_250 = Math.log10(251);
const fmtSlider = (k, v) => (k === "current_fc" ? fmtFc(log2fc(v)) : `${Math.round(v)} days`);
const DRIVERS_OFF = { drivers: null, available: false, reason: "The final model is an autoregressive baseline on two inputs (today's calprotectin and the days to the next visit): it has no microbiome features to rank." };

/* Static baseline in the API's response shape, used before the API answers or when it is offline. */
function baselineFrom(visit, pid) {
  const b = visit.baseline;
  return { participantId: pid, pairIndex: visit.pairIndex, offline: true,
    c1: { yHat: b.yHat, fcUgG: log2fc(b.yHat), observedFutureLog: Math.log10(visit.futureFc + 1), elapsedDays: visit.elapsedDays },
    c2: DRIVERS_OFF,
    c3: { mode: "U0", lo: b.lo, hi: b.hi, loUgG: log2fc(b.lo), hiUgG: log2fc(b.hi), spans50and250: b.lo <= LOG10_50 && b.hi >= LOG10_250 } };
}

export default function Simulator({ site }) {
  const pid = useUI((s) => s.simParticipant);
  const sim = useUI((s) => s.sim);
  const parts = site.simulator.participants;
  const schema = site.simulator.sliderSchema;
  const part = parts.find((p) => p.id === pid) ?? parts[0];
  const [visitIdx, setVisitIdx] = useState(part.visits.length - 1);
  const visit = part.visits[Math.min(visitIdx, part.visits.length - 1)];
  const [vals, setVals] = useState(visit.features);
  const [online, setOnline] = useState(null);
  const abortRef = useRef(null);
  const timer = useRef(0);

  useEffect(() => { fetch("/api/health").then((r) => setOnline(r.ok)).catch(() => setOnline(false)); }, []);
  useEffect(() => { setVisitIdx(part.visits.length - 1); }, [part.id]);
  useEffect(() => { setVals(visit.features); ui.set({ sim: baselineFrom(visit, part.id) }); }, [visit, part.id]);

  useEffect(() => {
    if (!online) return;
    clearTimeout(timer.current);
    timer.current = setTimeout(async () => {
      abortRef.current?.abort(); const ac = new AbortController(); abortRef.current = ac;
      try {
        const r = await fetch("/api/simulate", { method: "POST", headers: { "Content-Type": "application/json" }, signal: ac.signal,
          body: JSON.stringify({ participant_id: part.id, pair_index: visit.pairIndex, overrides: vals }) });
        if (r.ok) ui.set({ sim: await r.json() });
      } catch (e) { if (e.name !== "AbortError") setOnline(false); }
    }, 110);
    return () => clearTimeout(timer.current);
  }, [vals, online, part.id, visit.pairIndex]);

  const sorted = useMemo(() => [...parts].sort((a, b) => a.dx.localeCompare(b.dx) || a.id.localeCompare(b.id)), [parts]);
  const show = sim && sim.participantId === part.id ? sim : baselineFrom(visit, part.id);
  const drivers = show.c2 ?? DRIVERS_OFF;

  return (
    <div className="sim-card" data-lenis-prevent>
      <h2 id="sim-h">{copy.heading}</h2>
      <p className="intro">{copy.intro}</p>
      <div className="pickers">
        <label style={{ display: "grid", gap: 6 }}>Participant
          <select value={part.id} onChange={(e) => ui.set({ simParticipant: e.target.value })}>
            {sorted.map((p) => <option key={p.id} value={p.id}>{p.id} · {p.dx}</option>)}
          </select>
        </label>
        <label style={{ display: "grid", gap: 6 }}>Visit
          <select value={visitIdx} onChange={(e) => setVisitIdx(Number(e.target.value))}>
            {part.visits.map((v, i) => <option key={v.pairIndex} value={i}>Day {v.indexDay} · next in {v.elapsedDays} d</option>)}
          </select>
        </label>
      </div>

      {Object.entries(schema).map(([k, s]) => {
        const v = vals[k];
        const lo = Math.min(s.uiMin, visit.features[k]), hi = Math.max(s.uiMax, visit.features[k]);
        return (
          <div key={k}>
            <label htmlFor={`s-${k}`}><span>{s.label}</span><span className="num">{fmtSlider(k, v)}</span></label>
            <input id={`s-${k}`} type="range" min={Math.max(s.min, lo)} max={Math.min(s.max, hi)} step={k === "elapsed_days" ? 1 : (hi - lo) / 200}
              value={v} disabled={!online} aria-describedby="sim-caveat" onChange={(e) => setVals((st) => ({ ...st, [k]: Number(e.target.value) }))} />
          </div>
        );
      })}
      <button type="button" className="gate" style={{ justifySelf: "start", border: 0, cursor: "pointer" }} onClick={() => setVals(visit.features)}>Reset to measured values</button>

      <dl className="sim-out" aria-live="polite">
        <div className="o"><dt>{copy.outputs.c1}</dt><dd><span className="big num">{fmtFc(show.c1.fcUgG)}</span><br /><span className="num">log10(FC+1) = {show.c1.yHat.toFixed(3)}; measured next visit {fmtFc(log2fc(show.c1.observedFutureLog))}</span></dd></div>
        <div className="o"><dt>{copy.outputs.c3}</dt><dd className="num">{fmtFc(show.c3.loUgG)} to {fmtFc(show.c3.hiUgG)}{show.c3.spans50and250 && <><br /><span className="small">{copy.spans}</span></>}</dd></div>
        {drivers.available && drivers.drivers && (
          <div className="o"><dt>{copy.outputs.c2}</dt><dd><ul className="drivers">{drivers.drivers.slice(0, 4).map((d) => <li key={d.feature}><span>{d.label}</span><span className="num">{d.contribution.toFixed(3)}</span></li>)}</ul></dd></div>
        )}
      </dl>
      {!drivers.available && <p className="sim-note">{drivers.reason}</p>}
      <p id="sim-caveat" className="sim-note">{online === false ? copy.offline + " " : ""}{copy.caveat}</p>
    </div>
  );
}
