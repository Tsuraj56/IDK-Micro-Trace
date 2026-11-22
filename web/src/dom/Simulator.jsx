import { useEffect, useMemo, useRef, useState } from "react";
import { ui, useUI } from "../world/store";
import { log2fc } from "../world/data";
import { simulator as copy } from "../content/story";

const SLIDERS = ["scfa_butyrate", "pathobiont", "butanoate_pathways", "current_fc"];
const fmtFc = (v) => `${Math.round(v)} µg/g`;
const signed = (v, d = 2) => `${v < 0 ? "−" : ""}${Math.abs(v).toFixed(d)}`; // true minus: the face's hyphen is too thin to read as a sign
const GATE = { accept: "Accept", caution: "Caution", abstain: "Abstain" };

/* Static baseline in the API's response shape, used before the API answers or when it is offline. */
function baselineFrom(visit, pid) {
  const b = visit.baseline;
  return { participantId: pid, pairIndex: visit.pairIndex, offline: true,
    c1: { yHat: b.yHat, fcUgG: log2fc(b.yHat), observedFutureLog: Math.log10(visit.futureFc + 1), elapsedDays: visit.elapsedDays },
    c2: { drivers: b.drivers.map((d) => ({ ...d, label: d.feature.replaceAll("_", " ") })) },
    c3: { lo: b.lo, hi: b.hi, loUgG: log2fc(b.lo), hiUgG: log2fc(b.hi), gate: { tier: b.gate, label: GATE[b.gate] } } };
}

export default function Simulator({ site }) {
  const pid = useUI((s) => s.simParticipant);
  const sim = useUI((s) => s.sim);
  const parts = site.simulator.participants;
  const ranges = site.simulator.sliderRanges;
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
          body: JSON.stringify({ participant_id: part.id, pair_index: visit.pairIndex, ...vals }) });
        if (r.ok) ui.set({ sim: await r.json() });
      } catch (e) { if (e.name !== "AbortError") setOnline(false); }
    }, 110);
    return () => clearTimeout(timer.current);
  }, [vals, online, part.id, visit.pairIndex]);

  const sorted = useMemo(() => [...parts].sort((a, b) => a.dx.localeCompare(b.dx) || a.id.localeCompare(b.id)), [parts]);
  const show = sim && sim.participantId === part.id ? sim : baselineFrom(visit, part.id);
  const gate = show.c3.gate;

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
            {part.visits.map((v, i) => <option key={v.pairIndex} value={i}>{v.indexDate} · next in {v.elapsedDays} d</option>)}
          </select>
        </label>
      </div>

      {SLIDERS.map((k) => {
        const r = ranges[k];
        const v = vals[k];
        const lo = Math.min(r.min, visit.features[k]), hi = Math.max(r.max, visit.features[k]);
        return (
          <div key={k}>
            <label htmlFor={`s-${k}`}><span>{copy.sliders[k]}</span><span className="num">{k === "current_fc" ? fmtFc(log2fc(v)) : `log10 ${signed(v)}`}</span></label>
            <input id={`s-${k}`} type="range" min={lo} max={hi} step={(hi - lo) / 200} value={v} disabled={!online}
              aria-describedby="sim-caveat" onChange={(e) => setVals((s) => ({ ...s, [k]: Number(e.target.value) }))} />
          </div>
        );
      })}
      <button type="button" className="gate" style={{ justifySelf: "start", border: 0, cursor: "pointer" }} onClick={() => setVals(visit.features)}>Reset to measured values</button>

      <dl className="sim-out" aria-live="polite">
        <div className="o"><dt>{copy.outputs.c1}</dt><dd><span className="big num">{fmtFc(show.c1.fcUgG)}</span><br /><span className="num">log10(FC+1) = {show.c1.yHat.toFixed(3)}; measured next visit {fmtFc(log2fc(show.c1.observedFutureLog))}</span></dd></div>
        <div className="o"><dt>{copy.outputs.c3}</dt><dd className="num">{fmtFc(show.c3.loUgG)} to {fmtFc(show.c3.hiUgG)} <span className="gate" data-tier={gate.tier}>{GATE[gate.tier] ?? gate.tier}</span></dd></div>
        <div className="o"><dt>{copy.outputs.c2}</dt><dd><ul className="drivers">{show.c2.drivers.slice(0, 4).map((d) => <li key={d.feature}><span>{d.label}</span><span className="num">{d.contribution > 0 ? "+" : ""}{signed(d.contribution, 3)}</span></li>)}</ul></dd></div>
        <div className="o c4"><dt>{copy.outputs.c4}</dt><dd>{copy.c4Placeholder}<ul>{copy.c4Planned.map((x) => <li key={x}>{x}</li>)}</ul></dd></div>
      </dl>
      <p id="sim-caveat" className="sim-note">{online === false ? copy.offline + " " : ""}{copy.caveat}</p>
    </div>
  );
}
