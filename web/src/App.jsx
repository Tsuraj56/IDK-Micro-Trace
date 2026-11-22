import { Component, lazy, Suspense, useCallback, useEffect, useMemo, useRef, useState } from "react";
import Lenis from "lenis";
import { gsap } from "gsap";
import { ScrollTrigger } from "gsap/ScrollTrigger";
import { createScrollConductor } from "./world/conductor";
import { chapters, NAV_RANGES } from "./world/chapters";
import { rig, ui, useUI, motionPref } from "./world/store";
import { loop } from "./world/loop";
import { initQuality, sampleFrame } from "./world/quality";
import { loadSiteData, coverage, acceptance } from "./world/data";
import * as copy from "./content/story";
import Simulator from "./dom/Simulator";

const World = lazy(() => import("./world/World"));
gsap.registerPlugin(ScrollTrigger);

const hasWebGL = () => { try { const c = document.createElement("canvas"); return !!(c.getContext("webgl2") || c.getContext("webgl")); } catch { return false; } };

class WorldBoundary extends Component {
  state = { failed: false };
  static getDerivedStateFromError() { return { failed: true }; }
  render() { return this.state.failed ? <Poster /> : this.props.children; }
}
const Poster = () => <div className="poster"><p className="lead">The 3D world could not start on this device. The full story continues below.</p></div>;

function Loader({ ready }) {
  const progress = useUI((s) => s.progress ?? 0); // reported from inside the lazy World chunk
  return <div className="loader" data-done={ready} aria-live="polite">{ready ? "Ready" : `Loading the gut, ${Math.round(progress)}%`}</div>;
}

let lenisInstance = null;
function goTo(id) {
  return (e) => {
    e.preventDefault();
    const el = document.getElementById(id);
    if (!el) return;
    if (lenisInstance) lenisInstance.scrollTo(el, { duration: 1.8, easing: (t) => 1 - Math.pow(1 - t, 4) }); else el.scrollIntoView();
  };
}

/* only the nav listens to the chapter, so a chapter change re-renders four links, not the page */
function Nav() {
  const chapter = useUI((s) => s.chapter);
  return (
    <nav className="topnav" aria-label="Chapters">
      {copy.nav.map((n) => {
        const [a, b] = NAV_RANGES[n.id];
        return <a key={n.id} href={`#${n.id}`} onClick={goTo(n.id)} className={n.id === "simulator" ? "keep" : ""} aria-current={chapter >= a && chapter <= b}>{n.label}</a>;
      })}
    </nav>
  );
}

/* explicit motion choice; reloading re-initialises scroll, camera and reveals in the chosen mode */
function MotionToggle() {
  const reduced = motionPref.get() === "reduced";
  return (
    <button type="button" className="motion-toggle" aria-pressed={reduced}
      onClick={() => { motionPref.set(reduced ? "full" : "reduced"); location.reload(); }}>
      {reduced ? "Motion off" : "Reduce motion"}
    </button>
  );
}

export default function App() {
  const [site, setSite] = useState(null);
  const [ready, setReady] = useState(false);
  const [webgl] = useState(hasWebGL);
  const onReady = useCallback(() => setReady(true), []);

  useEffect(() => { loadSiteData().then((d) => { setSite(d); ui.set({ simParticipant: d.featured?.id ?? null }); }).catch(console.error); }, []);

  // pointer parallax from the window (the DOM sits above the canvas)
  useEffect(() => {
    const onMove = (e) => { rig.pointer.x = (e.clientX / innerWidth) * 2 - 1; rig.pointer.y = -(e.clientY / innerHeight) * 2 + 1; };
    addEventListener("pointermove", onMove, { passive: true });
    return () => removeEventListener("pointermove", onMove);
  }, []);

  // one frame loop: Lenis -> conductor -> quality sample -> R3F render
  useEffect(() => {
    if (!site) return;
    // "Reduce motion" (explicit, top bar) snaps between chapters; the OS preference alone keeps the scroll-driven
    // camera continuous and only removes self-running motion (see store.js)
    const pref = motionPref.get();
    const reduce = pref === "reduced";
    rig.reduceMotion = reduce;
    rig.calm = reduce || (pref !== "full" && matchMedia("(prefers-reduced-motion: reduce)").matches);
    document.documentElement.classList.toggle("motion-snap", reduce);
    initQuality({ mobile: innerWidth < 760 || matchMedia("(pointer: coarse)").matches });
    document.documentElement.classList.add("has-motion");
    let lenis = null;
    if (!reduce) {
      lenis = new Lenis({ lerp: 0.085, smoothWheel: true, wheelMultiplier: 1, touchMultiplier: 1.1, anchors: true, autoRaf: false });
      lenis.on("scroll", ScrollTrigger.update);
      lenisInstance = lenis;
    }
    const sections = document.querySelectorAll("[data-cam]");
    if (sections.length !== chapters.length) console.warn(`chapters ${chapters.length} != sections ${sections.length}`);
    const conductor = createScrollConductor({
      sections, damping: 11, reducedMotion: reduce,
      getScrollY: () => (lenis ? lenis.animatedScroll : scrollY),
      onUpdate: (s) => { rig.exact = s.exact; rig.smooth = s.smooth; rig.index = s.index; rig.direction = s.direction; },
      onChapterChange: (i) => {
        const c = chapters[i]; const patch = { chapter: i };
        if (c.subtype) patch.subtype = c.subtype;
        if (c.uMode) patch.uMode = c.uMode;
        if (c.u3 !== undefined) patch.u3 = c.u3;
        if (c.safety) patch.safety = c.safety;
        ui.set(patch);
      },
    });
    const tick = (time, deltaMs) => {
      lenis?.raf(time * 1000);
      conductor.update(deltaMs / 1000);
      sampleFrame(deltaMs);
      loop.advance?.(time);
    };
    gsap.ticker.add(tick);
    gsap.ticker.lagSmoothing(0);

    const ctx = gsap.context(() => {
      if (reduce) { gsap.set("[data-reveal]", { autoAlpha: 1 }); return; }
      gsap.utils.toArray("[data-reveal-group]").forEach((group) => {
        const items = group.querySelectorAll("[data-reveal]");
        gsap.fromTo(items, { y: 24, autoAlpha: 0 }, { y: 0, autoAlpha: 1, duration: 0.95, ease: "power3.out", stagger: 0.07,
          scrollTrigger: { trigger: group, start: "top 85%", once: true } });
      });
      // the white "proof" field fades up from the dark ground and back down, instead of a hard edge either side
      const dark = { backgroundColor: "#0d060b", color: "#ffffff", "--field-2-muted": "#b3a6af" };
      const light = { backgroundColor: "#ffffff", color: "#101421", "--field-2-muted": "#5c6070" };
      gsap.timeline({ scrollTrigger: { trigger: ".proof", start: "top bottom", end: "bottom top", scrub: 0.8 } })
        .fromTo(".proof", dark, { ...light, duration: 0.38, ease: "none" })
        .to(".proof", { ...light, duration: 0.24 })
        .to(".proof", { ...dark, duration: 0.38, ease: "none" });
      // signature move: the world opens like a shutter, the picture settling from 1.12 to rest
      gsap.fromTo(".stage", { clipPath: "inset(0 0 100% 0)" }, { clipPath: "inset(0 0 0% 0)", duration: 1.15, ease: "expo.out", delay: 0.15 });
      gsap.fromTo(".hero h1", { yPercent: 40, autoAlpha: 0 }, { yPercent: 0, autoAlpha: 1, duration: 1.1, ease: "power4.out", delay: 0.55 });
      gsap.fromTo(".hero-copy > *:not(h1)", { y: 20, autoAlpha: 0 }, { y: 0, autoAlpha: 1, duration: 0.9, ease: "power4.out", delay: 0.85, stagger: 0.08 });
    });
    document.fonts?.ready.then(() => { conductor.measure(); ScrollTrigger.refresh(); });
    conductor.start();
    return () => { gsap.ticker.remove(tick); conductor.stop(); ctx.revert(); lenis?.destroy(); lenisInstance = null; };
  }, [site]);

  return (
    <>
      <div className="stage" aria-hidden="true">
        {webgl ? (
          <WorldBoundary><Suspense fallback={null}>{site && <World onReady={onReady} />}</Suspense></WorldBoundary>
        ) : <Poster />}
      </div>
      <Loader ready={ready} />

      <header className="topbar">
        <a className="wordmark" href="#top" onClick={goTo("top")}>MICRO-TRACE</a>
        <Nav />
        <MotionToggle />
      </header>

      <main>
        <Hero />
        <Cohort />
        <Data />
        <Locked />
        <Forecast />
        <Board />
        <Discovery />
        {site && <Safety rows={site.c3.rows} />}
        <Proof />
        <section id="simulator" data-cam className="sim" aria-labelledby="sim-h">
          {site && <Simulator site={site} />}
        </section>
        <Footer />
      </main>
    </>
  );
}

const Figures = ({ items, two }) => (
  <dl className={`figures num${two ? " two" : ""}`} data-reveal>{items.map((f) => <div key={f.label}><dt>{f.value}</dt><dd>{f.label}</dd></div>)}</dl>
);

function Hero() {
  return (
    <section id="top" data-cam className="hero">
      <div />
      <div className="hero-copy">
        <p className="lead scrim">{copy.hero.line}</p>
        <a className="btn" href="#simulator" onClick={goTo("simulator")}>{copy.hero.action}</a>
        <h1 style={{ gridColumn: "1 / -1" }}>{copy.hero.title}</h1>
      </div>
    </section>
  );
}

function Cohort() {
  const c = copy.cohort;
  return (
    <section id="cohort" data-cam className="split" aria-labelledby="cohort-h">
      <div className="col scrim" data-reveal-group>
        <h2 id="cohort-h" className="head" data-reveal>{c.heading}</h2>
        <p className="lead" data-reveal style={{ maxWidth: "40ch" }}>{c.body}</p>
        <Figures items={c.figures} />
        <Figures items={c.visits} two />
        <p className="small" data-reveal>{c.extra}</p>
        <p className="legend" data-reveal>
          <span style={{ "--c": "#ff488b" }}>{c.legend.CD}</span><span style={{ "--c": "#f6d7de" }}>{c.legend.UC}</span><span style={{ "--c": "#8a6f80" }}>{c.legend.nonIBD}</span>
        </p>
      </div>
    </section>
  );
}

function Data() {
  const d = copy.data;
  return (
    <section data-cam className="split right" aria-labelledby="data-h">
      <div className="col scrim" data-reveal-group>
        <h2 id="data-h" className="head" data-reveal>{d.heading}</h2>
        <p className="lead" data-reveal style={{ maxWidth: "42ch" }}>{d.body}</p>
        <Figures items={d.figures} />
        <div data-reveal>
          <h3 className="sub">{d.guildsTitle}</h3>
          <ul className="guilds">{d.guilds.map(([name, n]) => <li key={name}><span>{name}</span><span className="num">{n}</span></li>)}</ul>
        </div>
        <p className="small" data-reveal>{d.note}</p>
      </div>
    </section>
  );
}

function Locked() {
  const l = copy.locked;
  return (
    <section data-cam className="split" aria-labelledby="locked-h">
      <div className="col scrim" data-reveal-group>
        <h2 id="locked-h" className="head" data-reveal>{l.heading}</h2>
        <p className="lead" data-reveal style={{ maxWidth: "40ch" }}>{l.body}</p>
        <Figures items={l.figures} two />
        <p className="small" data-reveal>{l.note}</p>
        <p className="legend" data-reveal><span style={{ "--c": "#d4dbf2" }}>Locked test participants: no values shown</span></p>
      </div>
    </section>
  );
}

function Forecast() {
  const f = copy.forecast;
  return (
    <div id="forecast">
      {f.steps.map((s, i) => (
        <section key={s.verb} data-cam className="verb-panel" aria-labelledby={`verb-${i}`}>
          <div className="verb-track"><h2 id={`verb-${i}`} className="verb">{s.verb}</h2></div>
          <div className="verb-copy scrim" data-reveal-group>
            <p className="lead" data-reveal>{s.body}</p>
            {i === f.steps.length - 1 && (
              <p className="legend" data-reveal>
                <span style={{ "--c": "#ffffff" }}>{f.legend.observed}</span><span style={{ "--c": "#9a8f97" }}>{f.legend.persistence}</span><span style={{ "--c": "#ff488b" }}>{f.legend.model}</span>
              </p>
            )}
          </div>
          {s.figure && <dl className="verb-figure num scrim"><dt>{s.figure.value}</dt><dd>{s.figure.label}</dd></dl>}
        </section>
      ))}
    </div>
  );
}

/* C1 scoreboard: the ranked list is the accessible version of the pillars standing in the 3D crypt plain */
function Board() {
  const b = copy.board;
  return (
    <section data-cam className="board" aria-labelledby="board-h">
      <div className="board-copy scrim" data-reveal-group>
        <h2 id="board-h" className="head" data-reveal>{b.heading}</h2>
        <p className="lead" data-reveal>{b.body}</p>
        <ol className="ranking" data-reveal>
          {[...b.models].reverse().map((m) => <li key={m.name} data-ours={m.ours ? "true" : undefined}><span>{m.name}</span><span className="num">{m.label}</span></li>)}
        </ol>
        <p className="small" data-reveal>{b.note}</p>
      </div>
      <div className="board-side scrim" data-reveal-group>
        <div data-reveal>
          <h3 className="sub">What moved it</h3>
          <dl className="stack num">{b.breakthroughs.map((x) => <div key={x.label}><dt>{x.value}</dt><dd>{x.label}</dd></div>)}</dl>
        </div>
        <div data-reveal>
          <h3 className="sub">By disease</h3>
          <dl className="stack num">{b.byDisease.map((x) => <div key={x.label}><dt>{x.value}</dt><dd>{x.label}</dd></div>)}</dl>
        </div>
      </div>
    </section>
  );
}

function Discovery() {
  const d = copy.discovery;
  const subtype = useUI((s) => s.subtype);
  const hover = useUI((s) => s.hoverSpecies);
  const stage = d.stages.find((s) => s.id === subtype) ?? d.stages[1];
  return (
    <div id="discovery" className="pinned" style={{ height: `${d.stages.length * 100}svh` }}>
      {d.stages.map((s, k) => <div key={s.id} data-cam className="marker" style={{ top: `${k * 100}svh` }} />)}
      <section className="stage-sticky" aria-labelledby="disc-h">
        <h2 id="disc-h" className="disc-head scrim">
          <span className="b" data-on="true" key={`a-${stage.headA}`}>{stage.headA}</span>
          <span className="b" data-on={String(!stage.hideB)}>{stage.headB}</span>
        </h2>
        <div />
        <div className="disc-foot">
          <div className="disc-caption scrim">
            <p className="lead" key={stage.id}>{stage.body}</p>
            <ul className="details" key={`d-${stage.id}`}>{stage.details.map((x) => <li key={x}>{x}</li>)}</ul>
            <p className="legend"><span style={{ "--c": "#f3e6e9" }}>{d.streams.protective}</span><span style={{ "--c": "#ff488b" }}>{d.streams.pathobiont}</span></p>
          </div>
          <div className="disc-side scrim">
            <div className="pill-group" role="group" aria-label="What the scene shows">
              {d.stages.map((s) => <button key={s.id} type="button" aria-pressed={subtype === s.id} onClick={() => ui.set({ subtype: s.id })}>{s.label}</button>)}
            </div>
            <p className="species-tag" aria-live="polite">{hover ? <><strong>{hover.name}</strong>{hover.role}</> : d.hint}</p>
          </div>
        </div>
      </section>
    </div>
  );
}

const ACC_LEVELS = [1, 0.9, 0.8, 0.7, 0.6, 0.5];

function Safety({ rows }) {
  const s = copy.safety;
  const uMode = useUI((x) => x.uMode);
  const u3 = useUI((x) => x.u3);
  const acc = useUI((x) => x.acc);
  const which = useUI((x) => x.safety);
  const st = s.stages[which];
  const live = useMemo(() => ({ flareU1: coverage(rows, "U1", { flareOnly: true }), flareU2: coverage(rows, "U2", { flareOnly: true }), allU1: coverage(rows, "U1"), allU2: coverage(rows, "U2") }), [rows]);
  const kept = useMemo(() => acceptance(rows, u3 ? acc : 1), [rows, acc, u3]);
  const abstain = which === "abstain";
  const fig = abstain ? st.figure : st.figure[uMode];
  const sentence = abstain ? st.sentence : st.sentence[uMode];
  const liveLine = abstain
    ? `On the wall (${rows.length} M_guild_delta forecasts): keeping ${(kept.share * 100).toFixed(0)}% gives MAE ${kept.mae.toFixed(4)} at ${(kept.cov * 100).toFixed(1)}% coverage.`
    : which === "flare"
      ? `Live from the wall: flare coverage U1 ${(live.flareU1.cov * 100).toFixed(1)}% and U2 ${(live.flareU2.cov * 100).toFixed(1)}% across ${live.flareU1.n} flare visits.`
      : `Live from the wall: U1 ${(live.allU1.cov * 100).toFixed(1)}% and U2 ${(live.allU2.cov * 100).toFixed(1)}% of ${rows.length} next visits inside the interval.`;
  return (
    <div id="safety" className="pinned safety" style={{ height: "300svh" }}>
      {[0, 1, 2].map((k) => <div key={k} data-cam className="marker" style={{ top: `${k * 100}svh` }} />)}
      <section className="stage-sticky" aria-labelledby="safety-h">
        <div className="safety-top">
          <h2 id="safety-h" className="scrim">{s.heading}</h2>
          <div className="controls">
            <div className="pill-group" role="group" aria-label="Uncertainty method">
              {["U1", "U2"].map((m) => <button key={m} type="button" aria-pressed={uMode === m} onClick={() => ui.set({ uMode: m })}>{s.toggle[m]}</button>)}
              <button type="button" aria-pressed={u3} onClick={() => ui.set({ u3: !u3 })}>{s.toggle.U3}</button>
            </div>
            {abstain && (
              <div className="pill-group" role="group" aria-label={s.accept}>
                {ACC_LEVELS.map((a) => <button key={a} type="button" aria-pressed={u3 && acc === a} onClick={() => ui.set({ u3: true, acc: a })}>{Math.round(a * 100)}%</button>)}
              </div>
            )}
          </div>
        </div>
        <div />
        <div className="safety-figure scrim">
          <p className="display" aria-live="polite">{fig}</p>
          <p>{sentence}</p>
        </div>
        <dl className="supports num scrim">
          {st.supports.map((x) => <div key={x.label}><dt>{x.value}</dt><dd>{x.label}</dd></div>)}
          <p className="small" style={{ gridColumn: "1 / -1" }}>{liveLine}{abstain ? ` ${st.note}` : ""}</p>
        </dl>
      </section>
    </div>
  );
}

function Proof() {
  const p = copy.proof;
  return (
    <section id="proof" data-cam className="proof" aria-labelledby="proof-h">
      <h2 id="proof-h">{p.heading}</h2>
      <div className="names" data-reveal-group>
        {p.columns.map((c) => (
          <ul key={c.kind} data-reveal>
            <li className="kind">{c.kind}</li>
            {c.names.map((n) => <li key={n}>{n}</li>)}
          </ul>
        ))}
      </div>
    </section>
  );
}

function Footer() {
  const f = copy.footer;
  return (
    <footer data-cam className="footer">
      <div className="cols">{f.columns.map((c) => <ul key={c.title}><li>{c.title}</li>{c.items.map((i) => <li key={i}>{i}</li>)}</ul>)}</div>
      <div />
      <svg className="mark" viewBox="0 0 1000 128" role="img" aria-label="MICRO-TRACE">
        <text x="0" y="112" textLength="1000" lengthAdjust="spacingAndGlyphs" style={{ font: "400 150px Boska, Georgia, serif", letterSpacing: "-4px" }}>MICRO-TRACE</text>
      </svg>
      <p className="legal">{f.legal}</p>
    </footer>
  );
}
