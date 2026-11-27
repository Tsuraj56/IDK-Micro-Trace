// Shared deck engine: 16:9 stage, navigation, steps, HUD, presenter window, notes, timers.
import { SCENES, NOTES } from './data.js';

export const ease = {
  inOut: (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2),
  out: (t) => 1 - Math.pow(1 - t, 3),
  in: (t) => t * t * t,
  quint: (t) => (t < 0.5 ? 16 * t ** 5 : 1 - Math.pow(-2 * t + 2, 5) / 2),
  sine: (t) => -(Math.cos(Math.PI * t) - 1) / 2,
};
export const clamp = (x, a = 0, b = 1) => Math.min(b, Math.max(a, x));
export const lerp = (a, b, t) => a + (b - a) * t;
export const smooth = (a, b, x) => { const t = clamp((x - a) / (b - a)); return t * t * (3 - 2 * t); };

// ---- tiny tween system: tween(obj, {k: v}, seconds, easeFn, delay) ----
const tweens = new Set();
export function tween(obj, to, dur = 1, fn = ease.inOut, delay = 0) {
  for (const tw of tweens) if (tw.obj === obj) for (const k in to) delete tw.to[k];
  const from = {}; for (const k in to) from[k] = obj[k];
  const tw = { obj, from, to: { ...to }, dur: Math.max(0.0001, dur), fn, t: -delay };
  tweens.add(tw); return tw;
}
export function stepTweens(dt) {
  for (const tw of tweens) {
    tw.t += dt; if (tw.t < 0) continue;
    const k = clamp(tw.t / tw.dur), e = tw.fn(k);
    for (const p in tw.to) tw.obj[p] = lerp(tw.from[p], tw.to[p], e);
    if (k >= 1) tweens.delete(tw);
  }
}

export function hasWebGL() {
  if (/[?&]nogl/.test(location.search)) return false; // test hook for the static fallback
  try { const c = document.createElement('canvas'); return !!(c.getContext('webgl2')); } catch { return false; }
}

export function createDeck({ deckName, variant, stepsPerScene, cues = {}, onChange }) {
  const scenes = SCENES.map((s, i) => ({ ...s, steps: stepsPerScene[s.id] ?? 1, i }));
  const stage = document.getElementById('stage');
  const sections = scenes.map((s) => document.querySelector(`section[data-scene="${s.id}"]`));
  let cur = 0, step = 0, startT = null, sceneT = performance.now();
  const listeners = [];

  // ---- 16:9 stage scaling ----
  function fit() {
    const s = Math.min(innerWidth / 1920, innerHeight / 1080);
    stage.style.transform = `translate(-50%,-50%) scale(${s})`;
    document.documentElement.style.setProperty('--stage-scale', s);
  }
  addEventListener('resize', fit); fit();

  // ---- HUD ----
  const hud = document.createElement('footer'); hud.id = 'hud';
  hud.innerHTML = `<div class="hud-act"></div><div class="hud-bar">${scenes.map((s) => `<i title="${s.title}"></i>`).join('')}</div><div class="hud-n"></div>`;
  document.body.appendChild(hud);
  const hint = document.createElement('div'); hint.id = 'hint';
  hint.innerHTML = '<b>F</b> full screen · <b>→</b> / <b>Space</b> next · <b>←</b> back · <b>P</b> presenter view · <b>N</b> notes';
  document.body.appendChild(hint);
  const toastEl = document.createElement('div'); toastEl.id = 'toast'; document.body.appendChild(toastEl);
  const notesEl = document.createElement('aside'); notesEl.id = 'notes-overlay'; document.body.appendChild(notesEl);
  const black = document.createElement('div'); black.id = 'blackout'; document.body.appendChild(black);
  let toastTimer;
  function toast(msg) { toastEl.textContent = msg; toastEl.classList.add('on'); clearTimeout(toastTimer); toastTimer = setTimeout(() => toastEl.classList.remove('on'), 1600); }

  function notesFor(i) { return [...(NOTES[scenes[i].id] || []), ...((cues[scenes[i].id]) || []).map((c) => '◆ ' + c)]; }

  function applySteps(sec, st) {
    if (!sec) return;
    sec.dataset.step = st;
    sec.querySelectorAll('[data-s]').forEach((el) => {
      const s = +el.dataset.s; const until = el.dataset.until != null ? +el.dataset.until : 99;
      el.classList.toggle('in', st >= s && st <= until);
    });
  }

  function render(dir, prevI, prevS, instant) {
    sections.forEach((sec, i) => {
      if (!sec) return;
      const active = i === cur;
      sec.classList.toggle('active', active);
      sec.classList.toggle('past', i < cur);
      sec.classList.toggle('future', i > cur);
      if (active) applySteps(sec, step);
    });
    document.body.dataset.scene = scenes[cur].id;
    document.body.dataset.step = step;
    hud.querySelector('.hud-act').textContent = scenes[cur].act;
    hud.querySelector('.hud-n').textContent = `${String(cur + 1).padStart(2, '0')} / ${scenes.length}`;
    hud.querySelectorAll('.hud-bar i').forEach((el, i) => {
      el.className = i < cur ? 'done' : i === cur ? 'now' : '';
      el.style.setProperty('--p', i === cur ? (step + 1) / scenes[cur].steps : 0);
    });
    notesEl.innerHTML = `<h4>${scenes[cur].title} <span>step ${step + 1}/${scenes[cur].steps}</span></h4>` + notesFor(cur).map((n) => `<p>${n}</p>`).join('');
    history.replaceState(null, '', `#${cur + 1}.${step + 1}`);
    onChange?.({ i: cur, id: scenes[cur].id, step, dir, prevI, prevS, instant, scene: scenes[cur] });
    listeners.forEach((f) => f());
    updatePresenter();
  }

  function go(i, s = 0, dir = 1, instant = false) {
    i = clamp(i, 0, scenes.length - 1); s = clamp(s, 0, scenes[i].steps - 1);
    const pi = cur, ps = step;
    if (i !== cur) sceneT = performance.now();
    cur = i; step = s;
    if (startT === null && (i > 0 || s > 0)) startT = performance.now();
    hint.classList.add('gone');
    render(dir, pi, ps, instant);
  }
  const next = () => { if (step < scenes[cur].steps - 1) go(cur, step + 1, 1); else if (cur < scenes.length - 1) go(cur + 1, 0, 1); };
  const prev = () => { if (step > 0) go(cur, step - 1, -1); else if (cur > 0) go(cur - 1, scenes[cur - 1].steps - 1, -1); };

  function fullscreen() { if (!document.fullscreenElement) document.documentElement.requestFullscreen?.().catch(() => toast('Full screen blocked by browser')); else document.exitFullscreen?.(); }

  function key(e) {
    const k = e.key;
    if ([' ', 'ArrowRight', 'PageDown', 'Enter', 'ArrowDown'].includes(k)) { e.preventDefault(); next(); }
    else if (['ArrowLeft', 'PageUp', 'Backspace', 'ArrowUp'].includes(k)) { e.preventDefault(); prev(); }
    else if (k === 'Home') go(0, 0, -1);
    else if (k === 'End') go(scenes.length - 1, 0, 1);
    else if (k === 'f' || k === 'F') fullscreen();
    else if (k === 'b' || k === 'B' || k === '.') document.body.classList.toggle('blackout');
    else if (k === 'h' || k === 'H') document.body.classList.toggle('hud-off');
    else if (k === 'n' || k === 'N') document.body.classList.toggle('notes-on');
    else if (k === 'p' || k === 'P') openPresenter();
    else if (k === 'r' || k === 'R') { startT = performance.now(); sceneT = performance.now(); toast('Timers reset'); }
    else if (/^[1-9]$/.test(k) && e.altKey) go(+k - 1, 0, 1);
  }
  addEventListener('keydown', key);
  addEventListener('click', (e) => {
    if (e.target.closest('a,button,input,#hud,#notes-overlay')) return;
    if (e.clientX < innerWidth * 0.25) prev(); else next();
  });
  let wheelLock = 0;
  addEventListener('wheel', (e) => { const n = performance.now(); if (n < wheelLock) return; wheelLock = n + 700; e.deltaY > 0 ? next() : prev(); }, { passive: true });

  // ---- presenter window (same-origin about:blank, controls this deck) ----
  let pw = null;
  function openPresenter() {
    pw = window.open('', 'mt-presenter-' + variant, 'width=1100,height=720');
    if (!pw) { toast('Allow pop-ups to open presenter view'); return; }
    pw.document.open();
    pw.document.write(`<!doctype html><html><head><meta charset="utf-8"><title>Presenter · ${deckName}</title><style>
      body{margin:0;background:#0b0916;color:#e9e1fb;font:16px/1.5 system-ui,Segoe UI,sans-serif;display:grid;grid-template-columns:1.6fr 1fr;grid-template-rows:auto 1fr auto;height:100vh}
      header{grid-column:1/3;display:flex;gap:24px;align-items:baseline;padding:14px 22px;border-bottom:1px solid #2a2146}
      header b{font-size:22px;color:#d8c4fa} .t{font:600 28px ui-monospace,Consolas,monospace;color:#e8b66e} .muted{color:#8d82ad;font-size:13px}
      #notes{padding:18px 24px;overflow:auto;font-size:19px} #notes p{margin:0 0 12px} #notes p.cue{color:#70a4d5;font-size:16px}
      aside{border-left:1px solid #2a2146;padding:18px;overflow:auto} aside h3{margin:0 0 6px;font-size:13px;letter-spacing:.12em;text-transform:uppercase;color:#8d82ad}
      #list div{padding:3px 6px;border-radius:4px;font-size:14px;cursor:pointer} #list div.now{background:#35205b;color:#fff}
      footer{grid-column:1/3;display:flex;gap:10px;padding:12px 22px;border-top:1px solid #2a2146}
      button{background:#35205b;color:#fff;border:0;border-radius:6px;padding:12px 26px;font-size:16px;cursor:pointer} button:hover{background:#7445b5}
      .over{color:#ff9a7a}</style></head><body>
      <header><b id="title"></b><span id="step" class="muted"></span><span style="flex:1"></span><span class="muted">scene</span><span id="st" class="t"></span><span id="tgt" class="muted"></span><span class="muted">total</span><span id="tt" class="t"></span><span id="clock" class="muted"></span></header>
      <div id="notes"></div>
      <aside><h3>Next</h3><div id="next" style="margin-bottom:18px;color:#d8c4fa"></div><h3>Scenes</h3><div id="list"></div></aside>
      <footer><button id="bp">◀ Back</button><button id="bn">Next ▶</button><span style="flex:1"></span><button id="br">Reset timers</button><button id="bb">Blackout</button></footer>
      </body></html>`);
    pw.document.close();
    const d = pw.document;
    d.getElementById('bn').onclick = () => next();
    d.getElementById('bp').onclick = () => prev();
    d.getElementById('br').onclick = () => { startT = performance.now(); sceneT = performance.now(); };
    d.getElementById('bb').onclick = () => document.body.classList.toggle('blackout');
    d.addEventListener('keydown', (e) => { if (!['p', 'P', 'f', 'F'].includes(e.key)) key(e); });
    d.getElementById('list').innerHTML = scenes.map((s, i) => `<div data-i="${i}">${String(i + 1).padStart(2, '0')} · ${s.title}</div>`).join('');
    d.getElementById('list').onclick = (e) => { const i = e.target.dataset.i; if (i != null) go(+i, 0, 1); };
    updatePresenter();
  }
  const fmt = (ms) => { const s = Math.max(0, Math.floor(ms / 1000)); return `${Math.floor(s / 60)}:${String(s % 60).padStart(2, '0')}`; };
  function updatePresenter() {
    if (!pw || pw.closed) return;
    const d = pw.document, s = scenes[cur];
    d.getElementById('title').textContent = `${cur + 1}. ${s.title}`;
    d.getElementById('step').textContent = `step ${step + 1} / ${s.steps}`;
    d.getElementById('notes').innerHTML = notesFor(cur).map((n) => `<p class="${n.startsWith('◆') ? 'cue' : ''}">${n}</p>`).join('');
    d.getElementById('next').textContent = step < s.steps - 1 ? `Step ${step + 2} of this scene` : scenes[cur + 1] ? `${cur + 2}. ${scenes[cur + 1].title}` : 'End';
    d.querySelectorAll('#list div').forEach((el, i) => el.classList.toggle('now', i === cur));
  }
  setInterval(() => {
    if (!pw || pw.closed) return;
    const d = pw.document, now = performance.now(), sc = now - sceneT, tgt = scenes[cur].min * 60000;
    d.getElementById('st').textContent = fmt(sc);
    d.getElementById('st').className = 't' + (sc > tgt ? ' over' : '');
    d.getElementById('tgt').textContent = `/ ${fmt(tgt)}`;
    d.getElementById('tt').textContent = startT ? fmt(now - startT) : '0:00';
    d.getElementById('clock').textContent = new Date().toLocaleTimeString([], { hour: '2-digit', minute: '2-digit' });
  }, 500);

  // initial position from hash (#scene.step)
  const m = location.hash.match(/^#(\d+)(?:\.(\d+))?/);
  const deck = { go, next, prev, toast, scenes, get i() { return cur; }, get step() { return step; }, onRender: (f) => listeners.push(f) };
  window.deck = deck;
  requestAnimationFrame(() => { if (m) go(+m[1] - 1, (+m[2] || 1) - 1, 1, true); else go(0, 0, 1, true); });
  return deck;
}

// Convert a DOM element (inside the scaled stage) to window pixel centre
export function elCenter(el) { const r = el.getBoundingClientRect(); return { x: r.left + r.width / 2, y: r.top + r.height / 2, w: r.width, h: r.height }; }
