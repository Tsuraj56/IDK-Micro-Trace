// Variation B — THE SCIENTIFIC INVESTIGATION: one continuous editorial board, panned like a camera,
// with a darkfield "microscope aperture" (the 3D view, clipped to a circle) that glides between scenes.
import * as THREE from 'three';
import { createDeck, ease, tween, stepTweens, hasWebGL } from './shared/engine.js';
import { createWorld, Swarm, marineSnow, CamRig, rand } from './shared/microbes.js';
import * as ch from './shared/charts.js';
import { MAE, TEST_STAGE, C2, SCENES } from './shared/data.js';

const $ = (s) => document.querySelector(s);
// ---------- figures ----------
$('#trajB').innerHTML = ch.trajectoryChart({ W: 800, H: 400 });
$('#flowB').innerHTML = ch.flowChart({ W: 1000, H: 760 });
$('#groupB').innerHTML = ch.groupingChart();
const mae = ch.maeChart({ W: 1120, H: 640 }); $('#maeB').appendChild(mae); mae.set({ dom: 'zoom', ci: true, hl: 'ARH' });
$('#conB').innerHTML = ch.contrastChart({ W: 1080, H: 500 });
$('#riseB').innerHTML = ch.riseChart();
$('#forestB').innerHTML = ch.c2Forest({ W: 1060, H: 610 });
$('#checkB').innerHTML = C2.checks.map((c) => `<li class="${c.ok ? 'ok' : 'no'}"><b>${c.ok ? '✓' : '✕'}</b><span>${c.k}</span><span>${c.note || ''}</span></li>`).join('');
$('#lopoB').innerHTML = ch.lopoStrip({ W: 700, H: 230 });
$('#covB').innerHTML = ch.coverageChart({ W: 980, H: 440 });
$('#intB').innerHTML = ch.intervalChart({ W: 1060, H: 430 });
$('#gateB').innerHTML = ch.gateChart({ W: 700, H: 120 });
$('#tsB').innerHTML = TEST_STAGE.map((t) => `<li>${t}</li>`).join('');
{ // Table 2A, typographic with zero-based bars
  let html = '<tr><th>Model</th><th style="text-align:right">MAE</th><th>95% CI</th><th>from 0 → 0.55</th><th style="text-align:right">Sign %</th></tr>'; let g = null;
  for (const r of MAE) {
    if (r.group !== g) { g = r.group; html += `<tr class="grp"><td colspan="5">${g.toUpperCase()}</td></tr>`; }
    html += `<tr class="${r.best ? 'best' : ''}"><td>${r.name}</td><td class="n">${r.mae.toFixed(4)}</td><td class="ci">${r.ci[0].toFixed(3)}–${r.ci[1].toFixed(3)}</td><td class="bar"><i style="width:${(r.mae / 0.55) * 100}%"></i></td><td class="n" style="color:var(--mute)">${r.sign ?? '–'}</td></tr>`;
  }
  $('#tabB').innerHTML = html;
}
// dataset: margin note gives way to the grouping figure
document.querySelector('[data-scene=dataset] .marg').dataset.until = '3';
$('#groupB').parentElement.style.top = '600px';

// ---------- board layout: every scene is a page on one large canvas ----------
const POS = { identity: [0, 0], problem: [2100, 0], dataset: [2100, 1300], method: [4200, 1300], c1: [6300, 1300], c2: [6300, 2600], c3: [8400, 2600], reveal: [10500, 2600], close: [12600, 2600] };
const board = $('#board'); board.style.width = '15000px'; board.style.height = '4000px';
document.querySelectorAll('#board section').forEach((s) => { const p = POS[s.dataset.scene]; s.style.left = p[0] + 'px'; s.style.top = p[1] + 'px'; });
const tf = (x, y, s) => `translate(960px,540px) scale(${s}) translate(${-x - 960}px,${-y - 540}px)`;
let boardAnim = null, cur = POS.identity;
function panTo(id, instant) {
  const to = POS[id];
  if (instant) { boardAnim?.cancel(); board.style.transform = tf(to[0], to[1], 1); cur = to; return; }
  const from = cur; const dist = Math.hypot(to[0] - from[0], to[1] - from[1]);
  const midS = dist > 10 ? 0.8 : 1;
  const mx = (from[0] + to[0]) / 2, my = (from[1] + to[1]) / 2;
  const start = boardAnim ? getComputedStyle(board).transform : tf(from[0], from[1], 1);
  boardAnim?.cancel();
  board.style.transform = tf(to[0], to[1], 1);
  boardAnim = board.animate([{ transform: start }, { transform: tf(mx, my, midS), offset: 0.5 }, { transform: tf(to[0], to[1], 1) }], { duration: dist > 10 ? 2000 : 10, easing: 'cubic-bezier(.65,0,.35,1)' });
  boardAnim.onfinish = () => { boardAnim = null; };
  cur = to;
}

// ---------- aperture plan [cx, cy, r] in stage px ----------
const AP = {
  identity: [[960, 470, 5], [960, 470, 250], [960, 300, 190], [960, 300, 190]], problem: [[1640, 250, 120]],
  dataset: [[1700, 170, 0]], method: [[1760, 140, 0]], c1: [[1760, 140, 0]],
  c2: [[1420, 560, 330], [1420, 560, 400], [1590, 560, 240], [1560, 360, 200], [1560, 330, 140]], c3: [[1760, 140, 0]], reveal: [[960, 540, 0]], close: [[960, 300, 170]],
};
const ring = $('#ring');
const ap = { cx: 960, cy: 470, r: 0 }; let lastAp = 0; // current target (stage px)
function stageToWin(x, y) { const s = Math.min(innerWidth / 1920, innerHeight / 1080); return { x: innerWidth / 2 + (x - 960) * s, y: innerHeight / 2 + (y - 540) * s, s }; }
function applyAperture(instant) {
  const w = stageToWin(ap.cx, ap.cy);
  const cv = $('#gl');
  if (instant) { cv.style.transition = 'none'; ring.style.transition = 'none'; requestAnimationFrame(() => { cv.style.transition = ''; ring.style.transition = ''; }); }
  cv.style.clipPath = `circle(${ap.r * w.s}px at ${w.x}px ${w.y}px)`;
  Object.assign(ring.style, { left: ap.cx - ap.r + 'px', top: ap.cy - ap.r + 'px', width: ap.r * 2 + 'px', height: ap.r * 2 + 'px', opacity: ap.r > 20 ? 1 : 0 });
}
addEventListener('resize', () => applyAperture(true));

// ---------- 3D: a calm darkfield specimen field ----------
const GL = hasWebGL();
let world, swarm, snow, rig; const view = { ox: 0, oy: 0, fov: 40 };
if (GL) {
  try {
    world = createWorld($('#gl'), { bloom: 0.35, fogNear: 14, fogFar: 60, fov: 40 });
    world.renderer.setClearColor(0x06050d, 1);
    world.uniforms.uRim.value.set(0xc4a6ff); world.uniforms.uKey.value.set(0x9b86d8);
    swarm = new Swarm(world, { rod: 34, coccus: 60, chain: 12, vibrio: 22, spiral: 10 });
    snow = marineSnow(world, { count: 1800, box: 50, focus: 22, size: 1.4 });
    rig = new CamRig(world.camera); rig.set({ x: 0, y: 0, z: 22, lx: 0, ly: 0, lz: 0, fov: 40, drift: 0.4 });
  } catch (e) { console.warn(e); world = null; }
}
if (!world) document.body.classList.add('no-gl');
window.__mt = { world, swarm };
const COL = { rod: '#a789ea', coccus: '#cbb6f6', chain: '#8b6ad6', vibrio: '#86b0dc', spiral: '#b597f2' };
const home = (a) => { const r = (k) => rand(a.i, k); return { x: (r(1) - 0.5) * 30, y: (r(2) - 0.5) * 20, z: -18 + r(3) * 24, s: 0.7 + r(4) * 0.8, color: COL[a.type], glow: 0, fade: 0, drift: 1, align: 0 }; };
let rbic = null;
if (world) { swarm.layout(home, { instant: true }); rbic = swarm.byType('rod')[0]; }

function aimCamera(instant) {
  if (!world) return;
  const w = stageToWin(ap.cx, ap.cy); const rw = Math.max(ap.r * w.s, 40);
  const fieldR = 2.2 + ap.r / 95; const t = Math.min(2.2, (fieldR / 22) * (innerHeight / 2) / rw);
  const target = { ox: innerWidth / 2 - w.x, oy: innerHeight / 2 - w.y, fov: (2 * Math.atan(t) * 180) / Math.PI };
  if (instant) Object.assign(view, target); else tween(view, target, 1.9, ease.inOut);
}

// ---------- director ----------
function direct({ id, step, instant }) {
  panTo(id, instant);
  const i = SCENES.findIndex((s) => s.id === id);
  $('#runsec').textContent = `${String(i + 1).padStart(2, '0')} · ${SCENES[i].title}`;
  const plan = AP[id]; const [cx, cy, r] = plan[Math.min(step, plan.length - 1)];
  Object.assign(ap, { cx, cy, r }); lastAp = performance.now(); applyAperture(instant); aimCamera(instant);
  if (id === 'c1') ['a', 'b', 'c', 'd', 'e'].forEach((k, j) => $('#b1' + k).classList.toggle('off', j !== step));
  if (!world) return;
  const T = instant ? 0.001 : 1;
  if (id === 'c2' || id === 'close' || (id === 'identity' && step === 1)) {
    const hi = id === 'c2' && step >= 1, lone = id === 'close' || id === 'identity';
    swarm.layout((a) => (a === rbic ? { x: 0, y: 0, z: 4, s: hi ? 1.5 : 1.3, glow: hi ? 1 : 0, color: hi ? '#e8b66e' : '#a789ea', drift: 0.1, fade: 0, spin: 0.4 } : { ...home(a), fade: hi ? 0.78 : lone ? 0.35 : 0 }), { dur: 2.4 * T, stagger: 0.6, instant });
  } else swarm.layout(home, { dur: 2.6 * T, stagger: 0.6, instant });
}

const deck = createDeck({
  deckName: 'B · The Scientific Investigation', variant: 'B',
  cues: {
    identity: ['→ step 2: the aperture opens on a single darkfield field of view.'],
    problem: ['The view pans across one continuous document; the aperture glides to the right.'],
    c1: ['Five steps: zero-based table → zoomed CIs → contrasts → accuracy vs detection → the winning equation.'],
    c2: ['The aperture returns: R. bicirculans lights amber while the rest of the field dims.'],
    close: ['The aperture returns to the opening field of view.'],
  },
  stepsPerScene: { identity: 4, problem: 3, dataset: 5, method: 4, c1: 5, c2: 5, c3: 5, reveal: 5, close: 1 },
  onChange: direct,
});

// ---------- loop ----------
let last = performance.now(), time = 0;
function tick(dt, draw) {
  time += dt; stepTweens(dt);
  if (!world) return;
  world.uniforms.uTime.value = time;
  rig.p.fov = view.fov; rig.update(dt, time);
  world.camera.setViewOffset(innerWidth, innerHeight, view.ox, view.oy, innerWidth, innerHeight);
  swarm.update(dt, time); snow.update(world.camera);
  if (draw && (ap.r > 0.5 || performance.now() - lastAp < 2300)) world.render(dt);
}
window.__mt.advance = (sec) => { for (let k = 0; k < sec * 30; k++) tick(1 / 30, false); tick(0, true); };
function frame(now) { const dt = Math.min(0.05, (now - last) / 1000); last = now; tick(dt, true); requestAnimationFrame(frame); }
requestAnimationFrame((t) => { last = t; frame(t); setTimeout(() => $('#loading').classList.add('done'), 300); });

setTimeout(() => document.getElementById('loading').classList.add('done'), 2500); // loading fallback
