// Variation C — THE LIVING DATA STORY: one persistent population of organisms that *are* the data.
// 131 cocci = participants · 286 bacilli = development visit pairs (later: forecasts, then intervals)
// 27 nodes = models / guilds / top pathways · 118 mixed organisms = tested species.
// The camera dolly-zooms between a 3D perspective world and a flat 2D data plane (z = 0).
import * as THREE from 'three';
import { createDeck, ease, tween, stepTweens, hasWebGL } from './shared/engine.js';
import { createWorld, Swarm, marineSnow, backdrop, CamRig, rand } from './shared/microbes.js';
import * as ch from './shared/charts.js';
import { TEST_STAGE, C3, COHORT } from './shared/data.js';

const $ = (s) => document.querySelector(s);
// ---------- figures ----------
$('#trajC').innerHTML = ch.trajectoryChart({ W: 1260, H: 480 });
const mae = ch.maeChart({ W: 1100, H: 700 }); $('#c1chart').appendChild(mae);
$('#c1con').innerHTML = ch.contrastChart({ W: 1080, H: 520 });
$('#forestC').innerHTML = ch.c2Forest({ W: 1060, H: 610 });
$('#lopoC').innerHTML = ch.lopoStrip({ W: 1000, H: 300 });
$('#covC').innerHTML = ch.coverageChart({ W: 980, H: 440 });
$('#gateC').innerHTML = ch.gateChart({ W: 700, H: 120 });
$('#tsC').innerHTML = TEST_STAGE.map((t) => `<li>${t}</li>`).join('');
const st = document.createElement('style');
// in C the organisms themselves are the marks: hide the SVG marks they replace
st.textContent = `body:not(.no-gl) .mae .dot,body:not(.no-gl) .contrast rect,body:not(.no-gl) .forest circle,body:not(.no-gl) .lopo circle,body:not(.no-gl) .lopo rect,body:not(.no-gl) .traj circle{opacity:0}
body:not(.no-gl) .mae .off-mark{opacity:0!important}`;
document.head.appendChild(st);

// C3 axis (stage px): log10(FC+1) 0..4 → x 200..1250
const AX = { x0: 200, x1: 1250, y0: 290, y1: 880 };
const LX = (l) => AX.x0 + (l / 4) * (AX.x1 - AX.x0);
const L = (u) => Math.log10(u + 1);
$('#axC').innerHTML = `<line x1="${AX.x0}" x2="${AX.x1}" y1="${AX.y1 + 30}" y2="${AX.y1 + 30}" class="ax"/>
  ${[0, 10, 50, 250, 1000, 5000].map((t) => `<text class="tick" x="${LX(L(t))}" y="${AX.y1 + 58}" text-anchor="middle">${t.toLocaleString()}</text>`).join('')}
  <text class="tick" x="${AX.x1}" y="${AX.y1 + 86}" text-anchor="end" style="font-size:12px">FC, µg/g (log scale)</text>
  <g data-s="2">${[50, 250].map((c) => `<line x1="${LX(L(c))}" x2="${LX(L(c))}" y1="${AX.y0 - 30}" y2="${AX.y1 + 30}" stroke="var(--amber)" stroke-width="2" stroke-dasharray="6 6"/><text x="${LX(L(c))}" y="${AX.y0 - 42}" text-anchor="middle" style="font:600 15px var(--mono);fill:var(--amber)">${c} µg/g</text>`).join('')}</g>`;

const GL = hasWebGL();
let world, swarm, snow, sky, rig, lines, path;
if (GL) {
  try {
    world = createWorld($('#gl'), { bloom: 0.5, fogNear: 30, fogFar: 170 });
    swarm = new Swarm(world, { bacillus: 286, coccus: 131, node: 27, rod: 40, vibrio: 40, spiral: 14, chain: 24 });
    snow = marineSnow(world, { count: 5000, box: 120, focus: 40, size: 2 });
    sky = backdrop(world, { intensity: 0.9 });
    rig = new CamRig(world.camera);
  } catch (e) { console.warn(e); world = null; }
}
if (!world) document.body.classList.add('no-gl');
window.__mt = { world, swarm };

const G = {};
if (world) {
  const by = (t) => swarm.byType(t);
  G.pairs = by('bacillus'); G.people = by('coccus');
  const nodes = by('node'); G.models = nodes.slice(0, 11); G.guilds = nodes.slice(11, 18); G.paths9 = nodes.slice(18, 27);
  G.species = [...by('rod'), ...by('vibrio'), ...by('spiral'), ...by('chain')];
  G.rbic = by('rod')[0];
}
const COL = { bacillus: '#a084e8', coccus: '#c7b0f4', node: '#d8c4fa', rod: '#9d7ae0', vibrio: '#7fa9d8', spiral: '#b28df0', chain: '#7c5cc8' };
const SZ = { bacillus: 0.7, coccus: 0.9, node: 0, rod: 1.1, vibrio: 1.1, spiral: 1.0, chain: 0.9 };
// 3D home cloud; `behind` pushes it behind the data plane for flat scenes
const eco = (behind) => (a) => {
  const r = (k) => rand(a.i, k);
  const th = r(1) * Math.PI * 2, rad = 10 + Math.sqrt(r(2)) * 40;
  const c = new THREE.Color(COL[a.type]).lerp(new THREE.Color(r(6) > 0.5 ? '#70a4d5' : '#d8c4fa'), r(7) * 0.3);
  return { x: Math.cos(th) * rad, y: (r(3) - 0.5) * 50, z: -45 + r(4) * 62 - (behind ? 70 : 0), s: SZ[a.type] * (0.8 + r(5) * 0.6), sx: 1, color: c, glow: 0, fade: behind ? 0.55 : 0, drift: 1.1, align: 0, spin: 1 };
};

const PERSP = { x: 0, y: 0, z: 62, lx: 0, ly: 0, lz: 0, fov: 42, drift: 0.8 };
const FLAT = { x: 0, y: 0, z: 232, lx: 0, ly: 0, lz: 0, fov: 11, drift: 0 };
const POSE = { cold0: { ...PERSP, z: 95 }, cold1: { ...PERSP, z: 75, drift: 0.5 }, c2: PERSP, c2b: { ...PERSP, z: 54, x: 3, lx: 3, drift: 0.3 }, reveal: { ...PERSP, z: 118, y: 18, ly: -4, drift: 0.3 } };

function stageToWin(x, y) { const s = Math.min(innerWidth / 1920, innerHeight / 1080); return { x: innerWidth / 2 + (x - 960) * s, y: innerHeight / 2 + (y - 540) * s, s }; }
function winToStage(x, y) { const s = Math.min(innerWidth / 1920, innerHeight / 1080); return { x: 960 + (x - innerWidth / 2) / s, y: 540 + (y - innerHeight / 2) / s }; }
const _v = new THREE.Vector3();
function planePts(pose, pts, z0 = 0) {
  return rig.atPose(pose, (cam) => pts.map((p) => {
    const w = stageToWin(p.x, p.y); _v.set((w.x / innerWidth) * 2 - 1, -(w.y / innerHeight) * 2 + 1, 0.5).unproject(cam);
    const d = _v.clone().sub(cam.position).normalize(); const t = (z0 - cam.position.z) / d.z; return cam.position.clone().addScaledVector(d, t);
  }));
}
const pxW = (pose) => { const [a, b] = planePts(pose, [{ x: 960, y: 540 }, { x: 1060, y: 540 }]); return (b.x - a.x) / 100; };
const centreOf = (el) => { const r = el.getBoundingClientRect(); return winToStage(r.left + r.width / 2, r.top + r.height / 2); };
const grid = (n, x0, x1, y0, y1, cols) => { const rows = Math.ceil(n / cols); return Array.from({ length: n }, (_, k) => ({ x: x0 + (cols > 1 ? ((k % cols) / (cols - 1)) * (x1 - x0) : 0), y: y0 + (rows > 1 ? (Math.floor(k / cols) / (rows - 1)) * (y1 - y0) : 0) })); };

// pathway cloud (361 points) and network lines
function makePath() {
  const n = 361, a = new Float32Array(n * 3), b = new Float32Array(n * 3);
  for (let i = 0; i < n; i++) {
    const th = rand(i, 14) * Math.PI * 2, ph = Math.acos(2 * rand(i, 15) - 1), R = 14 + rand(i, 16) * 4;
    a.set([(rand(i, 11) - 0.5) * 90, (rand(i, 12) - 0.5) * 50, -40 - rand(i, 13) * 40], i * 3);
    b.set([Math.sin(ph) * Math.cos(th) * R, Math.sin(ph) * Math.sin(th) * R * 0.8, Math.cos(ph) * R], i * 3);
  }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(a, 3)); g.setAttribute('aB', new THREE.BufferAttribute(b, 3));
  const u = { uMix: { value: 0 }, uO: { value: 0 }, uC: { value: new THREE.Vector3() }, uPR: { value: 1 } };
  const m = new THREE.Points(g, new THREE.ShaderMaterial({ uniforms: u, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending,
    vertexShader: 'attribute vec3 aB; uniform float uMix,uPR; uniform vec3 uC; void main(){ vec3 p = mix(position, uC + aB, uMix); vec4 mv = viewMatrix*vec4(p,1.); gl_PointSize = clamp(120./-mv.z,1.,8.)*uPR; gl_Position = projectionMatrix*mv; }',
    fragmentShader: 'uniform float uO; void main(){ float r = length(gl_PointCoord-.5); float a = smoothstep(.5,.15,r); gl_FragColor = vec4(vec3(.44,.64,.84)*a*uO,1.); }' }));
  m.frustumCulled = false; world.scene.add(m); return { m, u };
}
function makeLines(max) {
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(max * 6), 3)); g.setDrawRange(0, 0);
  const mat = new THREE.LineBasicMaterial({ color: 0x8f6ad8, transparent: true, opacity: 0, blending: THREE.AdditiveBlending, depthWrite: false });
  const l = new THREE.LineSegments(g, mat); l.frustumCulled = false; world.scene.add(l); return { l, mat, pairs: [], o: { v: 0 } };
}
if (world) { swarm.layout(eco(false), { instant: true }); path = makePath(); lines = makeLines(200); }

// illustrative assignment of the 286 pairs to the 56 IBD development participants (totals exact: 178 CD, 108 UC)
const pairOwner = [];
{ let k = 0; for (let p = 0; p < 56; p++) { const n = p < 34 ? (p < 8 ? 6 : 5) : (p < 54 ? 5 : 4); for (let j = 0; j < n; j++) pairOwner[k++] = p; } }
// schematic interval centres (log10 units) — exactly 207 of 286 span both cutoffs
const IW = C3.devIBD.widthLog, IH = IW / 2, SPAN = Math.round(C3.devIBD.spanBoth * 286), MISSED = 286 - Math.round(C3.devIBD.visit * 286);
const centres = Array.from({ length: 286 }, (_, i) => { const r1 = rand(i, 41), r2 = rand(i, 42); const a = L(250) - IH, b = L(50) + IH; return i < SPAN ? a + 0.02 + r1 * (b - a - 0.04) : (r2 < 0.5 ? a - 0.03 - r1 * 0.5 : b + 0.03 + r1 * 0.3); });
const rowOf = (i) => (i * 97) % 286;
const signOK = (i) => rand(i, 51) < 181 / 286; // illustrative choice; count fixed below
const SIGN = (() => { const idx = [...Array(286).keys()].sort((a, b) => rand(a, 52) - rand(b, 52)); const s = new Set(idx.slice(0, 181)); return s; })();
const RISE = (() => { const idx = [...Array(286).keys()].sort((a, b) => rand(a, 53) - rand(b, 53)); return new Set(idx.slice(0, 32)); })();
const FLAG = (() => { const r = [...RISE]; return new Set(r.filter((i) => SIGN.has(i)).slice(0, 2)); })();

const U = world?.uniforms;
let dotTimer = null;
function fogFor(flat, instant) { if (!U) return; tween(U.uFogNear, { value: flat ? 236 : 30 }, instant ? 0.01 : 2.5); tween(U.uFogFar, { value: flat ? 330 : 170 }, instant ? 0.01 : 2.5); }

function direct({ id, step, dir, instant }) {
  // Scene 1 merges the cold open (steps 0–1) with the title (steps 2–3).
  if (id === 'identity') { if (step < 2) id = 'cold'; else step -= 2; }
  clearTimeout(dotTimer);
  // DOM state for C1
  if (id === 'c1') {
    $('#c1chart').style.opacity = step <= 1 ? 1 : 0; $('#c1con').style.opacity = step === 2 ? 1 : 0;
    mae.set({ dom: step >= 1 ? 'zoom' : 'full', ci: step >= 1, hl: step >= 1 ? 'ARH' : null });
  }
  if (!world) return;
  const T = instant ? 0.001 : 1;
  const keep = new Set();
  const lay = (list, fn, o = {}) => { list.forEach((a) => keep.add(a)); swarm.layout(fn, { list, instant, dur: 3 * T, stagger: 0.8, ...o }); };
  const cam = (pose, d = 3.5) => (instant ? rig.set(pose) : rig.go(pose, d));
  const flat = ['identity', 'problem', 'dataset', 'method', 'c1', 'c3', 'close'].includes(id) || (id === 'c2' && step >= 2);
  fogFor(flat, instant);
  tween(U.uExposure, { value: id === 'cold' && step === 0 ? 0 : 1 }, instant ? 0.01 : id === 'cold' ? 6 : 1.5);
  tween(path.u.uO, { value: id === 'c2' ? (step === 0 ? 1 : step === 1 ? 0.3 : 0) : 0 }, instant ? 0.01 : 2);
  tween(path.u.uMix, { value: id === 'c2' ? 1 : 0 }, instant ? 0.01 : 3);
  tween(sky.u.uI, { value: id === 'cold' && step === 0 ? 0.1 : flat ? 0.55 : 0.9 }, instant ? 0.01 : 3);
  lines.pairs = []; tween(lines.o, { v: 0 }, instant ? 0.01 : 1);
  const pw = pxW(FLAT);
  const bar = (Lpx, tpx) => { const s = ((tpx / 2) * pw) / 0.4; return { s, sx: (Lpx * pw) / (2.0 * s) }; };

  switch (id) {
    case 'cold': cam(step === 0 ? POSE.cold0 : POSE.cold1, step === 0 ? 2 : 14); break;
    case 'identity': case 'close': {
      cam(FLAT, instant ? 0 : 4.5);
      const y0 = id === 'identity' ? 560 : 640, x0 = id === 'identity' ? 180 : 420, x1 = id === 'identity' ? 1740 : 1500, amp = id === 'identity' ? 46 : 22;
      const pts = G.pairs.map((_, j) => { const t = j / 285; return { x: x0 + t * (x1 - x0), y: y0 + Math.sin(t * Math.PI * 3 + 0.6) * amp + Math.sin(t * 23) * 5 }; });
      const W = planePts(FLAT, pts); const b = bar(9, 3.2);
      lay(G.pairs, (a, j) => { const n = W[Math.min(j + 1, 285)], p = W[Math.max(j - 1, 0)]; return { x: W[j].x, y: W[j].y, z: 0, ...b, align: 1, ax: 0, ay: 0, az: Math.atan2(n.y - p.y, n.x - p.x), drift: 0, color: j % 9 === 0 ? '#d8c4fa' : '#a084e8', glow: 0, fade: 0, order: j / 286 }; }, { stagger: 1.8, dur: 3 * T });
      break;
    }
    case 'problem': {
      cam(FLAT, 3.5);
      const dots = [...document.querySelectorAll('#trajC svg circle')].filter((c) => +c.getAttribute('r') === 6).map(centreOf);
      const W = planePts(FLAT, dots); const sp = (6 * pw) / 0.55;
      lay(G.people.slice(0, 6), (a, j) => ({ x: W[j].x, y: W[j].y, z: 0, s: sp * 1.3, color: '#c7b0f4', glow: 0, drift: 0, fade: 0 }));
      // the next-visit unknown: one coccus waits at the '?'
      const q = document.querySelector('#trajC svg text[style*="38px"]');
      if (q) { const Q = planePts(FLAT, [centreOf(q)])[0]; lay([G.people[6]], () => ({ x: Q.x, y: Q.y + 0.2, z: 0, s: step >= 1 ? sp * 1.6 : 0.0001, glow: 1, color: '#e8b66e', drift: 0, fade: 0 })); }
      // the trace continues as bacilli along the polyline
      const segPts = []; for (let k = 0; k < 120; k++) { const t = (k / 119) * (dots.length - 1), i0 = Math.floor(t), f = t - i0, p0 = dots[i0], p1 = dots[Math.min(i0 + 1, dots.length - 1)]; segPts.push({ x: p0.x + (p1.x - p0.x) * f, y: p0.y + (p1.y - p0.y) * f }); }
      const S = planePts(FLAT, segPts); const b = bar(8, 2.6);
      lay(G.pairs.slice(0, 120), (a, j) => { const n = S[Math.min(j + 1, 119)], p = S[Math.max(j - 1, 0)]; return { x: S[j].x, y: S[j].y, z: -0.5, ...b, align: 1, ax: 0, ay: 0, az: Math.atan2(n.y - p.y, n.x - p.x), drift: 0, color: '#8f6ad8', fade: 0 }; });
      break;
    }
    case 'dataset': {
      cam(FLAT, 3.5);
      const head = ['131 participants', '93 with a usable visit pair', 'Development 75 · sealed test 18', 'Primary: 56 IBD participants · 286 pairs', 'Grouped by participant'][step];
      $('#dsHead').textContent = head;
      const people = G.people; const sp = (9 * pw) / 0.55;
      let P = [], col = [], vis = [];
      if (step === 0) { P = grid(131, 760, 1800, 240, 900, 16); col = people.map(() => '#c7b0f4'); vis = people.map(() => 1); }
      else if (step === 1) { const g = grid(93, 760, 1800, 240, 900, 14); P = people.map((_, k) => (k < 93 ? g[k] : { x: 760 + rand(k, 3) * 1000, y: 1000 })); col = people.map(() => '#c7b0f4'); vis = people.map((_, k) => (k < 93 ? 1 : 0)); }
      else if (step === 2) { const gd = grid(75, 760, 1440, 240, 900, 9), gt = grid(18, 1560, 1800, 240, 900, 3); P = people.map((_, k) => (k < 75 ? gd[k] : k < 93 ? gt[k - 75] : { x: 1200, y: 1000 })); col = people.map((_, k) => (k < 75 ? '#70a4d5' : '#E89A6E')); vis = people.map((_, k) => (k < 93 ? 1 : 0)); }
      else {
        // IBD dev participants with their visit pairs; others small at the right
        let gd;
        if (step === 3) gd = grid(56, 780, 1330, 250, 880, 7);
        else { gd = []; const cnt = [0, 0, 0, 0, 0]; for (let p = 0; p < 56; p++) { const f = p % 5; gd[p] = { x: 760 + f * 215, y: 260 + cnt[f]++ * 52 }; } }
        const go = grid(37, 1600, 1800, 250, 880, 3);
        P = people.map((_, k) => (k < 56 ? gd[k] : k < 93 ? go[k - 56] : { x: 1200, y: 1000 }));
        col = people.map((_, k) => (k < 34 ? '#b896ff' : k < 56 ? '#4f9be6' : k < 75 ? '#3d3555' : (k - 75) < 8 ? '#b896ff' : (k - 75) < 13 ? '#4f9be6' : '#3d3555'));
        vis = people.map((_, k) => (k < 93 ? 1 : 0));
        // pairs: small bacilli in a row to the right of their owner
        const seen = new Array(56).fill(0);
        const pp = G.pairs.map((_, i) => { const o = pairOwner[i], n = seen[o]++; return { x: P[o].x + 18 + n * 12 + (step === 4 ? 0 : 0), y: P[o].y }; });
        const W = planePts(FLAT, pp); const b = bar(9, 3.4);
        lay(G.pairs, (a, i) => ({ x: W[i].x, y: W[i].y, z: 0, ...b, align: 1, ax: 0, ay: 0, az: 0, drift: 0, color: pairOwner[i] < 34 ? '#b896ff' : '#4f9be6', fade: 0, glow: 0, order: i / 286 }), { stagger: 1.4 });
      }
      const W = planePts(FLAT, P);
      lay(people, (a, k) => ({ x: W[k].x, y: W[k].y, z: 0, s: vis[k] ? sp * (step >= 3 && k >= 56 ? 0.7 : 1) : 0.0001, color: col[k], fade: vis[k] ? 0 : 1, drift: 0, glow: 0, order: k / 131 }), { stagger: 0.9, dur: 2.4 * T });
      document.querySelectorAll('.foldlbl').forEach((e) => e.classList.toggle('in', step === 4));
      break;
    }
    case 'method': {
      cam(FLAT, 3.5);
      const clin = G.people.slice(0, 10), mic = G.species.slice(0, 24), arms = G.models, ev = G.pairs.slice(0, 5);
      const Pc = planePts(FLAT, clin.map((_, j) => ({ x: 470 + (j % 2) * 30, y: 310 + j * 18 }))), Pm = planePts(FLAT, mic.map((_, j) => ({ x: 470 + (j % 3) * 26, y: 560 + Math.floor(j / 3) * 24 })));
      const Pa = planePts(FLAT, arms.map((_, j) => ({ x: 1220 + (j % 2) * 40, y: 280 + j * 52 }))), Pe = planePts(FLAT, ev.map((_, j) => ({ x: 1440, y: 320 + j * 44 })));
      lay(clin, (a, j) => ({ ...Pc[j], z: 0, s: (6 * pw) / 0.55, color: '#70a4d5', drift: 0, fade: 0 }));
      lay(mic, (a, j) => ({ ...Pm[j], z: 0, s: (9 * pw) / 1.2, color: '#aa82e8', drift: 0, fade: 0, align: 1, ax: 0, ay: 0, az: 0 }));
      lay(arms, (a, j) => (step >= 2 ? { ...Pa[j], z: 0, s: (8 * pw) / 0.5, color: j < 4 ? '#d8c4fa' : j < 7 ? '#70a4d5' : '#aa82e8', glow: j === 3 ? 0.8 : 0, drift: 0, fade: 0 } : { s: 0.0001, fade: 1 }));
      lay(ev, (a, j) => (step >= 3 ? { ...Pe[j], z: 0, ...bar(40, 7), align: 1, ax: 0, ay: 0, az: 0, color: '#e8b66e', glow: 0.5, drift: 0, fade: 0 } : { s: 0.0001, fade: 1 }));
      if (step >= 2) { lines.pairs = []; [...clin, ...mic].forEach((a, j) => { for (let k = 0; k < 2; k++) lines.pairs.push([a, arms[(j * 3 + k * 5) % 11]]); }); if (step >= 3) arms.forEach((a, j) => lines.pairs.push([a, ev[j % 5]])); tween(lines.o, { v: 0.32 }, instant ? 0.01 : 2.5, ease.inOut, 0.8); }
      break;
    }
    case 'c1': {
      cam(FLAT, instant ? 0 : 3.5);
      if (step <= 1) {
        const r = mae.getBoundingClientRect(), sx = r.width / mae.W;
        const dots = mae.dotPositions(step >= 1 ? 'zoom' : 'full');
        const W = planePts(FLAT, dots.map((d) => winToStage(r.left + d.x * sx, r.top + d.y * sx)));
        lay(G.models, (a, j) => ({ x: W[j].x, y: W[j].y, z: 0, s: ((dots[j].best ? 10 : 8) * pw) / 0.5, color: dots[j].best ? '#e8b66e' : dots[j].group === 'baseline' ? '#d8c4fa' : dots[j].group === 'clinical' ? '#70a4d5' : '#aa82e8', glow: dots[j].best ? 1 : 0, drift: 0, fade: 0, order: j / 11 }), { dur: step === 1 ? 1.6 : 3.2 * T, stagger: step === 1 ? 0 : 1.2, fnEase: step === 1 ? ease.inOut : ease.quint });
      } else if (step === 2) {
        const rects = [...document.querySelectorAll('#c1con svg rect')].map(centreOf);
        const W = planePts(FLAT, rects);
        lay(G.models.slice(0, 6), (a, j) => ({ x: W[j].x, y: W[j].y, z: 0, s: (8 * pw) / 0.5, color: j < 4 ? '#aa82e8' : '#70a4d5', glow: 0, drift: 0, fade: 0 }));
      } else {
        const P = grid(286, 760, 1780, 270, 880, 22); const W = planePts(FLAT, P); const b = bar(30, 9);
        lay(G.pairs, (a, i) => { const ok = SIGN.has(i), rise = RISE.has(i), flag = FLAG.has(i);
          const color = step === 3 ? (ok ? '#aa82e8' : '#3a3156') : flag ? '#e8b66e' : rise ? '#d8c4fa' : '#2c2545';
          return { x: W[i].x, y: W[i].y, z: 0, ...b, align: 1, ax: 0, ay: 0, az: 0, color, glow: step === 4 && flag ? 1 : 0, drift: 0, fade: 0, order: i / 286 }; }, { stagger: step === 3 ? 1.4 : 0.6, dur: 2 * T });
      }
      break;
    }
    case 'c2': {
      if (step <= 1) {
        cam(step === 1 ? POSE.c2b : POSE.c2, 4);
        const C = planePts(POSE.c2, [{ x: 1250, y: 560 }])[0]; path.u.uC.value.copy(C);
        lay(G.species, (a, j) => { const th = rand(j, 21) * Math.PI * 2, ph = Math.acos(2 * rand(j, 22) - 1), R = 4 + rand(j, 23) * 8;
          return { x: C.x + Math.sin(ph) * Math.cos(th) * R, y: C.y + Math.sin(ph) * Math.sin(th) * R * 0.8, z: Math.cos(ph) * R, s: 0.6, drift: 0.2, fade: step === 1 ? 0.75 : 0, glow: 0 }; }, { stagger: 1.4 });
        lay(G.guilds, (a, j) => { const t = (j / 7) * Math.PI * 2; return { x: C.x + Math.cos(t) * 17, y: C.y + Math.sin(t) * 3, z: Math.sin(t) * 17, s: 1.1, color: '#d8c4fa', drift: 0.2, fade: step === 1 ? 0.7 : 0 }; });
        if (step === 1) { const H = planePts(POSE.c2b, [{ x: 1320, y: 500 }], 22)[0]; lay([G.rbic], () => ({ x: H.x, y: H.y, z: 22, s: 1.5, color: '#e8b66e', glow: 1, fade: 0, drift: 0.05, spin: 0.4 })); }
      } else {
        cam(FLAT, 4);
        if (step === 2) {
          const circles = [...document.querySelectorAll('#forestC svg circle')].map(centreOf); // row order: R.bic then 9 pathways
          const W = planePts(FLAT, circles);
          lay([G.rbic], () => ({ x: W[0].x, y: W[0].y, z: 0, s: (9 * pw) / 0.55, align: 1, ax: 0, ay: 0, az: 0, color: '#e8b66e', glow: 1, drift: 0, fade: 0 }));
          lay(G.paths9, (a, j) => ({ x: W[j + 1].x, y: W[j + 1].y, z: 0, s: (6 * pw) / 0.5, color: '#70a4d5', glow: 0, drift: 0, fade: 0, order: j / 9 }));
        } else {
          const marks = [...document.querySelectorAll('#lopoC svg circle, #lopoC svg rect')].map((el) => ({ p: centreOf(el), bad: el.tagName === 'rect' }));
          const W = planePts(FLAT, marks.map((m) => m.p));
          lay(G.pairs.slice(0, marks.length), (a, j) => ({ x: W[j].x, y: W[j].y, z: 0, ...bar(16, 8), align: 1, ax: 0, ay: 0, az: 0, color: marks[j].bad ? '#E89A6E' : '#70a4d5', glow: 0, drift: 0, fade: 0, order: j / marks.length }), { stagger: 1.2 });
        }
      }
      break;
    }
    case 'c3': {
      cam(FLAT, 3.5);
      const rowY = (i) => AX.y0 + (rowOf(i) / 285) * (AX.y1 - AX.y0);
      const P = G.pairs.map((_, i) => ({ x: LX(centres[i]), y: rowY(i) })); const W = planePts(FLAT, P);
      const missed = new Set([...Array(286).keys()].sort((a, b) => rand(a, 81) - rand(b, 81)).slice(0, MISSED));
      const lenPx = LX(IW) - LX(0);
      lay(G.pairs, (a, i) => {
        const b = step === 0 ? bar(10, 2.6) : bar(lenPx, 1.5);
        let color = '#a084e8';
        if (step === 1) color = missed.has(i) ? '#E89A6E' : '#a084e8';
        if (step >= 2) color = i < SPAN ? '#b896ff' : '#4f9be6';
        return { x: W[i].x, y: W[i].y, z: 0, ...b, align: 1, ax: 0, ay: 0, az: 0, color, glow: 0, drift: 0, fade: step >= 3 ? 0.82 : 0, order: rowOf(i) / 286 };
      }, { stagger: step === 0 ? 1.6 : 0.5, dur: 2.2 * T });
      break;
    }
    case 'reveal': cam(POSE.reveal, instant ? 0 : 7); break;
  }
  const homeFn = eco(flat);
  swarm.layout(homeFn, { list: swarm.agents.filter((a) => !keep.has(a)), instant, dur: 3.5 * T, stagger: 1 });
}

// fold labels for the grouping step
['Fold 1', 'Fold 2', 'Fold 3', 'Fold 4', 'Fold 5'].forEach((t, f) => { const d = document.createElement('div'); d.className = 'lbl foldlbl'; d.dataset.s = '4'; d.textContent = t; Object.assign(d.style, { left: 748 + f * 215 + 'px', top: '200px' }); $('[data-scene=dataset]').appendChild(d); });

createDeck({
  deckName: 'C · The Living Data Story', variant: 'C',
  cues: {
    identity: ['Steps 1–2: cold open from darkness.', 'Steps 3–4: the 286 bacilli you will meet again align into one trace — they are the development visit pairs.'],
    dataset: ['Spheres = participants; small rods = visit pairs. Step 5 shows pairs moving with their person into folds.'],
    method: ['Clinical and metagenomic organisms feed the 11 model nodes (step 3); lines reach the evaluation bars (step 4).'],
    c1: ['The eleven glowing nodes ARE the chart marks; they glide when the axis rescales.', 'Steps 4–5: each rod is one development pair; 181 correct sign, then 2 of 32 rises.'],
    c2: ['Steps 3–4: the 56 leave-one-out estimates are drawn by organisms.'],
    c3: ['The same 286 bacilli stretch into the 286 conformal intervals.'],
  },
  stepsPerScene: { identity: 4, problem: 2, dataset: 5, method: 4, c1: 5, c2: 5, c3: 5, reveal: 4, close: 1 },
  onChange: direct,
});

let last = performance.now(), time = 0;
function tick(dt, draw) {
  time += dt; stepTweens(dt);
  if (!world) return;
  U.uTime.value = time; rig.update(dt, time); swarm.update(dt, time); snow.update(world.camera);
  path.u.uPR.value = world.renderer.getPixelRatio();
  lines.mat.opacity = lines.o.v;
  const n = Math.min(lines.pairs.length, 200); lines.l.geometry.setDrawRange(0, n * 2);
  if (n) { const pos = lines.l.geometry.attributes.position; lines.pairs.slice(0, n).forEach(([a, b], k) => { pos.setXYZ(k * 2, a.cur.x, a.cur.y, a.cur.z); pos.setXYZ(k * 2 + 1, b.cur.x, b.cur.y, b.cur.z); }); pos.needsUpdate = true; }
  if (draw) world.render(dt);
}
window.__mt.advance = (sec) => { for (let k = 0; k < sec * 30; k++) tick(1 / 30, false); tick(0, true); };
function frame(now) { const dt = Math.min(0.05, (now - last) / 1000); last = now; tick(dt, true); requestAnimationFrame(frame); }
requestAnimationFrame((t) => { last = t; frame(t); setTimeout(() => $('#loading').classList.add('done'), 300); });

setTimeout(() => document.getElementById('loading').classList.add('done'), 2500); // loading fallback
