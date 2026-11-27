// Variation A — MICROSCOPIC ODYSSEY: a continuous camera journey through a procedural microbial ocean.
import * as THREE from 'three';
import { createDeck, ease, tween, stepTweens, hasWebGL, clamp } from './shared/engine.js';
import { createWorld, Swarm, marineSnow, backdrop, CamRig, screenToWorld, pxToWorld, rand, PAL } from './shared/microbes.js';
import * as ch from './shared/charts.js';
import { TEST_STAGE, C2 } from './shared/data.js';

const $ = (s) => document.querySelector(s);
// ---------- static figures ----------
$('#trajA').innerHTML = ch.trajectoryChart({ W: 900, H: 420 });
$('#flowA').innerHTML = ch.flowChart({ W: 1000, H: 760 });
$('#groupA').innerHTML = ch.groupingChart();
const mae = ch.maeChart({ W: 1100, H: 700 }); $('#maeA').appendChild(mae);
$('#conA').innerHTML = ch.contrastChart({ W: 1080, H: 520 });
$('#riseA').innerHTML = ch.riseChart();
$('#forestA').innerHTML = ch.c2Forest({ W: 1060, H: 640 });
$('#checksA').innerHTML = C2.checks.map((c) => `<li class="${c.ok ? 'ok' : 'no'}">${c.k}${c.note ? `<small>${c.note}</small>` : ''}</li>`).join('');
$('#lopoA').innerHTML = ch.lopoStrip({ W: 760, H: 240 });
$('#covA').innerHTML = ch.coverageChart({ W: 980, H: 460 });
$('#covA2').innerHTML = ch.coverageChart({ W: 980, H: 460 });
$('#intA').innerHTML = ch.intervalChart({ W: 1060, H: 430 });
$('#gateA').innerHTML = ch.gateChart({ W: 640, H: 120 });
$('#tsA').innerHTML = TEST_STAGE.map((t) => `<li>${t}</li>`).join('');
// variant-specific tweaks
const st = document.createElement('style');
st.textContent = `.mae .dot{transition:opacity .9s}.mae.pre .dot{opacity:0}
[data-scene=c1] .scrim-all,[data-scene=method] .scrim-all{background:radial-gradient(ellipse at 50% 50%,rgba(8,7,17,.42),rgba(8,7,17,.86))}
#lopoA,.lopo{top:auto;bottom:250px}`;
document.head.appendChild(st);

const GL = hasWebGL();
const cues = {
  identity: ['Steps 1–2: camera drifts forward; exposure and depth rise slowly over ~12 s. Wait for the whisper line.', 'Steps 3–4: organisms align into a single "trace" line — the project name emerges above it.'],
  dataset: ['Each sphere on the right is one participant; they leave, split and recolour in sync with the flow diagram.'],
  method: ['A faint network forms behind the four architecture columns.'],
  c1: ['Eleven organisms fly into place and become the dots of the MAE chart.', '→ axis rescale is animated and labelled.'],
  c2: ['The camera dives into the species field; one rod lights amber — R. bicirculans.'],
  reveal: ['Camera pulls back until the whole ocean is one distant cloud.'],
  close: ['Back to the opening view; the trace line returns under the wordmark.'],
};

let world, swarm, snow, sky, rig, lines, pathPts;

if (GL) {
  try {
    world = createWorld($('#gl'), { bloom: 0.55, fogNear: 20, fogFar: 160 });
    swarm = new Swarm(world, { rod: 64, coccus: 150, chain: 36, vibrio: 50, spiral: 18, node: 7 });
    snow = marineSnow(world, { count: 6500, box: 110, focus: 16 });
    sky = backdrop(world);
    rig = new CamRig(world.camera);
  } catch (e) { console.warn('WebGL init failed', e); world = null; }
}
if (!world) document.body.classList.add("no-gl");
window.__mt = { world, swarm, snow, sky };

// ---------- agent groups ----------
const G = {};
if (world) {
  const by = (t) => swarm.byType(t);
  const rods = by('rod'), cocci = by('coccus'), chains = by('chain'), vib = by('vibrio'), spir = by('spiral');
  G.heroes = rods.slice(0, 11);
  G.first = rods[12];
  G.rbic = rods[11];
  G.trace = [...vib.slice(0, 44), ...rods.slice(40, 64)];
  G.people = cocci.slice(0, 131);
  G.species = [...rods.slice(13, 62), ...cocci.slice(131, 150), ...chains, ...vib.slice(0, 14)]; // 49+19+36+14 = 118
  G.net = [...rods.slice(13, 40), ...vib.slice(14, 50)].slice(0, 44);
  G.guilds = by('node');
}
const TYPE_COL = { rod: '#9d7ae0', coccus: '#c7b0f4', chain: '#7c5cc8', vibrio: '#7fa9d8', spiral: '#b28df0', node: '#d8c4fa' };
const TYPE_S = { rod: [0.9, 1.6], coccus: [0.7, 1.3], chain: [0.8, 1.2], vibrio: [0.9, 1.4], spiral: [0.9, 1.3], node: [0.4, 0.6] };

// ecosystem home position for every organism
function eco(a) {
  const r = (k) => rand(a.i, k);
  let x = (r(1) - 0.5) * 96, y = (r(2) - 0.5) * 46; const z = 64 - r(3) * 380;
  if (Math.abs(x) < 5 && Math.abs(y) < 3.5) { x += Math.sign(x || 1) * 6; y += Math.sign(y || 1) * 3; }
  const [s0, s1] = TYPE_S[a.type]; let s = s0 + (s1 - s0) * r(4); if (r(5) > 0.94) s *= 2.1;
  const c = new THREE.Color(TYPE_COL[a.type]).lerp(new THREE.Color(r(6) > 0.5 ? '#70a4d5' : '#d8c4fa'), r(7) * 0.35);
  return { x, y, z, s: a.type === 'node' ? 0 : s, color: c, glow: 0, fade: 0, drift: 1.2, align: 0, spin: 1 };
}
const ECO = (a) => eco(a);
// home positions with the camera's line of sight kept clear (for data-heavy scenes)
const ecoClear = (pose, R = 15) => (a) => {
  const e = eco(a); const dz = pose.z - e.z;
  if (dz > -4 && dz < 46) { const dx = e.x - pose.x, dy = e.y - pose.y, d = Math.hypot(dx, dy) || 1; const need = R * Math.min(1, (dz + 8) / 30); if (d < need) { e.x = pose.x + (dx / d) * need; e.y = pose.y + (dy / d) * need * 0.8; } }
  return e;
};

// stage px (1920×1080) -> window px
function stageToWin(x, y) { const s = Math.min(innerWidth / 1920, innerHeight / 1080); return { x: innerWidth / 2 + (x - 960) * s, y: innerHeight / 2 + (y - 540) * s, s }; }
function formation(pose, D, pts) { // pts: [{x,y}] stage coords -> world
  return rig.atPose(pose, (cam) => pts.map((p) => { const w = stageToWin(p.x, p.y); return screenToWorld(cam, w.x, w.y, D); }));
}

// ---------- camera poses ----------
const P = {
  cold0: { x: 0, y: 0, z: 64, lx: 0, ly: 0, lz: 20, fov: 42, drift: 0.6 },
  cold1: { x: 0, y: 0.2, z: 52, lx: 0.5, ly: 0, lz: 10, fov: 42, drift: 0.6 },
  identity: { x: 0, y: 0, z: -24, lx: 0, ly: 0, lz: -64, fov: 40, drift: 0.5 },
  problem: { x: 2, y: 2, z: -52, lx: 8, ly: 0, lz: -92, fov: 42, drift: 0.7 },
  dataset: { x: 0, y: 0, z: -80, lx: 0, ly: 0, lz: -120, fov: 40, drift: 0.25 },
  method: { x: 0, y: 0, z: -136, lx: 0, ly: 0, lz: -176, fov: 42, drift: 0.3 },
  c1: { x: 0, y: 0, z: -168, lx: 0, ly: 0, lz: -208, fov: 40, drift: 0 },
  c2: { x: 0, y: 0, z: -200, lx: 0, ly: 0, lz: -240, fov: 42, drift: 0.4 },
  c2b: { x: 2, y: 0.5, z: -208, lx: 3, ly: 0, lz: -246, fov: 38, drift: 0.3 },
  c3: { x: -2, y: -3, z: -246, lx: 0, ly: -2, lz: -290, fov: 44, drift: 0.5 },
  reveal: { x: 0, y: 70, z: 150, lx: 0, ly: -6, lz: -130, fov: 52, drift: 0.2 },
  close: { x: 0, y: 0, z: 60, lx: 0, ly: 0, lz: 16, fov: 42, drift: 0.5 },
};

// ---------- pathway cloud for C2 (361 points) ----------
function makePathways() {
  const n = 361, a = new Float32Array(n * 3), b = new Float32Array(n * 3);
  for (let i = 0; i < n; i++) {
    a.set([(rand(i, 11) - 0.5) * 90, (rand(i, 12) - 0.5) * 44, -150 - rand(i, 13) * 120], i * 3);
    const th = rand(i, 14) * Math.PI * 2, ph = Math.acos(2 * rand(i, 15) - 1), R = 12 + rand(i, 16) * 2;
    b.set([Math.sin(ph) * Math.cos(th) * R, Math.sin(ph) * Math.sin(th) * R, Math.cos(ph) * R], i * 3);
  }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(a, 3)); g.setAttribute('aB', new THREE.BufferAttribute(b, 3));
  const u = { uMix: { value: 0 }, uO: { value: 0 }, uC: { value: new THREE.Vector3() }, uPR: { value: 1 } };
  const m = new THREE.Points(g, new THREE.ShaderMaterial({ uniforms: u, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending,
    vertexShader: `attribute vec3 aB; uniform float uMix,uPR; uniform vec3 uC; void main(){ vec3 p = mix(position, uC + aB, uMix); vec4 mv = viewMatrix*vec4(p,1.); gl_PointSize = clamp(90./-mv.z,1.,9.)*uPR; gl_Position = projectionMatrix*mv; }`,
    fragmentShader: `uniform float uO; void main(){ float r = length(gl_PointCoord-.5); float a = smoothstep(.5,.15,r); gl_FragColor = vec4(vec3(.44,.64,.84)*a*uO,1.); }` }));
  m.frustumCulled = false; world.scene.add(m); return { m, u };
}
// ---------- network lines for method ----------
function makeLines(pairs) {
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(pairs.length * 6), 3));
  const mat = new THREE.LineBasicMaterial({ color: 0x8f6ad8, transparent: true, opacity: 0, blending: THREE.AdditiveBlending, depthWrite: false });
  const l = new THREE.LineSegments(g, mat); l.frustumCulled = false; world.scene.add(l);
  return { l, mat, pairs, o: { v: 0 } };
}

if (world) {
  swarm.layout(ECO, { instant: true });
  pathPts = makePathways();
  // network pairs: 4 columns × 11 nodes, connect each node to 3 in next column
  const pairs = [];
  for (let c = 0; c < 3; c++) for (let i = 0; i < 11; i++) for (let k = 0; k < 3; k++) pairs.push([G.net[c * 11 + i], G.net[(c + 1) * 11 + ((i * 3 + k * 4) % 11)]]);
  lines = makeLines(pairs);
}

let maeTimer = null;
const U = world?.uniforms;

function setFog(far, dur = 3) { if (U) tween(U.uFogFar, { value: far }, dur); }

// ---------- scene director ----------
function direct({ id, step, dir, prevI, instant }) {
  // Scene 1 merges the cold open (steps 0–1) with the title (steps 2–3).
  if (id === 'identity') { if (step < 2) id = 'cold'; else step -= 2; }
  clearTimeout(maeTimer); mae.classList.remove('pre');
  // DOM-only behaviour (also without WebGL)
  if (id === 'c1') {
    $('#c1a').className = 'c1-swap' + (step <= 1 ? '' : ' hide');
    $('#c1b').className = 'c1-swap' + (step === 2 ? '' : step < 2 ? ' next' : ' hide');
    $('#c1c').className = 'c1-swap' + (step >= 3 ? '' : ' next');
    mae.set({ dom: step >= 1 ? 'zoom' : 'full', ci: step >= 1, hl: step >= 1 ? 'ARH' : null });
  }
  if (!world) return;
  const T = instant ? 0.001 : 1;
  const cam = (pose, d = 4) => (instant ? rig.set(pose) : rig.go(pose, d));
  const home = (list, o = {}) => swarm.layout(ECO, { list, instant, dur: 3.5 * T, stagger: 1, ...o });
  const keep = new Set();
  const lay = (list, fn, o = {}) => { list.forEach((a) => keep.add(a)); swarm.layout(fn, { list, instant, dur: 3 * T, stagger: 0.8, ...o }); };

  tween(lines.o, { v: id === 'method' ? 0.5 : 0 }, instant ? 0.01 : 2);
  tween(pathPts.u.uO, { value: id === 'c2' ? (step === 0 ? 1 : 0.35) : 0 }, instant ? 0.01 : 2);
  tween(pathPts.u.uMix, { value: id === 'c2' ? 1 : 0 }, instant ? 0.01 : 3.5);
  setFog(id === 'reveal' ? 480 : id === 'cold' ? 160 : 160, instant ? 0.01 : 5);
  tween(sky.u.uI, { value: id === 'reveal' ? 1.25 : 1 }, instant ? 0.01 : 4);
  if (id !== 'cold') tween(U.uExposure, { value: 1 }, instant ? 0.01 : 2);

  switch (id) {
    case 'cold': {
      if (step === 0) { // darkness: only drifting particles
        tween(U.uExposure, { value: 0 }, instant ? 0.01 : 2); tween(U.uFogFar, { value: 16 }, instant ? 0.01 : 2); tween(sky.u.uI, { value: 0.12 }, instant ? 0.01 : 2);
        cam(P.cold0, 3);
      } else if (instant || dir < 0) { U.uExposure.value = 1; U.uFogFar.value = 160; sky.u.uI.value = 1; cam(P.cold1, 3); }
      else { // the slow reveal
        tween(U.uExposure, { value: 1 }, 7, ease.sine, 0.4); tween(U.uFogFar, { value: 160 }, 13, ease.inOut, 0.8); tween(sky.u.uI, { value: 1 }, 9, ease.sine, 0.5);
        rig.go(P.cold1, 16, ease.sine);
      }
      lay([G.first], () => ({ x: 1.4, y: 0.4, z: 40, s: 1.7, glow: 0, drift: 0.3, color: '#a585e6' }));
      break;
    }
    case 'identity': {
      const pts = G.trace.map((_, j) => { const t = j / (G.trace.length - 1); const x = 250 + t * 1420; return { x, y: 512 + Math.sin(t * Math.PI * 2.6 + 0.4) * 34 + Math.sin(t * 17) * 6 }; });
      const W = formation(P.identity, 26, pts);
      const s = pxToWorld(world.camera, 26) * 14;
      lay(G.trace, (a, j) => { const n = W[Math.min(j + 1, W.length - 1)], p = W[Math.max(j - 1, 0)]; const ang = Math.atan2(n.y - p.y, n.x - p.x);
        return { x: W[j].x, y: W[j].y, z: W[j].z, s, align: 1, ax: 0, ay: 0, az: ang, drift: 0.02, color: j % 7 === 0 ? '#d8c4fa' : '#a585e6', glow: 0, order: j / G.trace.length }; }, { stagger: 1.6, dur: 3.2 * T });
      cam(P.identity, 5);
      break;
    }
    case 'problem': cam(P.problem, 4.5); break;
    case 'dataset': {
      cam(P.dataset, 4.5);
      const area = step >= 4 ? { x0: 1180, x1: 1800, y0: 130, y1: 480 } : { x0: 1180, x1: 1800, y0: 300, y1: 900 };
      const D = 30, px = pxToWorld(world.camera, D);
      let slots;
      const grid = (n, x0, x1, y0, y1, cols) => { const rows = Math.ceil(n / cols); const out = []; for (let k = 0; k < n; k++) { const c = k % cols, r = Math.floor(k / cols); out.push({ x: x0 + (cols === 1 ? 0 : (c / (cols - 1)) * (x1 - x0)), y: y0 + (rows === 1 ? 0 : (r / (rows - 1)) * (y1 - y0)) }); } return out; };
      const people = G.people;
      let pts = [], cols = [], vis = [];
      const testCol = '#E89A6E', devCol = '#70a4d5';
      if (step === 0) { pts = grid(131, area.x0, area.x1, area.y0, area.y1, 13); cols = people.map(() => '#c7b0f4'); vis = people.map(() => 1); }
      else if (step === 1) { const g = grid(93, area.x0, area.x1, area.y0, area.y1, 12); pts = people.map((_, k) => (k < 93 ? g[k] : { x: area.x0 + rand(k, 3) * 600, y: area.y1 + 120 })); cols = people.map((_, k) => (k < 93 ? '#c7b0f4' : '#3a2f5a')); vis = people.map((_, k) => (k < 93 ? 1 : 0)); }
      else {
        const midX = area.x0 + (area.x1 - area.x0) * 0.66;
        const gd = grid(75, area.x0, midX - 50, area.y0, area.y1, 8), gt = grid(18, midX + 40, area.x1, area.y0, area.y1, 3);
        pts = people.map((_, k) => (k < 75 ? gd[k] : k < 93 ? gt[k - 75] : { x: area.x0 + rand(k, 3) * 600, y: area.y1 + 140 }));
        vis = people.map((_, k) => (k < 93 ? 1 : 0));
        cols = people.map((_, k) => {
          if (k >= 93) return '#3a2f5a';
          if (step === 2) return k < 75 ? devCol : testCol;
          if (k < 75) return k < 34 ? '#b896ff' : k < 56 ? '#4f9be6' : '#3d3555';
          const t = k - 75; return t < 8 ? '#b896ff' : t < 13 ? '#4f9be6' : '#3d3555';
        });
      }
      const W = formation(P.dataset, D, pts);
      lay(people, (a, k) => ({ x: W[k].x, y: W[k].y, z: W[k].z, s: vis[k] ? px * 15 : 0.0001, color: cols[k], drift: 0.0, glow: step >= 3 && k >= 75 && k < 88 ? 0.25 : 0, fade: vis[k] ? 0 : 1, order: k / 131 }), { stagger: 0.9, dur: 2.4 * T });
      break;
    }
    case 'method': {
      cam(P.method, 4);
      const colX = [270, 690, 1110, 1530];
      const W = formation(P.method, 34, G.net.map((_, j) => { const c = Math.floor(j / 11), r = j % 11; return { x: colX[c], y: 330 + r * 52 }; }));
      lay(G.net, (a, j) => (step >= Math.floor(j / 11) ? { x: W[j].x, y: W[j].y, z: W[j].z, s: 0.45, drift: 0.05, align: 1, ax: 0, ay: 0, az: 0, color: ['#70a4d5', '#aa82e8', '#d8c4fa', '#e8b66e'][Math.floor(j / 11)], glow: Math.floor(j / 11) === 3 ? 0.4 : 0 } : ECO(a)));
      break;
    }
    case 'c1': {
      cam(P.c1, instant ? 0 : 4);
      if (step === 0) {
        const r = mae.getBoundingClientRect(); const sx = r.width / mae.W, sy = r.height / mae.H;
        const dots = mae.dotPositions('full');
        const D = 20;
        const W = rig.atPose(P.c1, (c) => dots.map((d) => screenToWorld(c, r.left + d.x * sx, r.top + d.y * sy, D)));
        const s = pxToWorld(world.camera, D) * 9 * sx * 2.1;
        const morph = !instant && dir > 0;
        if (morph) {
          mae.classList.add('pre');
          lay(G.heroes, (a, j) => ({ x: W[j].x, y: W[j].y, z: W[j].z, s, drift: 0, align: 1, ax: 0, ay: 0, az: 0, glow: dots[j].best ? 1 : 0, color: dots[j].group === 'baseline' ? '#d8c4fa' : dots[j].group === 'clinical' ? '#70a4d5' : '#aa82e8', order: j / 11 }), { dur: 3, stagger: 1.2, fnEase: ease.quint });
          maeTimer = setTimeout(() => { mae.classList.remove('pre'); swarm.layout(() => ({ s: 0.0001, fade: 1 }), { list: G.heroes, dur: 1.2, stagger: 0.2 }); }, 4300);
          G.heroes.forEach((a) => keep.add(a));
        }
      }
      break;
    }
    case 'c2': {
      cam(step === 1 ? P.c2b : P.c2, step === 1 ? 3.5 : 4.5);
      const centre = rig.atPose(P.c2, (c) => { const w = stageToWin(step >= 2 ? 520 : 1300, 560); return screenToWorld(c, w.x, w.y, 34); });
      pathPts.u.uC.value.copy(centre);
      lay(G.species, (a, j) => { const th = rand(j, 21) * Math.PI * 2, ph = Math.acos(2 * rand(j, 22) - 1), R = 4 + rand(j, 23) * 6;
        return { x: centre.x + Math.sin(ph) * Math.cos(th) * R, y: centre.y + Math.sin(ph) * Math.sin(th) * R, z: centre.z + Math.cos(ph) * R, s: 0.55, drift: 0.25, fade: step >= 1 ? 0.72 : 0, glow: 0 }; }, { stagger: 1.4, dur: 3.4 * T });
      const hit = rig.atPose(step === 1 ? P.c2b : P.c2, (c) => { const w = stageToWin(step === 1 ? 1340 : step >= 2 ? 520 : 1300, step === 1 ? 470 : 560); return screenToWorld(c, w.x, w.y, step === 1 ? 14 : 34); });
      lay([G.rbic], () => ({ x: hit.x, y: hit.y, z: hit.z, s: step === 1 ? 1.5 : 0.7, glow: step >= 1 ? 1 : 0, fade: 0, drift: 0.05, spin: 0.5, color: '#e8b66e' }));
      const gW = G.guilds.map((_, j) => { const t = (j / 7) * Math.PI * 2; return { x: centre.x + Math.cos(t) * 15, y: centre.y + Math.sin(t) * 4, z: centre.z + Math.sin(t) * 15 }; });
      lay(G.guilds, (a, j) => ({ ...gW[j], s: 1.1, color: '#d8c4fa', fade: step >= 1 ? 0.7 : 0, drift: 0.2 }));
      break;
    }
    case 'c3': cam(P.c3, 4.5); break;
    case 'reveal': cam(P.reveal, instant ? 0 : 8); break;
    case 'close': {
      cam(P.close, instant ? 0 : 7);
      lay([G.first], () => ({ x: 7, y: -4.2, z: 40, s: 1.4, glow: 0.15, drift: 0.3, color: '#a585e6' }));
      const pts = G.trace.map((_, j) => { const t = j / (G.trace.length - 1); return { x: 520 + t * 880, y: 812 + Math.sin(t * Math.PI * 2.6 + 0.4) * 14 }; });
      const W = formation(P.close, 26, pts); const s = pxToWorld(world.camera, 26) * 9;
      lay(G.trace, (a, j) => { const n = W[Math.min(j + 1, W.length - 1)], p = W[Math.max(j - 1, 0)];
        return { x: W[j].x, y: W[j].y, z: W[j].z, s, align: 1, ax: 0, ay: 0, az: Math.atan2(n.y - p.y, n.x - p.x), drift: 0.02, color: '#a585e6', order: j / G.trace.length }; }, { stagger: 2, dur: 4 * T });
      break;
    }
  }
  // everyone not placed by this scene returns home
  const CLEAR = { close: 13, problem: 12, dataset: 16, method: 16, c1: 18, c3: 18, identity: 8 };
  const homeFn = CLEAR[id] ? ecoClear(P[id], CLEAR[id]) : ECO;
  swarm.layout(homeFn, { list: swarm.agents.filter((a) => !keep.has(a)), instant, dur: 4 * T, stagger: 1.2 });
}

const deck = createDeck({
  deckName: 'A · Microscopic Odyssey', variant: 'A', cues,
  stepsPerScene: { identity: 4, problem: 3, dataset: 5, method: 4, c1: 5, c2: 5, c3: 5, reveal: 5, close: 1 },
  onChange: (e) => direct(e),
});

// ---------- loop ----------
let last = performance.now(), time = 0;
function frame(now) {
  const dt = Math.min(0.05, (now - last) / 1000); last = now;
  tick(dt, true);
  requestAnimationFrame(frame);
}
// test hook: advance animation time without waiting for frames
if (window.__mt) window.__mt.advance = (sec) => { for (let k = 0; k < sec * 30; k++) tick(1 / 30, false); tick(0, true); };
function tick(dt, draw) {
  time += dt;
  stepTweens(dt);
  if (world) {
    U.uTime.value = time;
    rig.update(dt, time); swarm.update(dt, time); snow.update(world.camera);
    pathPts.u.uPR.value = world.renderer.getPixelRatio();
    lines.mat.opacity = lines.o.v;
    if (lines.o.v > 0.001) {
      const pos = lines.l.geometry.attributes.position;
      lines.pairs.forEach(([a, b], k) => { pos.setXYZ(k * 2, a.cur.x, a.cur.y, a.cur.z); pos.setXYZ(k * 2 + 1, b.cur.x, b.cur.y, b.cur.z); });
      pos.needsUpdate = true;
    }
    if (draw) world.render(dt);
  }
}
requestAnimationFrame((t) => { last = t; frame(t); setTimeout(() => $('#loading').classList.add('done'), 300); });

setTimeout(() => document.getElementById('loading').classList.add('done'), 2500); // loading fallback
