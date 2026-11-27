// Procedural microbial world for the MICRO-TRACE decks (Three.js 0.170).
// All organisms are generated illustrations, not microscopy.
import * as THREE from 'three';
import { mergeGeometries } from 'three/addons/utils/BufferGeometryUtils.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { RenderPass } from 'three/addons/postprocessing/RenderPass.js';
import { UnrealBloomPass } from 'three/addons/postprocessing/UnrealBloomPass.js';
import { ease, clamp } from './engine.js';

THREE.ColorManagement.enabled = false; // colours below are display-referred

export const PAL = {
  void: 0x080711, deep: 0x17122b, indigo: 0x35205b, violet: 0x7445b5, lav: 0xaa82e8, pale: 0xd8c4fa, blue: 0x70a4d5, amber: 0xe8b66e, fog: 0x0f0b1f,
};

// ---------------- renderer ----------------
export function createWorld(canvas, { bloom = 0.5, fogNear = 30, fogFar = 160, fov = 42 } = {}) {
  const renderer = new THREE.WebGLRenderer({ canvas, antialias: true, powerPreference: 'high-performance' });
  renderer.outputColorSpace = THREE.LinearSRGBColorSpace;
  renderer.setClearColor(PAL.void, 1);
  let pr = Math.min(devicePixelRatio || 1, 1.5);
  renderer.setPixelRatio(pr);
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(fov, innerWidth / innerHeight, 0.1, 900);
  const uniforms = {
    uTime: { value: 0 }, uFog: { value: new THREE.Color(PAL.fog) }, uFogNear: { value: fogNear }, uFogFar: { value: fogFar },
    uKeyDir: { value: new THREE.Vector3(0.35, 0.8, 0.45).normalize() }, uKey: { value: new THREE.Color(0xb391f0) },
    uFill: { value: new THREE.Color(PAL.blue) }, uRim: { value: new THREE.Color(0x9d76e6) }, uHi: { value: new THREE.Color(PAL.amber) },
    uExposure: { value: 1 },
  };
  let composer = null, bloomPass = null;
  if (bloom > 0) {
    composer = new EffectComposer(renderer);
    composer.addPass(new RenderPass(scene, camera));
    bloomPass = new UnrealBloomPass(new THREE.Vector2(innerWidth / 2, innerHeight / 2), bloom, 0.55, 0.62);
    composer.addPass(bloomPass);
  }
  function resize() {
    camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix();
    renderer.setSize(innerWidth, innerHeight, false);
    if (composer) { composer.setPixelRatio(pr); composer.setSize(innerWidth, innerHeight); }
  }
  addEventListener('resize', resize); resize();
  // adaptive resolution for ordinary laptops
  let acc = 0, frames = 0;
  function adapt(dt) {
    acc += dt; frames++;
    if (acc > 2) {
      const ms = (acc / frames) * 1000; acc = 0; frames = 0;
      const old = pr;
      if (ms > 26 && pr > 0.6) pr = Math.max(0.6, pr - 0.15);
      else if (ms < 15 && pr < Math.min(devicePixelRatio || 1, 1.5)) pr = Math.min(Math.min(devicePixelRatio || 1, 1.5), pr + 0.1);
      if (pr !== old) { renderer.setPixelRatio(pr); resize(); }
    }
  }
  return {
    THREE, renderer, scene, camera, uniforms, bloomPass,
    render(dt) { adapt(dt); composer ? composer.render(dt) : renderer.render(scene, camera); },
  };
}

// ---------------- noise helpers for geometry ----------------
function h3(x, y, z) { const s = Math.sin(x * 127.1 + y * 311.7 + z * 74.7) * 43758.5453; return s - Math.floor(s); }
function vnoise(x, y, z) {
  const ix = Math.floor(x), iy = Math.floor(y), iz = Math.floor(z), fx = x - ix, fy = y - iy, fz = z - iz;
  const u = fx * fx * (3 - 2 * fx), v = fy * fy * (3 - 2 * fy), w = fz * fz * (3 - 2 * fz);
  let r = 0;
  for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) for (let c = 0; c < 2; c++)
    r += h3(ix + a, iy + b, iz + c) * (a ? u : 1 - u) * (b ? v : 1 - v) * (c ? w : 1 - w);
  return r;
}
function bumpify(g, amp = 0.03, freq = 7) {
  const p = g.attributes.position, n = g.attributes.normal;
  for (let i = 0; i < p.count; i++) {
    const x = p.getX(i), y = p.getY(i), z = p.getZ(i);
    const d = (vnoise(x * freq, y * freq, z * freq) - 0.5) * 2 * amp + (vnoise(x * freq * 3, y * freq * 3, z * freq * 3) - 0.5) * amp * 0.5;
    p.setXYZ(i, x + n.getX(i) * d, y + n.getY(i) * d, z + n.getZ(i) * d);
  }
  g.computeVertexNormals(); return g;
}
function strip(g) { const k = g.index ? g.toNonIndexed() : g; for (const a of Object.keys(k.attributes)) if (!['position', 'normal'].includes(a)) k.deleteAttribute(a); return k; }

function flagellum(from, dir, len = 2.6, r = 0.035, turns = 3.2, amp = 0.16) {
  const pts = [];
  const side = new THREE.Vector3(0, 0, 1).cross(dir).normalize(); if (side.lengthSq() < 0.1) side.set(1, 0, 0);
  const up = dir.clone().cross(side).normalize();
  for (let i = 0; i <= 48; i++) {
    const t = i / 48, a = t * turns * Math.PI * 2, ramp = Math.min(1, t * 4);
    pts.push(from.clone().addScaledVector(dir, t * len).addScaledVector(side, Math.cos(a) * amp * ramp).addScaledVector(up, Math.sin(a) * amp * ramp));
  }
  return new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 48, r, 5, false);
}

// Builds the library of morphotypes (unit-ish scale, long axis = x)
export function buildMorphotypes() {
  const T = {};
  // Rod (bacillus) with polar flagellum and short pili
  {
    const body = bumpify(new THREE.CapsuleGeometry(0.42, 1.5, 10, 20).rotateZ(Math.PI / 2), 0.03, 5);
    const parts = [strip(body)];
    parts.push(strip(flagellum(new THREE.Vector3(1.15, 0, 0), new THREE.Vector3(1, 0, 0), 2.8)));
    for (let i = 0; i < 26; i++) {
      const a = h3(i, 1, 2) * Math.PI * 2, x = (h3(i, 3, 4) - 0.5) * 1.6;
      const n = new THREE.Vector3(0, Math.cos(a), Math.sin(a));
      const base = new THREE.Vector3(x, 0, 0).addScaledVector(n, 0.4);
      const c = new THREE.CylinderGeometry(0.008, 0.012, 0.32, 3);
      c.translate(0, 0.16, 0);
      c.applyQuaternion(new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 1, 0), n));
      c.translate(base.x, base.y, base.z);
      parts.push(strip(c));
    }
    T.rod = mergeGeometries(parts);
  }
  // Coccus (sphere) with fine surface
  T.coccus = strip(bumpify(new THREE.SphereGeometry(0.55, 28, 20), 0.035, 6));
  // Chain of cocci (streptococcus-like)
  {
    const parts = [];
    for (let i = 0; i < 5; i++) {
      const s = bumpify(new THREE.SphereGeometry(0.4, 18, 14), 0.03, 6);
      s.scale(1.08, 0.94, 0.94); s.translate((i - 2) * 0.74, Math.sin(i * 1.3) * 0.12, Math.cos(i * 0.9) * 0.1);
      parts.push(strip(s));
    }
    T.chain = mergeGeometries(parts);
  }
  // Vibrio (curved rod) with flagellum
  {
    const pts = []; for (let i = 0; i <= 20; i++) { const t = i / 20 - 0.5; pts.push(new THREE.Vector3(t * 2.0, -Math.cos(t * 2.4) * 0.45, 0)); }
    const curve = new THREE.CatmullRomCurve3(pts);
    const tube = bumpify(new THREE.TubeGeometry(curve, 30, 0.3, 14, false), 0.02, 6);
    const a = new THREE.SphereGeometry(0.3, 14, 10); a.translate(pts[0].x, pts[0].y, 0);
    const b = new THREE.SphereGeometry(0.3, 14, 10); b.translate(pts[20].x, pts[20].y, 0);
    const end = pts[20], prev = pts[19];
    T.vibrio = mergeGeometries([strip(tube), strip(a), strip(b), strip(flagellum(end, end.clone().sub(prev).normalize(), 2.2, 0.03))]);
  }
  // Spirillum (helical)
  {
    const pts = []; for (let i = 0; i <= 80; i++) { const t = i / 80; pts.push(new THREE.Vector3((t - 0.5) * 3.4, Math.cos(t * Math.PI * 5) * 0.28, Math.sin(t * Math.PI * 5) * 0.28)); }
    const tube = new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 120, 0.17, 10, false);
    const a = new THREE.SphereGeometry(0.17, 10, 8); a.translate(pts[0].x, pts[0].y, pts[0].z);
    const b = new THREE.SphereGeometry(0.17, 10, 8); b.translate(pts[80].x, pts[80].y, pts[80].z);
    T.spiral = mergeGeometries([strip(tube), strip(a), strip(b)]);
  }
  // Plain bacillus (capsule only) — stretches cleanly into an interval bar
  T.bacillus = strip(bumpify(new THREE.CapsuleGeometry(0.4, 1.2, 8, 14).rotateZ(Math.PI / 2), 0.025, 5));
  // Data node (used when an organism becomes a data point)
  T.node = strip(new THREE.IcosahedronGeometry(0.5, 3));
  return T;
}

const VERT = /* glsl */`
attribute float aGlow; attribute float aFade;
varying vec3 vN; varying vec3 vP; varying vec3 vObj; varying vec3 vCol; varying float vGlow; varying float vFade; varying float vDepth;
void main(){
  mat4 im = mat4(1.0);
  #ifdef USE_INSTANCING
    im = instanceMatrix;
  #endif
  vec4 wp = modelMatrix * im * vec4(position,1.0);
  vN = normalize(mat3(modelMatrix) * mat3(im) * normal);
  vP = wp.xyz; vObj = position;
  vCol = vec3(1.0);
  #ifdef USE_INSTANCING_COLOR
    vCol = instanceColor;
  #endif
  vGlow = aGlow; vFade = aFade;
  vec4 mv = viewMatrix * wp; vDepth = -mv.z;
  gl_Position = projectionMatrix * mv;
}`;
const FRAG = /* glsl */`
uniform vec3 uKeyDir; uniform vec3 uKey; uniform vec3 uFill; uniform vec3 uRim; uniform vec3 uHi; uniform vec3 uFog;
uniform float uFogNear; uniform float uFogFar; uniform float uTime; uniform float uExposure;
varying vec3 vN; varying vec3 vP; varying vec3 vObj; varying vec3 vCol; varying float vGlow; varying float vFade; varying float vDepth;
float hash(vec3 p){ p = fract(p*0.3183099+.1); p*=17.0; return fract(p.x*p.y*p.z*(p.x+p.y+p.z)); }
float noise(vec3 x){ vec3 i=floor(x); vec3 f=fract(x); f=f*f*(3.0-2.0*f);
  return mix(mix(mix(hash(i),hash(i+vec3(1,0,0)),f.x),mix(hash(i+vec3(0,1,0)),hash(i+vec3(1,1,0)),f.x),f.y),
             mix(mix(hash(i+vec3(0,0,1)),hash(i+vec3(1,0,1)),f.x),mix(hash(i+vec3(0,1,1)),hash(i+vec3(1,1,1)),f.x),f.y),f.z); }
void main(){
  vec3 N = normalize(vN); vec3 V = normalize(cameraPosition - vP);
  if(dot(N,V) < 0.0) N = -N;
  float n = noise(vObj*14.0)*0.6 + noise(vObj*37.0)*0.3 + noise(vObj*90.0)*0.1;
  float wrap = max((dot(N,uKeyDir)+0.4)/1.4, 0.0);
  float fill = max(dot(N, normalize(vec3(-0.7,-0.25,0.5))), 0.0);
  float facing = max(dot(N,V),0.0);
  float fres = pow(1.0 - facing, 2.4);
  vec3 alb = vCol * (0.55 + 0.75*n);
  vec3 c = alb * (0.06 + uKey*wrap*0.85) + uFill*fill*0.22*alb;
  c += uRim * fres * (0.55 + 0.45*n);                 // membrane rim / fluorescence
  c += vCol * pow(facing,4.0) * 0.10;                  // translucent core
  c += pow(max(dot(reflect(-uKeyDir,N),V),0.0), 28.0) * 0.28 * uKey;
  c = mix(c, uHi*(0.45 + 0.4*n) + uHi*fres*1.3, vGlow*0.82);
  float f = smoothstep(uFogNear, uFogFar, vDepth);
  c = mix(c, uFog, clamp(f + vFade, 0.0, 1.0));
  gl_FragColor = vec4(c*uExposure, 1.0);
}`;

export function microbeMaterial(uniforms) {
  return new THREE.ShaderMaterial({ uniforms, vertexShader: VERT, fragmentShader: FRAG });
}

// ---------------- Swarm: persistent organisms that morph between layouts ----------------
const _q = new THREE.Quaternion(), _q2 = new THREE.Quaternion(), _m = new THREE.Matrix4(), _s = new THREE.Vector3(), _e = new THREE.Euler(), _c = new THREE.Color();
export class Swarm {
  constructor(world, counts, geos = buildMorphotypes()) {
    this.world = world; this.mat = microbeMaterial(world.uniforms); this.meshes = {}; this.agents = [];
    let idx = 0;
    for (const [type, n] of Object.entries(counts)) {
      const g = geos[type].clone();
      g.setAttribute('aGlow', new THREE.InstancedBufferAttribute(new Float32Array(n), 1));
      g.setAttribute('aFade', new THREE.InstancedBufferAttribute(new Float32Array(n), 1));
      const mesh = new THREE.InstancedMesh(g, this.mat, n);
      mesh.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
      mesh.instanceColor = new THREE.InstancedBufferAttribute(new Float32Array(n * 3), 3);
      mesh.frustumCulled = false;
      world.scene.add(mesh); this.meshes[type] = mesh;
      for (let k = 0; k < n; k++) {
        const r = (j) => h3(idx, j, 7.3);
        const a = {
          i: idx++, type, k, seed: r(1),
          axis: new THREE.Vector3(r(2) - 0.5, r(3) - 0.5, r(4) - 0.5).normalize(),
          cur: { x: 0, y: 0, z: 0, s: 0, sx: 1, r: 0.6, g: 0.5, b: 0.9, glow: 0, fade: 1, drift: 1, align: 0, ax: 0, ay: 0, az: 0, spin: 1 },
          from: null, to: null, t: 0, dur: 1, delay: 0,
        };
        this.agents.push(a);
      }
    }
  }
  byType(t) { return this.agents.filter((a) => a.type === t); }
  // fn(agent, j, list) -> partial target {x,y,z,s,color,glow,fade,drift,align,ax,ay,az,spin}; list defaults to all agents
  layout(fn, { dur = 3, stagger = 0.6, list = this.agents, instant = false, fnEase = ease.inOut } = {}) {
    list.forEach((a, j) => {
      const t = fn(a, j, list); if (!t) return;
      const to = { ...a.cur };
      for (const k of ['x', 'y', 'z', 's', 'sx', 'glow', 'fade', 'drift', 'align', 'ax', 'ay', 'az', 'spin']) if (t[k] !== undefined) to[k] = t[k];
      if (t.color !== undefined) { _c.set(t.color); to.r = _c.r; to.g = _c.g; to.b = _c.b; }
      if (instant) { Object.assign(a.cur, to); a.to = null; return; }
      a.from = { ...a.cur }; a.to = to; a.t = 0; a.dur = dur * (0.8 + 0.4 * a.seed); a.delay = stagger * (t.order ?? a.seed); a.ease = fnEase;
    });
  }
  update(dt, time) {
    const counters = {};
    for (const a of this.agents) {
      if (a.to) {
        a.t += dt; const k = clamp((a.t - a.delay) / a.dur), e = a.ease(k);
        for (const p in a.to) a.cur[p] = a.from[p] + (a.to[p] - a.from[p]) * e;
        if (k >= 1) a.to = null;
      }
      const c = a.cur, mesh = this.meshes[a.type];
      const d = c.drift, sd = a.seed * 100;
      const px = c.x + d * (Math.sin(time * 0.13 + sd) * 0.9 + Math.sin(time * 0.31 + sd * 2) * 0.3);
      const py = c.y + d * (Math.sin(time * 0.11 + sd * 3) * 0.7);
      const pz = c.z + d * (Math.cos(time * 0.09 + sd * 5) * 0.8);
      _q.setFromAxisAngle(a.axis, time * 0.12 * c.spin * (0.5 + a.seed) + sd);
      _q2.setFromEuler(_e.set(c.ax, c.ay, c.az));
      _q.slerp(_q2, c.align);
      _s.setScalar(Math.max(c.s, 0.0001)); _s.x *= c.sx;
      _m.compose(new THREE.Vector3(px, py, pz), _q, _s);
      mesh.setMatrixAt(a.k, _m);
      mesh.instanceColor.setXYZ(a.k, c.r, c.g, c.b);
      mesh.geometry.attributes.aGlow.setX(a.k, c.glow);
      mesh.geometry.attributes.aFade.setX(a.k, c.fade);
      counters[a.type] = 1;
    }
    for (const t in counters) { const m = this.meshes[t]; m.instanceMatrix.needsUpdate = true; m.instanceColor.needsUpdate = true; m.geometry.attributes.aGlow.needsUpdate = true; m.geometry.attributes.aFade.needsUpdate = true; }
  }
}

// ---------------- Marine snow: infinite particle field with fake depth of field ----------------
export function marineSnow(world, { count = 7000, box = 120, focus = 18, size = 2.2, color = PAL.pale } = {}) {
  const g = new THREE.BufferGeometry(), pos = new Float32Array(count * 3), seed = new Float32Array(count);
  for (let i = 0; i < count; i++) { pos[i * 3] = (Math.random() - 0.5) * box; pos[i * 3 + 1] = (Math.random() - 0.5) * box; pos[i * 3 + 2] = (Math.random() - 0.5) * box; seed[i] = Math.random(); }
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('seed', new THREE.BufferAttribute(seed, 1));
  const u = { uTime: world.uniforms.uTime, uBox: { value: box }, uFocus: { value: focus }, uSize: { value: size }, uColor: { value: new THREE.Color(color) }, uOpacity: { value: 1 }, uCam: { value: new THREE.Vector3() }, uPR: { value: 1 }, uFogFar: world.uniforms.uFogFar };
  const mat = new THREE.ShaderMaterial({
    uniforms: u, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending,
    vertexShader: `attribute float seed; uniform float uTime,uBox,uFocus,uSize,uPR; uniform vec3 uCam; varying float vA; varying float vS;
      void main(){ vec3 p = position + vec3(sin(uTime*.05+seed*40.)*2., cos(uTime*.04+seed*30.)*1.5 + uTime*.15*(seed-.3), sin(uTime*.035+seed*20.)*2.);
        p = mod(p - uCam + uBox*.5, uBox) - uBox*.5 + uCam;
        vec4 mv = viewMatrix*vec4(p,1.); float d=-mv.z; float blur = abs(d-uFocus)/uFocus;
        float sz = uSize*(0.35+seed*0.9)*(1.0+blur*2.2);
        gl_PointSize = clamp(sz*300.0/max(d,0.5),0.5,38.0)*uPR;
        vA = (0.14+0.42*seed)/(1.0+blur*blur*7.0) * smoothstep(uBox*.5, uBox*.3, d) * smoothstep(0.3,2.0,d); vS = blur;
        gl_Position = projectionMatrix*mv; }`,
    fragmentShader: `uniform vec3 uColor; uniform float uOpacity; varying float vA; varying float vS;
      void main(){ vec2 c = gl_PointCoord-.5; float r = length(c); float soft = mix(0.12, 0.45, clamp(vS,0.,1.));
        float a = smoothstep(.5, .5-soft, r); if(a<=0.001) discard; gl_FragColor = vec4(uColor*a*vA*uOpacity, 1.); }`,
  });
  const pts = new THREE.Points(g, mat); pts.frustumCulled = false; world.scene.add(pts);
  return { points: pts, u, update(cam) { u.uCam.value.copy(cam.position); u.uPR.value = world.renderer.getPixelRatio(); } };
}

// ---------------- Backdrop: deep-violet volume with soft light shafts ----------------
export function backdrop(world, { intensity = 1 } = {}) {
  const u = { uTime: world.uniforms.uTime, uI: { value: intensity }, uTint: { value: new THREE.Color(PAL.indigo) }, uShaft: { value: 1 } };
  const m = new THREE.Mesh(new THREE.SphereGeometry(600, 48, 32), new THREE.ShaderMaterial({
    uniforms: u, side: THREE.BackSide, depthWrite: false,
    vertexShader: 'varying vec3 vD; void main(){ vD = normalize(position); gl_Position = projectionMatrix*modelViewMatrix*vec4(position,1.); }',
    fragmentShader: `uniform float uTime,uI,uShaft; uniform vec3 uTint; varying vec3 vD;
      float hash(vec2 p){return fract(sin(dot(p,vec2(127.1,311.7)))*43758.5453);}
      float n2(vec2 p){vec2 i=floor(p),f=fract(p);f=f*f*(3.-2.*f);return mix(mix(hash(i),hash(i+vec2(1,0)),f.x),mix(hash(i+vec2(0,1)),hash(i+vec2(1,1)),f.x),f.y);}
      float fbm(vec2 p){float s=0.,a=.5;for(int i=0;i<5;i++){s+=a*n2(p);p*=2.03;a*=.5;}return s;}
      void main(){ vec3 d = normalize(vD); float up = d.y*.5+.5;
        vec2 uv = vec2(atan(d.z,d.x)*1.2, d.y*2.0);
        float cloud = fbm(uv*1.6 + vec2(uTime*.004, 0.));
        vec3 c = mix(vec3(0.031,0.027,0.067), uTint*0.55, pow(up,2.2)*0.9);
        c += uTint*cloud*cloud*0.35;
        float sh = pow(n2(vec2(atan(d.z,d.x)*14., 0.)+uTime*.01),3.)*smoothstep(.35,1.,up);
        c += vec3(0.42,0.32,0.75)*sh*0.10*uShaft;
        gl_FragColor = vec4(c*uI,1.); }`,
  }));
  m.renderOrder = -10; world.scene.add(m);
  return { mesh: m, u };
}

// ---------------- camera rig: tweened poses + gentle handheld drift ----------------
export class CamRig {
  constructor(camera) {
    this.cam = camera; this.p = { x: 0, y: 0, z: 30, lx: 0, ly: 0, lz: 0, fov: camera.fov, roll: 0, drift: 1 };
    this.from = null; this.to = null; this.t = 0; this.dur = 1;
  }
  go(pose, dur = 3.5, fn = ease.inOut) { this.from = { ...this.p }; this.to = { ...this.p, ...pose }; this.t = 0; this.dur = dur; this.fn = fn; }
  set(pose) { Object.assign(this.p, pose); this.to = null; }
  // run fn with the camera placed exactly at `pose` (no drift), then restore — for projecting layout targets
  atPose(pose, fn) {
    const c = this.cam, sp = c.position.clone(), sq = c.quaternion.clone(), sf = c.fov, su = c.up.clone();
    const p = { ...this.p, ...(this.to || {}), ...pose };
    c.position.set(p.x, p.y, p.z); c.up.set(Math.sin(p.roll), Math.cos(p.roll), 0); c.lookAt(p.lx, p.ly, p.lz);
    c.fov = p.fov; c.updateProjectionMatrix(); c.updateMatrixWorld(true);
    const r = fn(c);
    c.position.copy(sp); c.quaternion.copy(sq); c.fov = sf; c.up.copy(su); c.updateProjectionMatrix(); c.updateMatrixWorld(true);
    return r;
  }
  update(dt, time) {
    if (this.to) { this.t += dt; const k = clamp(this.t / this.dur), e = this.fn(k); for (const q in this.to) this.p[q] = this.from[q] + (this.to[q] - this.from[q]) * e; if (k >= 1) this.to = null; }
    const p = this.p, d = p.drift;
    this.cam.position.set(p.x + Math.sin(time * 0.21) * 0.25 * d, p.y + Math.sin(time * 0.17 + 1) * 0.18 * d, p.z);
    this.cam.up.set(Math.sin(p.roll), Math.cos(p.roll), 0);
    this.cam.lookAt(p.lx + Math.sin(time * 0.13) * 0.12 * d, p.ly, p.lz);
    if (Math.abs(this.cam.fov - p.fov) > 0.001) { this.cam.fov = p.fov; this.cam.updateProjectionMatrix(); }
  }
}

// window pixel -> world point at a given distance in front of camera
export function screenToWorld(camera, x, y, dist) {
  const v = new THREE.Vector3((x / innerWidth) * 2 - 1, -(y / innerHeight) * 2 + 1, 0.5).unproject(camera);
  const dir = v.sub(camera.position).normalize();
  const fwd = new THREE.Vector3(); camera.getWorldDirection(fwd);
  return camera.position.clone().addScaledVector(dir, dist / dir.dot(fwd));
}
// world units per window pixel at a given distance
export function pxToWorld(camera, dist) { return (2 * Math.tan((camera.fov * Math.PI) / 360) * dist) / innerHeight; }

export const rand = (i, j = 0) => h3(i, j, 3.1);
