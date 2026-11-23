import * as THREE from "three";
import { useMemo, useRef } from "react";
import { useFrame, useThree } from "@react-three/fiber";
import { world } from "../director";
import { SETS } from "../chapters";
import { PALETTE, filamentMaterial, syncFog } from "../materials";
import { getSiteData } from "../data";
import { ui } from "../store";

/* The IBD development out-of-fold forecasts of the final model (site_data.c3.rows), sorted by forecast, wrapped on
 * a curved wall. The ribbon shows the U0 cross-conformal bounds; when the export carries U2 bounds (conformalMode
 * "U2") it can morph to them on the GPU. U2 and U3 are absent from the default export: every U2 attribute then
 * falls back to the U0 bounds and the abstention gates are not built. */
const R = 10, TH0 = -1.95, TH1 = 1.95;
const Y = (v) => (v - 0.2) * 2.05 + 0.3;
const FLARE = Math.log10(251);

const COMMON = /* glsl */ `
  uniform float uMix, uU3, uAcc, uTime; uniform vec3 fogColor; uniform float fogDensity;
  vec3 arc(float th, float y) { return vec3(${R.toFixed(1)} * sin(th), (y - 0.2) * 2.05 + 0.3, -${R.toFixed(1)} * cos(th)); }`;

export function ArenaSet() {
  const group = useRef();
  const scene = useThree((s) => s.scene);
  const site = getSiteData();
  const rows = useMemo(() => (site ? [...site.c3.rows].sort((a, b) => a.yHat - b.yHat) : []), [site]);
  const uniforms = useMemo(() => ({ uMix: { value: 0 }, uU3: { value: 0 }, uAcc: { value: 0.5 }, uTime: { value: 0 }, fogColor: { value: new THREE.Color() }, fogDensity: { value: 0 } }), []);

  const band = useMemo(() => {
    const n = rows.length; if (!n) return null;
    const A = (k) => new Float32Array(n * 2 * k);
    const th = A(1), lo1 = A(1), hi1 = A(1), lo2 = A(1), hi2 = A(1), edge = A(1), miss1 = A(1), miss2 = A(1), pos = A(3);
    rows.forEach((r, i) => {
      const t = THREE.MathUtils.lerp(TH0, TH1, i / (n - 1));
      const [l2, h2] = [r.u2Lo ?? r.u0Lo, r.u2Hi ?? r.u0Hi];
      for (let e = 0; e < 2; e++) {
        const k = i * 2 + e; th[k] = t; lo1[k] = r.u0Lo; hi1[k] = r.u0Hi; lo2[k] = l2; hi2[k] = h2; edge[k] = e;
        miss1[k] = r.y < r.u0Lo || r.y > r.u0Hi ? 1 : 0; miss2[k] = r.y < l2 || r.y > h2 ? 1 : 0;
      }
    });
    const idx = []; for (let i = 0; i < n - 1; i++) { const a = i * 2; idx.push(a, a + 2, a + 1, a + 1, a + 2, a + 3); }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    Object.entries({ aTh: th, aLo1: lo1, aHi1: hi1, aLo2: lo2, aHi2: hi2, aEdge: edge, aMiss1: miss1, aMiss2: miss2 }).forEach(([k, v]) => g.setAttribute(k, new THREE.BufferAttribute(v, 1)));
    g.setIndex(idx);
    const m = new THREE.ShaderMaterial({
      uniforms: { ...uniforms, uA: { value: PALETTE.muted.clone() }, uB: { value: PALETTE.accent.clone() } },
      vertexShader: COMMON + /* glsl */ `
        attribute float aTh, aLo1, aHi1, aLo2, aHi2, aEdge, aMiss1, aMiss2; varying float vEdge, vMiss, vFog;
        void main() {
          float lo = mix(aLo1, aLo2, uMix), hi = mix(aHi1, aHi2, uMix);
          vec3 p = arc(aTh, mix(lo, hi, aEdge));
          vEdge = aEdge; vMiss = mix(aMiss1, aMiss2, uMix);
          vec4 mv = modelViewMatrix * vec4(p, 1.0); vFog = -mv.z; gl_Position = projectionMatrix * mv;
        }`,
      fragmentShader: COMMON + /* glsl */ `
        uniform vec3 uA, uB; varying float vEdge, vMiss, vFog;
        void main() {
          float rim = pow(abs(vEdge * 2.0 - 1.0), 10.0);
          vec3 col = mix(uA, uB, uMix) * (0.5 + rim * 2.6);
          float a = (0.13 + rim * 0.65) * (1.0 - vMiss * 0.8);
          float f = 1.0 - exp(-fogDensity * fogDensity * vFog * vFog);
          gl_FragColor = vec4(mix(col, fogColor, f), a * (1.0 - f));
        }`,
      transparent: true, depthWrite: false, side: THREE.DoubleSide, toneMapped: false, fog: true,
    });
    return { g, m };
  }, [rows, uniforms]);

  const dots = useMemo(() => {
    const n = rows.length; if (!n) return null;
    const g = new THREE.InstancedBufferGeometry().copy(new THREE.IcosahedronGeometry(1, 2)); g.instanceCount = n;
    const th = new Float32Array(n), y = new Float32Array(n), m1 = new Float32Array(n), m2 = new Float32Array(n), fl = new Float32Array(n);
    rows.forEach((r, i) => {
      const [l2, h2] = [r.u2Lo ?? r.u0Lo, r.u2Hi ?? r.u0Hi];
      th[i] = THREE.MathUtils.lerp(TH0, TH1, i / (n - 1)); y[i] = r.y; m1[i] = r.y < r.u0Lo || r.y > r.u0Hi ? 1 : 0; m2[i] = r.y < l2 || r.y > h2 ? 1 : 0;
      fl[i] = r.indexFc >= 250 ? 1 : 0;   // stratified by the index-visit FC (known at forecast time), never the outcome
    });
    Object.entries({ iTh: th, iY: y, iM1: m1, iM2: m2, iFl: fl }).forEach(([k, v]) => g.setAttribute(k, new THREE.InstancedBufferAttribute(v, 1)));
    const m = new THREE.ShaderMaterial({
      uniforms: { ...uniforms, uInk: { value: PALETTE.ink.clone() }, uHot: { value: PALETTE.accent.clone() } },
      vertexShader: COMMON + /* glsl */ `
        attribute float iTh, iY, iM1, iM2, iFl; varying float vMiss, vFl, vFog;
        void main() {
          vMiss = mix(iM1, iM2, uMix); vFl = iFl;
          float s = (iFl > 0.5 ? 0.075 : 0.05) * (1.0 + vMiss * 0.6 * (0.8 + 0.2 * sin(uTime * 4.0 + iTh * 30.0)));
          vec3 p = arc(iTh, iY) + position * s;
          vec4 mv = modelViewMatrix * vec4(p, 1.0); vFog = -mv.z; gl_Position = projectionMatrix * mv;
        }`,
      fragmentShader: COMMON + /* glsl */ `
        uniform vec3 uInk, uHot; varying float vMiss, vFl, vFog;
        void main() {
          vec3 col = mix(uInk * (vFl > 0.5 ? 1.6 : 0.9), uHot * 3.2, vMiss);
          float f = 1.0 - exp(-fogDensity * fogDensity * vFog * vFog);
          gl_FragColor = vec4(mix(col, fogColor, f), 1.0);
        }`,
      toneMapped: false, fog: true,
    });
    return { g, m };
  }, [rows, uniforms]);

  const gates = useMemo(() => {
    // only when the export carries U3 (rej + U2 bounds): every forecast withheld at some acceptance target gets a gate
    const abst = rows.map((r, i) => ({ r, i })).filter(({ r }) => r.rej != null && r.u2Lo != null && r.rej > 0); if (!abst.length) return null;
    const g = new THREE.InstancedBufferGeometry().copy(new THREE.PlaneGeometry(1, 1).translate(0, 0.5, 0)); g.instanceCount = abst.length;
    const th = new Float32Array(abst.length), lo = new Float32Array(abst.length), hi = new Float32Array(abst.length), rej = new Float32Array(abst.length);
    abst.forEach(({ r, i }, k) => { th[k] = THREE.MathUtils.lerp(TH0, TH1, i / (rows.length - 1)); lo[k] = r.u2Lo; hi[k] = r.u2Hi; rej[k] = r.rej; });
    Object.entries({ iTh: th, iLo: lo, iHi: hi, iRej: rej }).forEach(([k, v]) => g.setAttribute(k, new THREE.InstancedBufferAttribute(v, 1)));
    const w = ((TH1 - TH0) * R) / rows.length;
    const m = new THREE.ShaderMaterial({
      uniforms: { ...uniforms, uPlum: { value: PALETTE.plum.clone() }, uHot: { value: PALETTE.accent.clone() } },
      vertexShader: COMMON + /* glsl */ `
        attribute float iTh, iLo, iHi, iRej; varying float vV;
        void main() {
          vV = position.y;
          float closed = 1.0 - smoothstep(iRej - 0.03, iRej + 0.03, uAcc);   // withheld once the kept share falls to iRej
          float h = (iHi - iLo) * uU3 * closed;
          vec3 base = arc(iTh, iLo);
          vec3 tangent = normalize(vec3(cos(iTh), 0.0, sin(iTh)));
          vec3 p = base + tangent * position.x * ${w.toFixed(4)} * 1.05 + vec3(0.0, position.y * h * 2.05, 0.0) + normalize(vec3(-sin(iTh), 0.0, cos(iTh))) * 0.06;
          gl_Position = projectionMatrix * modelViewMatrix * vec4(p, 1.0);
        }`,
      fragmentShader: COMMON + /* glsl */ `
        uniform vec3 uPlum, uHot; varying float vV;
        void main() { float top = smoothstep(0.96, 1.0, vV); gl_FragColor = vec4(mix(uPlum * 1.4, uHot * 2.5, top), (0.78 + top * 0.2) * step(0.002, uU3)); }`,
      transparent: true, depthWrite: false, side: THREE.DoubleSide, toneMapped: false,
    });
    return { g, m };
  }, [rows, uniforms]);

  const spine = useMemo(() => {
    if (!rows.length) return null;
    const pts = rows.filter((_, i) => i % 3 === 0).map((r, k, arr) => { const t = THREE.MathUtils.lerp(TH0, TH1, (k * 3) / (rows.length - 1)); void arr; return new THREE.Vector3(R * Math.sin(t), Y(r.yHat), -R * Math.cos(t)); });
    return { g: new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 400, 0.018, 6, false), m: filamentMaterial({ color: PALETTE.bone, intensity: 0.9 }) };
  }, [rows]);

  const flareLine = useMemo(() => {
    const pts = Array.from({ length: 80 }, (_, k) => { const t = THREE.MathUtils.lerp(TH0, TH1, k / 79); return new THREE.Vector3((R + 0.25) * Math.sin(t), Y(FLARE), -(R + 0.25) * Math.cos(t)); });
    return { g: new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 160, 0.008, 4, false), m: filamentMaterial({ color: PALETTE.accent, intensity: 0.7 }) };
  }, []);

  useFrame((state, dt) => {
    const on = world.sets.arena > 0; group.current.visible = on; if (!on) return;
    const s = ui.get();
    uniforms.uMix.value = THREE.MathUtils.damp(uniforms.uMix.value, s.uMode === "U2" ? 1 : 0, 2.4, dt);
    uniforms.uU3.value = THREE.MathUtils.damp(uniforms.uU3.value, s.u3 ? 1 : 0, 2.8, dt);
    uniforms.uAcc.value = THREE.MathUtils.damp(uniforms.uAcc.value, s.u3 ? s.acc : 1, 2.2, dt);
    uniforms.uTime.value = state.clock.elapsedTime;
    if (scene.fog) { uniforms.fogColor.value.copy(scene.fog.color); uniforms.fogDensity.value = scene.fog.density; }
    if (spine) syncFog(spine.m, scene); syncFog(flareLine.m, scene);
  });

  return (
    <group ref={group} position={SETS.arena} name="arena-set">
      {band && <mesh geometry={band.g} material={band.m} frustumCulled={false} renderOrder={2} />}
      {dots && <mesh geometry={dots.g} material={dots.m} frustumCulled={false} />}
      {gates && <mesh geometry={gates.g} material={gates.m} frustumCulled={false} renderOrder={3} />}
      {spine && <mesh geometry={spine.g} material={spine.m} />}
      <mesh geometry={flareLine.g} material={flareLine.m} />
      <mesh rotation={[-Math.PI / 2, 0, 0]} position={[0, -0.2, 0]}>
        <circleGeometry args={[16, 96]} />
        <meshStandardMaterial color="#160911" roughness={0.85} metalness={0} />
      </mesh>
    </group>
  );
}
