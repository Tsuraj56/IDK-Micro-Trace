import * as THREE from "three";
import { useEffect, useMemo, useRef } from "react";
import { useFrame, useThree } from "@react-three/fiber";
import { useGLTF, Html } from "@react-three/drei";
import { world } from "../director";
import { SETS } from "../chapters";
import { PALETTE, filamentMaterial, patchMucosa, patchVilli, syncFog } from "../materials";
import { getSiteData, fc2log, boardModels } from "../data";
import { rig, ui, useUI } from "../store";
import { TIERS } from "../quality";
import { board as boardSpec } from "../../content/story";

const H = (y) => 1.15 + y * 0.82;          // log10(FC+1) -> height above the mucosa
const X0 = -6.2, X1 = 5.4, ZR = -1.9;      // trajectory runs from the ileal villi to the colonic crypts

function trajectoryGeometry(visits, override) {
  const n = visits.length;
  const xs = Array.from({ length: n + 1 }, (_, k) => THREE.MathUtils.lerp(X0, X1, k / n));
  const obs = visits.map((v) => fc2log(v.indexFc)).concat(fc2log(visits[n - 1].futureFc));
  const pred = visits.map((v, k) => (override && k === n - 1 ? override : v.baseline));
  const P = (k, y) => new THREE.Vector3(xs[k], H(y), ZR);
  const tube = (pts, r, linear = false) => {
    if (linear) { const path = new THREE.CurvePath(); for (let k = 0; k < pts.length - 1; k++) path.add(new THREE.LineCurve3(pts[k], pts[k + 1])); return new THREE.TubeGeometry(path, pts.length * 16, r, 6, false); }
    return new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts, false, "centripetal"), pts.length * 24, r, 6, false);
  };
  const observedPts = obs.map((y, k) => P(k, y));
  const stepPts = []; obs.slice(0, n).forEach((y, k) => { stepPts.push(P(k, y), P(k + 1, y)); });
  const forecastPts = [observedPts[0], ...pred.map((p, k) => P(k + 1, p.yHat))];
  const blades = pred.map((p, k) => ({ x: xs[k + 1], lo: H(p.lo), hi: H(p.hi), last: k === n - 1 }));
  return { observed: tube(observedPts, 0.035), persistence: tube(stepPts, 0.018, true), forecast: tube(forecastPts, 0.03), beads: observedPts, blades };
}

const beadGeo = new THREE.SphereGeometry(0.075, 16, 12);

function Trajectory({ visits, override, visibleWhen }) {
  const group = useRef();
  const scene = useThree((s) => s.scene);
  const geo = useMemo(() => (visits?.length ? trajectoryGeometry(visits, override) : null), [visits, override]);
  const mats = useMemo(() => ({
    observed: filamentMaterial({ color: PALETTE.ink, intensity: 1.25 }),
    persistence: filamentMaterial({ color: PALETTE.muted, intensity: 0.9 }),
    forecast: filamentMaterial({ color: PALETTE.accent, intensity: 1.8, pulse: 1, pulseSpeed: 0.12 }),
    blade: new THREE.MeshBasicMaterial({ color: PALETTE.accent, transparent: true, opacity: 0.16, depthWrite: false, side: THREE.DoubleSide, toneMapped: false }),
    bladeLast: new THREE.MeshBasicMaterial({ color: PALETTE.accent, transparent: true, opacity: 0.32, depthWrite: false, side: THREE.DoubleSide, toneMapped: false }),
    bead: new THREE.MeshBasicMaterial({ color: new THREE.Color(1.6, 1.6, 1.6), toneMapped: false }),
  }), []);
  useEffect(() => () => geo && ["observed", "persistence", "forecast"].forEach((k) => geo[k].dispose()), [geo]);

  useFrame((state, dt) => {
    if (!group.current) return;
    const show = visibleWhen();
    const target = { observed: world.ch.hist * show, persistence: world.ch.persist * show, forecast: world.ch.fcast * show };
    let any = false;
    for (const k of ["observed", "persistence", "forecast"]) {
      const u = mats[k].uniforms;
      u.uReveal.value = THREE.MathUtils.damp(u.uReveal.value, target[k], 3, dt);
      u.uTime.value = state.clock.elapsedTime; syncFog(mats[k], scene);
      if (u.uReveal.value > 0.005) any = true;
    }
    group.current.visible = any;
    mats.blade.opacity = 0.16 * world.ch.fcast * show; mats.bladeLast.opacity = 0.34 * world.ch.fcast * show;
    mats.bead.opacity = 1;
  });
  if (!geo) return null;
  return (
    <group ref={group}>
      <mesh geometry={geo.observed} material={mats.observed} />
      <mesh geometry={geo.persistence} material={mats.persistence} />
      <mesh geometry={geo.forecast} material={mats.forecast} />
      {geo.beads.map((p, k) => <mesh key={k} position={p} geometry={beadGeo} material={mats.bead} />)}
      {geo.blades.map((b, k) => (
        <mesh key={`b${k}`} position={[b.x, (b.lo + b.hi) / 2, ZR]} material={b.last ? mats.bladeLast : mats.blade}>
          <planeGeometry args={[b.last ? 0.22 : 0.1, Math.max(0.01, b.hi - b.lo)]} />
        </mesh>
      ))}
    </group>
  );
}

/* C1 scoreboard: one giant villus per model, its height the pooled out-of-fold MAE (shorter is better), on the
 * crypt plain. The row spans PSPAN units whatever the number of models in story.js `board.models`; the board
 * camera frames x -0.55..6.3. */
const PILLAR_K = 6.2, PX0 = -0.55, PSPAN = 6.86, PZ = 1.3;
function Pillars({ villusGeometry, floor, models }) {
  const group = useRef();
  const labels = useRef([]);
  const scene = useThree((s) => s.scene);
  const PSTEP = models.length > 1 ? PSPAN / (models.length - 1) : 0;
  const items = useMemo(() => {
    const ray = new THREE.Raycaster();
    return models.map((m, k) => {
      const x = PX0 + k * PSTEP;
      let y = 0;
      if (floor) { ray.set(new THREE.Vector3(x, 10, PZ), new THREE.Vector3(0, -1, 0)); const hit = ray.intersectObject(floor, false)[0]; if (hit) y = hit.point.y; }
      const color = m.ours ? PALETTE.accent : m.ref ? PALETTE.bone : new THREE.Color("#8b4a6a");
      const mat = new THREE.MeshStandardMaterial({ color, roughness: 0.35, metalness: 0, emissive: color, emissiveIntensity: m.ours ? 0.55 : m.ref ? 0.25 : 0.08 });
      return { ...m, x, y: y - 0.05, h: m.mae * PILLAR_K, mat };
    });
  }, [models, floor, PSTEP]);
  const line = useMemo(() => {
    const ref = items.find((m) => m.ref); if (!ref) return null;
    const y = Math.max(...items.map((m) => m.y)) + ref.h;
    const pts = [new THREE.Vector3(PX0 - 0.6, y, PZ), new THREE.Vector3(PX0 + (items.length - 1) * PSTEP + 0.6, y, PZ)];
    return { g: new THREE.TubeGeometry(new THREE.LineCurve3(pts[0], pts[1]), 8, 0.014, 6, false), m: filamentMaterial({ color: PALETTE.bone, intensity: 1.4 }) };
  }, [items, PSTEP]);
  const rise = useRef(0);
  useFrame((state, dt) => {
    rise.current = THREE.MathUtils.damp(rise.current, world.ch.board, 3.2, dt);
    const r = rise.current;
    group.current.visible = r > 0.004;
    if (!group.current.visible) { labels.current.forEach((el) => el && (el.style.opacity = 0)); return; }
    group.current.children.forEach((c, k) => { if (items[k]) c.scale.set(4, Math.max(0.001, items[k].h * smooth(r, k)), 4); });
    // on phones the ranked list in the copy carries the numbers; floating labels would cross the text
    labels.current.forEach((el, k) => { if (el) { el.style.opacity = rig.mobile ? "0" : String(Math.min(1, Math.max(0, smooth(r, k) * 1.4 - 0.4))); } });
    if (line) { line.m.uniforms.uReveal.value = r; syncFog(line.m, scene); }
  });
  return (
    <>
      <group ref={group}>
        {items.map((m) => <mesh key={m.name} geometry={villusGeometry} material={m.mat} position={[m.x, m.y, PZ]} scale={[4, 0.001, 4]} />)}
      </group>
      {line && <mesh geometry={line.g} material={line.m} />}
      {items.map((m, k) => (
        <Html key={m.name} position={[m.x, m.y + m.h + 0.32, PZ]} center zIndexRange={[5, 0]} style={{ pointerEvents: "none" }}>
          <div ref={(el) => { labels.current[k] = el; }} className={`pillar-label${m.ours ? " ours" : ""}`} style={{ opacity: 0 }}>
            <span className="num">{m.label}</span>{m.short}
          </div>
        </Html>
      ))}
    </>
  );
}
// staggered rise: later pillars follow the earlier ones
const smooth = (r, k) => { const t = Math.min(1, Math.max(0, r * 1.6 - k * 0.07)); return t * t * (3 - 2 * t); };

export function MucosaSet() {
  const group = useRef();
  const { scene } = useGLTF("/models/mucosal_crypt_villi.glb");
  const uniforms = useMemo(() => ({ uInflam: { value: 0.12 }, uTime: { value: 0 } }), []);
  const sim = useUI((s) => s.sim);
  const simPid = useUI((s) => s.simParticipant);
  const villiShare = useUI((s) => TIERS[s.quality].villi);
  const site = getSiteData();

  const parts = useMemo(() => {
    let villi = null, floor = null;
    scene.traverse((o) => {
      if (!o.isMesh) return;
      o.material = o.material.clone();
      if (o.isInstancedMesh) { patchVilli(o.material, uniforms); villi = o; }
      else { patchMucosa(o.material, uniforms); floor = o; }
    });
    if (villi) {
      // shuffle once so a lower quality tier thins the field evenly instead of cutting one side off
      const n = villi.count, mats = Array.from({ length: n }, (_, k) => { const m = new THREE.Matrix4(); villi.getMatrixAt(k, m); return m; });
      let s = 7; const rnd = () => ((s = (s * 16807) % 2147483647) / 2147483647);
      for (let k = n - 1; k > 0; k--) { const r = Math.floor(rnd() * (k + 1)); [mats[k], mats[r]] = [mats[r], mats[k]]; }
      mats.forEach((m, k) => villi.setMatrixAt(k, m));
      villi.instanceMatrix.needsUpdate = true;
      villi.userData.full = n;
      villi.computeBoundingSphere(); villi.frustumCulled = true;
    }
    scene.updateMatrixWorld(true);
    return { villi, floor };
  }, [scene, uniforms]);

  useEffect(() => { if (parts.villi) parts.villi.count = Math.floor(parts.villi.userData.full * villiShare); }, [parts, villiShare]);

  const featured = site?.featured;
  const models = useMemo(() => (site ? boardModels(site, boardSpec) : null), [site]);
  const simVisits = useMemo(() => {
    const p = site?.simulator.participants.find((x) => x.id === simPid);
    if (!p) return null;
    const upto = sim?.pairIndex != null ? p.visits.findIndex((v) => v.pairIndex === sim.pairIndex) : p.visits.length - 1;
    return p.visits.slice(0, Math.max(1, upto + 1));
  }, [site, simPid, sim?.pairIndex]);
  const override = useMemo(() => (sim ? { yHat: sim.c1.yHat, lo: sim.c3.lo, hi: sim.c3.hi } : null), [sim]);
  const featuredFlare = featured ? THREE.MathUtils.smoothstep(fc2log(featured.visits.at(-1).futureFc), 1.2, 2.6) : 0;

  useFrame((state, dt) => {
    const on = world.sets.mucosa > 0;
    group.current.visible = on;
    if (!on) return;
    uniforms.uTime.value = state.clock.elapsedTime;
    const s = ui.get().sim;
    const driven = s ? THREE.MathUtils.smoothstep(s.c1.yHat, 1.0, 2.7) : 0.2;
    const story = world.ch.inflam + world.ch.fcast * 0.28 * featuredFlare;
    const target = THREE.MathUtils.lerp(story, driven, world.ch.inflamDriven);
    uniforms.uInflam.value = THREE.MathUtils.damp(uniforms.uInflam.value, target, 2.5, dt);
  });

  return (
    <group ref={group} position={SETS.mucosa} name="mucosa-set">
      <primitive object={scene} />
      {featured && <Trajectory visits={featured.visits} visibleWhen={() => 1 - world.ch.inflamDriven} />}
      {simVisits && <Trajectory visits={simVisits} override={override} visibleWhen={() => world.ch.inflamDriven} />}
      {parts.villi && models && <Pillars villusGeometry={parts.villi.geometry} floor={parts.floor} models={models} />}
    </group>
  );
}
useGLTF.preload("/models/mucosal_crypt_villi.glb");
