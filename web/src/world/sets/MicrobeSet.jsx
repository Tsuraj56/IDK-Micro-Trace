import * as THREE from "three";
import { useMemo, useRef } from "react";
import { useFrame, useThree } from "@react-three/fiber";
import { useGLTF } from "@react-three/drei";
import { world } from "../director";
import { SETS } from "../chapters";
import { PALETTE } from "../materials";
import { rig, ui, useUI } from "../store";
import { TIERS } from "../quality";
import { bakeNodeGeometry } from "../gltfUtil";

/* Where each species lives in the scene and which story it belongs to. */
const LAYOUT = {
  barnesiella_intestinihominis: { n: 10, box: [[-6.5, -1.2], [-2.2, 2.4], [-3, 2.5]], story: "CD" },
  dialister_invisus: { n: 10, box: [[-6, -1.5], [-2.6, 2], [-3.5, 2]], story: "CD" },
  fusicatenibacter_saccharivorans: { n: 7, box: [[1.2, 6.5], [-2.4, 1.8], [-3, 2.5]], story: "UC" },
  faecalibacterium_prausnitzii: { n: 8, box: [[-8, 8], [-3, 3], [-5, 2]] },
  roseburia_intestinalis: { n: 5, box: [[-8, 8], [-2.5, 3], [-5, 1]] },
  blautia_obeum: { n: 8, box: [[-7, 7], [-3, 3], [-5, 2.5]], story: "pooled" },
  escherichia_coli: { n: 5, box: [[-8, 8], [-2, 3], [-5, 1]], story: "current" },
  ruminococcus_gnavus: { n: 7, box: [[-8, 8], [-3, 3], [-5, 2]], story: "current" },
  veillonella_dispar: { n: 7, box: [[-8, 8], [-3, 3], [-4, 2.5]], story: "current" },
  bacteroides_fragilis: { n: 8, box: [[-8, 8], [-3, 3], [-5, 2]], story: "current" },
};
/* today's calprotectin: the pathobiont guild and its strongest single species light up */
const FOCUS = {
  current: ["veillonella_dispar", "escherichia_coli", "ruminococcus_gnavus", "bacteroides_fragilis"],
  CD: ["barnesiella_intestinihominis", "dialister_invisus"], UC: ["fusicatenibacter_saccharivorans"], pooled: [], attention: [],
};
const STREAM_W = { current: [0.35, 1.35], pooled: [1, 1], CD: [1, 1], UC: [1, 1], attention: [0.55, 0.55] };

/* live instance positions (set-local), written by each species every frame, read by the attention links */
const positions = {};

function seeded(seed) { let s = seed; return () => { s = (s * 16807) % 2147483647; return s / 2147483647; }; }
const isActive = () => world.sets.microbe > 0;

/* Cheap pointer picking: one bounding sphere per instance instead of every triangle, and only in microbe chapters. */
function sphereRaycast(mesh) {
  const sphere = new THREE.Sphere(), m = new THREE.Matrix4(), hit = new THREE.Vector3();
  mesh.geometry.computeBoundingSphere();
  return function raycast(raycaster, intersects) {
    if (!isActive()) return;
    for (let k = 0; k < mesh.count; k++) {
      mesh.getMatrixAt(k, m); m.premultiply(mesh.matrixWorld);
      sphere.copy(mesh.geometry.boundingSphere).applyMatrix4(m);
      if (raycaster.ray.intersectSphere(sphere, hit)) intersects.push({ distance: raycaster.ray.origin.distanceTo(hit), point: hit.clone(), object: mesh, instanceId: k });
    }
  };
}

function Species({ id, node, layout, index }) {
  const ref = useRef();
  const rnd = useMemo(() => seeded(1000 + index * 97), [index]);
  const homes = useMemo(() => Array.from({ length: layout.n }, () => ({
    p: new THREE.Vector3(...layout.box.map(([a, b]) => a + (b - a) * rnd())),
    q: new THREE.Quaternion().setFromEuler(new THREE.Euler(rnd() * 6.3, rnd() * 6.3, rnd() * 6.3)),
    axis: new THREE.Vector3(rnd() - 0.5, rnd() - 0.5, rnd() - 0.5).normalize(), spin: 0.05 + rnd() * 0.12, ph: rnd() * 100, s: 0.85 + rnd() * 0.3,
  })), [layout, rnd]);
  const material = useMemo(() => {
    const m = node.material.clone(); m.userData.base = m.color.clone(); m.userData.dimV = 0;
    m.emissive = new THREE.Color(node.userData?.guild === "pathobiont" ? PALETTE.accent : PALETTE.bone); m.emissiveIntensity = 0;
    return m;
  }, [node]);
  const dummy = useMemo(() => new THREE.Object3D(), []);
  const q = useMemo(() => new THREE.Quaternion(), []);
  const subtype = useUI((s) => s.subtype);
  if (!positions[id]) positions[id] = new Float32Array(layout.n * 3);

  useFrame((state, dt) => {
    const mesh = ref.current;
    if (!mesh || !isActive()) return;
    if (!mesh.userData.picking) { mesh.raycast = sphereRaycast(mesh); mesh.userData.picking = true; }
    const t = rig.reduceMotion ? 0 : state.clock.elapsedTime;
    const focus = FOCUS[subtype]?.includes(id);
    const dim = (FOCUS[subtype]?.length ?? 0) > 0 && !focus;
    material.emissiveIntensity = THREE.MathUtils.damp(material.emissiveIntensity, focus ? 0.22 : 0.0, 3, dt);
    material.userData.dimV = THREE.MathUtils.damp(material.userData.dimV, dim ? 0.62 : 0, 3, dt);
    material.color.lerpColors(material.userData.base, PALETTE.bg, material.userData.dimV);
    const out = positions[id];
    homes.forEach((h, k) => {
      dummy.position.set(h.p.x + Math.sin(t * 0.13 + h.ph) * 0.5, h.p.y + Math.sin(t * 0.17 + h.ph * 1.3) * 0.35, h.p.z + Math.cos(t * 0.11 + h.ph) * 0.45);
      q.setFromAxisAngle(h.axis, t * h.spin + h.ph); dummy.quaternion.copy(h.q).multiply(q);
      dummy.scale.setScalar(h.s * (focus ? 1.12 : 1));
      dummy.updateMatrix(); mesh.setMatrixAt(k, dummy.matrix);
      out[k * 3] = dummy.position.x; out[k * 3 + 1] = dummy.position.y; out[k * 3 + 2] = dummy.position.z;
    });
    mesh.instanceMatrix.needsUpdate = true;
  });

  const info = { id, name: node.userData?.name ?? id, role: node.userData?.role ?? "", story: layout.story };
  return (
    <instancedMesh ref={ref} args={[node.geometry, material, layout.n]} frustumCulled={false}
      onPointerOver={(e) => { e.stopPropagation(); document.body.style.cursor = "pointer"; ui.set({ hoverSpecies: info }); }}
      onPointerOut={() => { document.body.style.cursor = ""; ui.set({ hoverSpecies: null }); }}
      onClick={(e) => { e.stopPropagation(); ui.set({ hoverSpecies: info, ...(info.story ? { subtype: info.story } : {}) }); }} />
  );
}

/* Metabolite streams: butanoate fermentation products sink toward the epithelium, H2S / LPS products rise from pathobionts. */
function Streams() {
  const subtype = useUI((s) => s.subtype);
  const share = useUI((s) => TIERS[s.quality].particles);
  const N = 1400;
  const { geometry, material } = useMemo(() => {
    const r = seeded(77);
    const pos = new Float32Array(N * 3), seed = new Float32Array(N * 4);
    for (let i = 0; i < N; i++) {
      seed.set([r(), r(), r(), r() < 0.6 ? 0 : 1], i * 4);
      pos.set([(r() - 0.5) * 16, (r() - 0.5) * 6, -4 + r() * 6], i * 3);
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(pos, 3)); g.setAttribute("aSeed", new THREE.BufferAttribute(seed, 4));
    const m = new THREE.ShaderMaterial({
      uniforms: { uTime: { value: 0 }, uFocusX: { value: 0 }, uFocusW: { value: 0 }, uPix: { value: 1 }, uW: { value: new THREE.Vector2(1, 1) },
        uButyrate: { value: PALETTE.bone.clone() }, uH2S: { value: PALETTE.accent.clone() } },
      vertexShader: /* glsl */ `
        attribute vec4 aSeed; uniform float uTime, uFocusX, uFocusW, uPix; uniform vec2 uW; varying float vKind, vA;
        void main() {
          vKind = aSeed.w; float life = fract(aSeed.x + uTime * (0.035 + aSeed.y * 0.03));
          vec3 p = position;
          float dir = vKind < 0.5 ? -1.0 : 1.0;          // butyrate sinks to the mucosa, H2S rises
          p.y += dir * (life * 7.0 - 3.5);
          p.x += sin(life * 6.28 + aSeed.z * 20.0) * 0.6; p.z += cos(life * 5.0 + aSeed.x * 17.0) * 0.4;
          float focus = mix(1.0, exp(-pow((p.x - uFocusX) / 3.2, 2.0)), uFocusW);
          vA = sin(life * 3.14159) * (0.25 + 0.75 * focus) * (vKind < 0.5 ? uW.x : uW.y);
          vec4 mv = modelViewMatrix * vec4(p, 1.0);
          gl_PointSize = (vKind < 0.5 ? 70.0 : 56.0) * uPix / -mv.z;
          gl_Position = projectionMatrix * mv;
        }`,
      fragmentShader: /* glsl */ `
        uniform vec3 uButyrate, uH2S; varying float vKind, vA;
        void main() { vec2 c = gl_PointCoord - 0.5; float d = length(c); if (d > 0.5) discard;
          float soft = smoothstep(0.5, 0.0, d); vec3 col = vKind < 0.5 ? uButyrate : uH2S;
          gl_FragColor = vec4(col * 1.6, soft * soft * vA * 0.8); }`,
      transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, toneMapped: false,
    });
    return { geometry: g, material: m };
  }, []);
  geometry.setDrawRange(0, Math.floor(N * share));
  useFrame((state, dt) => {
    if (!isActive()) return;
    const u = material.uniforms;
    u.uTime.value = rig.reduceMotion ? 0 : state.clock.elapsedTime;
    u.uPix.value = state.gl.getPixelRatio() * (state.size.height / 900);
    const fx = subtype === "CD" ? -3.8 : subtype === "UC" ? 3.8 : 0;
    u.uFocusX.value = THREE.MathUtils.damp(u.uFocusX.value, fx, 2, dt);
    u.uFocusW.value = THREE.MathUtils.damp(u.uFocusW.value, subtype === "CD" || subtype === "UC" ? 0.85 : 0, 2, dt);
    const [wb, wh] = STREAM_W[subtype] ?? [1, 1];
    u.uW.value.x = THREE.MathUtils.damp(u.uW.value.x, wb, 2, dt); u.uW.value.y = THREE.MathUtils.damp(u.uW.value.y, wh, 2, dt);
  });
  return <points geometry={geometry} material={material} frustumCulled={false} />;
}

/* Cross-Omic Attention ([bacteria] -> [MetaCyc pathways] -> [calprotectin]).
 * Every 2.2 s a different training fold: the bacterium-to-pathway links rewire, because no pair stayed stable in
 * 4 of 5 folds; the pathway-to-calprotectin links hold, because the network still forecast well (R2 +0.4657). */
const N_PATH = 14, N_LINKS = 30, FOLD_S = 2.2;
function AttentionLinks() {
  const scene = useThree((s) => s.scene);
  const { lines, nodes, fcNode, folds } = useMemo(() => {
    const r = seeded(4242);
    const pathNodes = Array.from({ length: N_PATH }, (_, k) => new THREE.Vector3(-6 + (12 * k) / (N_PATH - 1) + (r() - 0.5) * 0.8, 3.6 + (r() - 0.5) * 0.9, -1.5 + (r() - 0.5) * 2));
    const fc = new THREE.Vector3(0, 5.6, -1.2);
    const ids = Object.keys(LAYOUT);
    const folds = Array.from({ length: 5 }, () => Array.from({ length: N_LINKS }, () => {
      const id = ids[Math.floor(r() * ids.length)];
      return { id, k: Math.floor(r() * LAYOUT[id].n), node: Math.floor(r() * N_PATH), w: 0.35 + r() * 0.65 };
    }));
    const segs = N_LINKS + N_PATH;
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(new Float32Array(segs * 6), 3));
    g.setAttribute("color", new THREE.BufferAttribute(new Float32Array(segs * 6), 3));
    const lines = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, blending: THREE.AdditiveBlending, depthWrite: false, toneMapped: false, fog: true }));
    lines.frustumCulled = false;
    const ng = new THREE.BufferGeometry().setFromPoints([...pathNodes, fc]);
    const nm = new THREE.PointsMaterial({ color: new THREE.Color(1.8, 1.6, 1.65), size: 0.22, sizeAttenuation: true, transparent: true, depthWrite: false, toneMapped: false });
    return { lines, nodes: { g: ng, m: nm, pts: pathNodes }, fcNode: fc, folds };
  }, []);
  const pink = useMemo(() => PALETTE.accent.clone().multiplyScalar(1.7), []);
  const bone = useMemo(() => PALETTE.bone.clone().multiplyScalar(0.9), []);
  const group = useRef();
  const amt = useRef(0);
  useFrame((state, dt) => {
    amt.current = THREE.MathUtils.damp(amt.current, isActive() ? world.ch.links : 0, 3, dt);
    const a = amt.current;
    group.current.visible = a > 0.01;
    if (!group.current.visible) return;
    const t = state.clock.elapsedTime;
    const fold = Math.floor(t / FOLD_S) % 5, phase = (t / FOLD_S) % 1;
    const env = Math.sin(Math.PI * Math.min(1, phase * 1.15)) ** 0.6 * a;   // each fold fades in and out
    const P = lines.geometry.attributes.position.array, C = lines.geometry.attributes.color.array;
    folds[fold].forEach((l, s) => {
      const src = positions[l.id]; const n = nodes.pts[l.node]; const o = s * 6;
      P[o] = src ? src[l.k * 3] : 0; P[o + 1] = src ? src[l.k * 3 + 1] : 0; P[o + 2] = src ? src[l.k * 3 + 2] : 0;
      P[o + 3] = n.x; P[o + 4] = n.y; P[o + 5] = n.z;
      const w = l.w * env;
      C[o] = pink.r * w; C[o + 1] = pink.g * w; C[o + 2] = pink.b * w;
      C[o + 3] = pink.r * w * 0.6; C[o + 4] = pink.g * w * 0.6; C[o + 5] = pink.b * w * 0.6;
    });
    const wb = 0.45 * a;
    nodes.pts.forEach((n, k) => {
      const o = (N_LINKS + k) * 6;
      P[o] = n.x; P[o + 1] = n.y; P[o + 2] = n.z; P[o + 3] = fcNode.x; P[o + 4] = fcNode.y; P[o + 5] = fcNode.z;
      C[o] = C[o + 3] = bone.r * wb; C[o + 1] = C[o + 4] = bone.g * wb; C[o + 2] = C[o + 5] = bone.b * wb;
    });
    lines.geometry.attributes.position.needsUpdate = true; lines.geometry.attributes.color.needsUpdate = true;
    nodes.m.opacity = a;
    void scene;
  });
  return (
    <group ref={group}>
      <primitive object={lines} />
      <points geometry={nodes.g} material={nodes.m} frustumCulled={false} />
    </group>
  );
}

export function MicrobeSet() {
  const group = useRef();
  const { nodes } = useGLTF("/models/microbiome_species.glb");
  const floor = useGLTF("/models/mucosal_crypt_villi.glb").nodes.mucosa_floor;
  const floorMat = useMemo(() => new THREE.MeshStandardMaterial({ color: "#5a1428", roughness: 0.45, metalness: 0 }), []);
  const species = useMemo(() => Object.keys(LAYOUT).filter((id) => nodes[id]?.geometry)
    .map((id) => ({ id, node: { geometry: bakeNodeGeometry(nodes[id]), material: nodes[id].material, userData: nodes[id].userData } })), [nodes]);
  const floorGeo = useMemo(() => (floor ? bakeNodeGeometry(floor) : null), [floor]);
  useFrame(() => { group.current.visible = isActive(); });
  return (
    <group ref={group} position={SETS.microbe} name="microbe-set">
      {species.map((s, i) => <Species key={s.id} id={s.id} node={s.node} layout={LAYOUT[s.id]} index={i} />)}
      <Streams />
      <AttentionLinks />
      {floorGeo && <mesh geometry={floorGeo} material={floorMat} position={[0, -7.5, -6]} scale={[3.2, 2.4, 3.2]} />}
    </group>
  );
}
useGLTF.preload("/models/microbiome_species.glb");
