import * as THREE from "three";
import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import { useGLTF } from "@react-three/drei";
import { world } from "../director";
import { SETS } from "../chapters";
import { PALETTE } from "../materials";
import { rig, ui, useUI } from "../store";
import { TIERS } from "../quality";
import { bakeNodeGeometry } from "../gltfUtil";

/* Where each species lives in the scene. The scene is illustrative: no species is tied to a result. */
const LAYOUT = {
  barnesiella_intestinihominis: { n: 10, box: [[-6.5, -1.2], [-2.2, 2.4], [-3, 2.5]] },
  dialister_invisus: { n: 10, box: [[-6, -1.5], [-2.6, 2], [-3.5, 2]] },
  fusicatenibacter_saccharivorans: { n: 7, box: [[1.2, 6.5], [-2.4, 1.8], [-3, 2.5]] },
  faecalibacterium_prausnitzii: { n: 8, box: [[-8, 8], [-3, 3], [-5, 2]] },
  roseburia_intestinalis: { n: 5, box: [[-8, 8], [-2.5, 3], [-5, 1]] },
  blautia_obeum: { n: 8, box: [[-7, 7], [-3, 3], [-5, 2.5]] },
  escherichia_coli: { n: 5, box: [[-8, 8], [-2, 3], [-5, 1]] },
  ruminococcus_gnavus: { n: 7, box: [[-8, 8], [-3, 3], [-5, 2]] },
  veillonella_dispar: { n: 7, box: [[-8, 8], [-3, 3], [-4, 2.5]] },
  bacteroides_fragilis: { n: 8, box: [[-8, 8], [-3, 3], [-5, 2]] },
};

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

  useFrame((state, dt) => {
    const mesh = ref.current;
    if (!mesh || !isActive()) return;
    if (!mesh.userData.picking) { mesh.raycast = sphereRaycast(mesh); mesh.userData.picking = true; }
    const t = rig.reduceMotion ? 0 : state.clock.elapsedTime;
    const focus = false, dim = false;   // illustrative scene: nothing is highlighted as a finding
    material.emissiveIntensity = THREE.MathUtils.damp(material.emissiveIntensity, focus ? 0.22 : 0.0, 3, dt);
    material.userData.dimV = THREE.MathUtils.damp(material.userData.dimV, dim ? 0.62 : 0, 3, dt);
    material.color.lerpColors(material.userData.base, PALETTE.bg, material.userData.dimV);
    homes.forEach((h, k) => {
      dummy.position.set(h.p.x + Math.sin(t * 0.13 + h.ph) * 0.5, h.p.y + Math.sin(t * 0.17 + h.ph * 1.3) * 0.35, h.p.z + Math.cos(t * 0.11 + h.ph) * 0.45);
      q.setFromAxisAngle(h.axis, t * h.spin + h.ph); dummy.quaternion.copy(h.q).multiply(q);
      dummy.scale.setScalar(h.s * (focus ? 1.12 : 1));
      dummy.updateMatrix(); mesh.setMatrixAt(k, dummy.matrix);
    });
    mesh.instanceMatrix.needsUpdate = true;
  });

  const info = { id, name: node.userData?.name ?? id, role: node.userData?.role ?? "" };
  return (
    <instancedMesh ref={ref} args={[node.geometry, material, layout.n]} frustumCulled={false}
      onPointerOver={(e) => { e.stopPropagation(); document.body.style.cursor = "pointer"; ui.set({ hoverSpecies: info }); }}
      onPointerOut={() => { document.body.style.cursor = ""; ui.set({ hoverSpecies: null }); }}
      onClick={(e) => { e.stopPropagation(); ui.set({ hoverSpecies: info }); }} />
  );
}

/* Decorative metabolite streams (some sink toward the epithelium, some rise); not measured data. */
function Streams() {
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
  });
  return <points geometry={geometry} material={material} frustumCulled={false} />;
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
      {floorGeo && <mesh geometry={floorGeo} material={floorMat} position={[0, -7.5, -6]} scale={[3.2, 2.4, 3.2]} />}
    </group>
  );
}
useGLTF.preload("/models/microbiome_species.glb");
