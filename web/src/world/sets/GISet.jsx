import * as THREE from "three";
import { useMemo, useRef } from "react";
import { useFrame, useThree } from "@react-three/fiber";
import { useGLTF } from "@react-three/drei";
import { mergeGeometries } from "three/examples/jsm/utils/BufferGeometryUtils.js";
import { world } from "../director";
import { PALETTE } from "../materials";
import { getSiteData } from "../data";
import { bakeNodeGeometry } from "../gltfUtil";

/* Lumen landmarks of the lower GI tract in model space (from the BodyParts3D segment bounds):
 * terminal ileum -> caecum -> ascending -> hepatic flexure -> transverse -> splenic flexure -> descending -> sigmoid -> rectum */
const TRANSIT = [
  [0.62, -0.92, 0.58], [-0.2, -0.86, 0.5], [-0.86, -0.58, 0.32], [-1.14, 0.2, 0.18], [-1.08, 1.1, 0.2], [-0.9, 1.5, 0.42],
  [-0.2, 1.36, 0.68], [0.6, 1.42, 0.62], [1.18, 1.58, 0.32], [1.26, 0.9, 0.05], [1.2, -0.2, -0.05], [0.98, -0.95, -0.08],
  [0.45, -1.15, 0.05], [0.12, -0.85, -0.5], [0.07, -1.4, -0.78], [0.05, -1.95, -0.9],
].map((p) => new THREE.Vector3(...p));
export const transitCurve = new THREE.CatmullRomCurve3(TRANSIT, false, "centripetal", 0.5);

const ROUTE = { CD: [0.0, 0.6], UC: [0.4, 1.0] };
const SEGMENT_DX = { small_ileum_terminal: "CD", colon_cecum: "CD", colon_appendix: "CD", colon_rectum: "UC", colon_descending: "UC" };
/* Semi-transparent serosa with a fresnel rim: the silhouette reads against the dark ground and the cohort threads
 * stay visible inside the lumen, without the cost of a transmission pass. */
const LOOK = {
  colon: { color: "#d4606f", opacity: 0.5, rim: "#ff8fb0", rimK: 0.9, roughness: 0.34 },
  taeniae: { color: "#f4cfd2", opacity: 1, rim: "#ffe0e6", rimK: 0.35, roughness: 0.5 },
  small: { color: "#efa0a2", opacity: 0.82, rim: "#ffc2cf", rimK: 0.6, roughness: 0.32 },
};
function addRim(material, color, k) {
  material.onBeforeCompile = (shader) => {
    shader.uniforms.uRim = { value: new THREE.Color(color).multiplyScalar(k) };
    shader.fragmentShader = shader.fragmentShader
      .replace("#include <common>", "#include <common>\nuniform vec3 uRim;")
      .replace("#include <emissivemap_fragment>", "#include <emissivemap_fragment>\nfloat rimF = pow(1.0 - saturate(dot(normal, normalize(vViewPosition))), 2.6);\ntotalEmissiveRadiance += uRim * rimF;");
  };
  material.customProgramCacheKey = () => `gi-rim-${color}-${k}`;
}

function buildThreads(threads) {
  const rnd = (i, k) => { const x = Math.sin(i * 127.1 + k * 311.7) * 43758.5453; return x - Math.floor(x); };
  const geoms = [];
  threads.forEach((th, i) => {
    if (!ROUTE[th.dx]) throw new Error(`unexpected diagnosis ${th.dx} in cohort threads`);
    const [u0, u1] = ROUTE[th.dx];
    const phi = rnd(i, 1) * Math.PI * 2, r = 0.04 + rnd(i, 2) * 0.1, twist = 1.5 + rnd(i, 3) * 2;
    const pts = [];
    const start = transitCurve.getPoint(u0);
    // visits arrive from deep behind the body, fan in over the top and enter at the segment the disease lives in
    const arrive = new THREE.Vector3((rnd(i, 4) - 0.5) * 9, 2.6 + rnd(i, 5) * 3.2, -6 - rnd(i, 6) * 5);
    pts.push(arrive, arrive.clone().lerp(start, 0.5).add(new THREE.Vector3(0, 1.1, 0.2)), start.clone().add(new THREE.Vector3(0, 0.25, 0.35)));
    const n = 22;
    for (let k = 0; k <= n; k++) {
      const u = THREE.MathUtils.lerp(u0, u1, k / n);
      const p = transitCurve.getPoint(u), tan = transitCurve.getTangent(u);
      const nrm = new THREE.Vector3(0, 1, 0).cross(tan).normalize(); const bin = tan.clone().cross(nrm).normalize();
      const a = phi + u * twist * Math.PI;
      pts.push(p.add(nrm.multiplyScalar(Math.cos(a) * r)).add(bin.multiplyScalar(Math.sin(a) * r)));
    }
    const end = transitCurve.getPoint(u1);
    pts.push(end.clone().add(new THREE.Vector3((rnd(i, 7) - 0.5) * 1.2, -0.8 - rnd(i, 8), 1.2 + rnd(i, 9))));
    const curve = new THREE.CatmullRomCurve3(pts, false, "centripetal");
    const g = new THREE.TubeGeometry(curve, 96, th.partition === "dev" ? 0.0055 : 0.0045, 3, false);
    const cnt = g.attributes.position.count;
    const kind = th.partition === "dev" ? 0 : th.partition === "test" ? 1 : 2;
    const dx = th.dx === "CD" ? 0 : th.dx === "UC" ? 1 : 2;
    const fc = new Float32Array(cnt), kindA = new Float32Array(cnt).fill(kind), dxA = new Float32Array(cnt).fill(dx), seed = new Float32Array(cnt).fill(rnd(i, 10));
    const ys = th.logFc ?? [];
    for (let v = 0; v < cnt; v++) { const x = g.attributes.uv.getX(v); const f = ys.length ? ys[Math.min(ys.length - 1, Math.floor(x * ys.length))] : 1.2; fc[v] = f ?? 1.2; }
    g.setAttribute("aFc", new THREE.BufferAttribute(fc, 1)); g.setAttribute("aKind", new THREE.BufferAttribute(kindA, 1));
    g.setAttribute("aDx", new THREE.BufferAttribute(dxA, 1)); g.setAttribute("aSeed", new THREE.BufferAttribute(seed, 1));
    g.deleteAttribute("normal");
    geoms.push(g);
  });
  return mergeGeometries(geoms);
}

const threadMaterial = () => new THREE.ShaderMaterial({
  uniforms: { uTime: { value: 0 }, uReveal: { value: 0 }, uLocked: { value: 0 }, uCD: { value: PALETTE.CD.clone() }, uUC: { value: PALETTE.UC.clone() }, uNon: { value: PALETTE.nonIBD.clone() },
    fogColor: { value: new THREE.Color() }, fogDensity: { value: 0 } },
  vertexShader: /* glsl */ `
    attribute float aFc, aKind, aDx, aSeed; varying vec2 vUv; varying float vFc, vKind, vDx, vSeed, vFogDepth;
    void main() { vUv = uv; vFc = aFc; vKind = aKind; vDx = aDx; vSeed = aSeed; vec4 mv = modelViewMatrix * vec4(position, 1.0); vFogDepth = -mv.z; gl_Position = projectionMatrix * mv; }`,
  fragmentShader: /* glsl */ `
    uniform float uTime, uReveal, uLocked; uniform vec3 uCD, uUC, uNon; uniform vec3 fogColor; uniform float fogDensity;
    varying vec2 vUv; varying float vFc, vKind, vDx, vSeed, vFogDepth;
    void main() {
      float lead = vUv.x - (uReveal * 1.15 - 0.15 + vSeed * 0.15);
      if (lead > 0.0) discard;
      vec3 base = vDx < 0.5 ? uCD : (vDx < 1.5 ? uUC : uNon);
      float heat = smoothstep(0.6, 2.6, vFc);
      float pulse = pow(0.5 + 0.5 * sin(vUv.x * 40.0 - uTime * 2.2 + vSeed * 40.0), 10.0);
      vec3 col;
      if (vKind < 0.5) {            // development participant: visits travel along the thread, hotter where FC is higher
        col = base * (0.55 + heat * 1.1 + pulse * 2.6) * (1.0 - uLocked * 0.55);
      } else if (vKind < 1.5) {     // held-out test participant: locked, no values, no motion
        float dash = step(0.5, fract(vUv.x * 36.0));
        col = mix(vec3(0.22, 0.19, 0.21), vec3(0.82, 0.86, 0.95) * (0.9 + dash * 0.8), uLocked);
      } else {                      // participant without consecutive FC pairs: context only
        col = base * 0.22;
      }
      col *= smoothstep(0.0, 0.22, vUv.x);   // arrivals fade in from the dark
      float f = 1.0 - exp(-fogDensity * fogDensity * vFogDepth * vFogDepth);
      gl_FragColor = vec4(mix(col, fogColor, clamp(f, 0.0, 1.0)), 1.0);
      #include <tonemapping_fragment>
      #include <colorspace_fragment>
    }`,
  toneMapped: false, fog: true,
});

export function GISet() {
  const group = useRef();
  const { nodes } = useGLTF("/models/human_gi_tract.glb");
  const scene = useThree((s) => s.scene);
  const site = getSiteData();

  const segments = useMemo(() => Object.values(nodes).filter((n) => n.isMesh).map((n) => {
    const dx = SEGMENT_DX[n.name];
    const look = n.name === "colon_taeniae" ? LOOK.taeniae : n.name.startsWith("colon") ? LOOK.colon : LOOK.small;
    // MeshStandard + fresnel rim: clearcoat/sheen doubled the shading cost of a mostly translucent surface
    const m = new THREE.MeshStandardMaterial({
      color: look.color, roughness: look.roughness * 0.8, metalness: 0, emissive: new THREE.Color(dx ? PALETTE[dx] : "#000000"), emissiveIntensity: 0,
      transparent: look.opacity < 1, opacity: look.opacity, depthWrite: look.opacity >= 1,
    });
    addRim(m, look.rim, look.rimK);
    return { name: n.name, geometry: bakeNodeGeometry(n), material: m, dx, order: look.opacity < 1 ? 2 : 0 };
  }), [nodes]);

  const threads = useMemo(() => (site ? buildThreads(site.cohort.threads) : null), [site]);
  const tMat = useMemo(threadMaterial, []);

  useFrame((state, dt) => {
    const on = world.sets.gi > 0;
    group.current.visible = on;
    if (!on) return;
    tMat.uniforms.uTime.value = state.clock.elapsedTime;
    tMat.uniforms.uReveal.value = THREE.MathUtils.damp(tMat.uniforms.uReveal.value, world.ch.threads, 2.2, dt);
    tMat.uniforms.uLocked.value = world.ch.locked;
    for (const s of segments) s.material.emissiveIntensity = s.dx ? world.ch.giFocus * (s.dx === "CD" ? 0.42 : 0.22) : 0;
    if (scene.fog) { tMat.uniforms.fogColor.value.copy(scene.fog.color); tMat.uniforms.fogDensity.value = scene.fog.density; }
  });

  return (
    <group ref={group} name="gi-set">
      {segments.map((s) => <mesh key={s.name} name={s.name} geometry={s.geometry} material={s.material} renderOrder={s.order} />)}
      {threads && <mesh geometry={threads} material={tMat} frustumCulled={false} />}
    </group>
  );
}
useGLTF.preload("/models/human_gi_tract.glb");
