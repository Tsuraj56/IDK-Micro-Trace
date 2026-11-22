import * as THREE from "three";
import { memo, Suspense, useEffect, useMemo, useRef } from "react";
import { Canvas, useFrame, useThree } from "@react-three/fiber";
import { Environment, Lightformer, useProgress } from "@react-three/drei";
import { EffectComposer, Vignette, Noise, ToneMapping } from "@react-three/postprocessing";
import { ToneMappingMode, BlendFunction, BloomEffect, KernelSize, Effect } from "postprocessing";
import { Director, world } from "./director";
import { GISet } from "./sets/GISet";
import { MucosaSet } from "./sets/MucosaSet";
import { MicrobeSet } from "./sets/MicrobeSet";
import { ArenaSet } from "./sets/ArenaSet";
import { rig, ui, useUI } from "./store";
import { loop } from "./loop";
import { quality, TIERS, debug, adaptToGPU } from "./quality";

const KEY_OFFSET = new THREE.Vector3(0.25, 0.35, 0), BEAM_OFFSET = new THREE.Vector3(-0.6, 1.2, 0), RIM_OFFSET = new THREE.Vector3(-6, 5, -8);

/* The colonoscope: a cold LED key that travels with the camera, plus a restrained plum rim.
 * `lightRig.aim(camera, target)` re-aims the rig for any camera, so the portal pass is lit like the main one. */
export const lightRig = { aim: null };
function Lights() {
  const key = useRef(); const rim = useRef(); const beam = useRef();
  const camera = useThree((s) => s.camera);
  const v = useMemo(() => new THREE.Vector3(), []);
  useEffect(() => {
    lightRig.aim = (cam, target) => {
      key.current.position.copy(cam.position).add(v.copy(KEY_OFFSET).applyQuaternion(cam.quaternion));
      beam.current.position.copy(cam.position).add(v.copy(BEAM_OFFSET).applyQuaternion(cam.quaternion));
      beam.current.target.position.copy(target); beam.current.target.updateMatrixWorld();
      rim.current.position.copy(target).add(RIM_OFFSET);
      rim.current.target.position.copy(target); rim.current.target.updateMatrixWorld();
    };
    return () => { lightRig.aim = null; };
  }, [v]);
  useFrame(() => {
    key.current.intensity = 9 * world.ch.key;
    beam.current.intensity = 1.5 * world.ch.key;
    lightRig.aim?.(camera, world.target);
  });
  return (
    <>
      <pointLight ref={key} color="#f4f7ff" intensity={9} distance={40} decay={1} />
      <directionalLight ref={beam} color="#fff4f6" intensity={1.5} />
      <directionalLight ref={rim} color="#ff7aa8" intensity={1.1} />
      <hemisphereLight args={["#ffd9e2", "#1b0710", 0.35]} />
    </>
  );
}

/* Floating mucus flecks around the camera (off for reduced motion and on the low tier). */
function Dust() {
  const camera = useThree((s) => s.camera);
  const on = useUI((s) => TIERS[s.quality].dust);
  const { geometry, material } = useMemo(() => {
    const N = 500, pos = new Float32Array(N * 3);
    for (let i = 0; i < N; i++) pos.set([(Math.random() - 0.5) * 14, (Math.random() - 0.5) * 9, (Math.random() - 0.5) * 14], i * 3);
    const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.BufferAttribute(pos, 3));
    const m = new THREE.ShaderMaterial({
      uniforms: { uCam: { value: new THREE.Vector3() }, uTime: { value: 0 }, uPix: { value: 1 }, uAlpha: { value: 0.5 } },
      vertexShader: /* glsl */ `uniform vec3 uCam; uniform float uTime, uPix; varying float vA;
        void main() { vec3 p = position; p.y += sin(uTime * 0.2 + position.x) * 0.3;
          vec3 w = uCam + mod(p - uCam + 7.0, 14.0) - 7.0; vec4 mv = viewMatrix * vec4(w, 1.0);
          vA = smoothstep(9.0, 2.0, -mv.z) * smoothstep(0.3, 1.2, -mv.z); gl_PointSize = 26.0 * uPix / -mv.z; gl_Position = projectionMatrix * mv; }`,
      fragmentShader: /* glsl */ `uniform float uAlpha; varying float vA; void main() { float d = length(gl_PointCoord - 0.5); if (d > 0.5) discard; gl_FragColor = vec4(vec3(1.0, 0.86, 0.9), smoothstep(0.5, 0.0, d) * vA * uAlpha); }`,
      transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, toneMapped: false,
    });
    return { geometry: g, material: m };
  }, []);
  useFrame((state) => {
    material.uniforms.uCam.value.copy(camera.position);
    material.uniforms.uTime.value = state.clock.elapsedTime;
    material.uniforms.uPix.value = state.gl.getPixelRatio() * (state.size.height / 900);
    material.uniforms.uAlpha.value = rig.calm ? 0 : 0.35 * (1 - world.veil) * (world.sets.gi ? 0.4 : 1);
  });
  return on ? <points geometry={geometry} material={material} frustumCulled={false} /> : null;
}

/* ---------------------------------------------------------------------------------------------------------------
 * Set-to-set transformation. While the camera keeps moving through the outgoing set, a second camera renders the
 * incoming set into its own buffer; the two are blended through an organic membrane iris centred on where the
 * camera is heading. "in": the new scale opens inside the old one and grows to fill the frame. "out": the old scale
 * shrinks into a closing iris inside the larger one. The iris completes before the main camera takes over the
 * portal camera's exact pose, so there is no cut anywhere.
 * ------------------------------------------------------------------------------------------------------------- */
const portalTarget = new THREE.WebGLRenderTarget(2, 2, { type: THREE.HalfFloatType, depthBuffer: true });
const portalCam = new THREE.PerspectiveCamera(40, 1, 0.05, 160);

function PortalRender() {
  const gl = useThree((s) => s.gl);
  const scene = useThree((s) => s.scene);
  const camera = useThree((s) => s.camera);
  const groups = useRef({});
  const v = useMemo(() => new THREE.Vector2(), []);
  const keep = useMemo(() => ({ fog: new THREE.Color(), bg: new THREE.Color() }), []);
  useFrame(() => {
    const P = world.portal;
    if (!P.on) return;
    const g = groups.current;
    for (const name of ["gi", "mucosa", "microbe", "arena"]) if (!g[name]) g[name] = scene.getObjectByName(`${name}-set`);
    gl.getDrawingBufferSize(v);
    const ps = quality.t.portal;                                  // the portal renders below full size on lower tiers
    const pw = Math.max(2, Math.round(v.x * ps)), ph = Math.max(2, Math.round(v.y * ps));
    if (portalTarget.width !== pw || portalTarget.height !== ph) portalTarget.setSize(pw, ph);

    // portal camera: the incoming set's pose, with the same pointer parallax as the main camera
    portalCam.position.copy(P.pos); portalCam.position.x += rig.par.x; portalCam.position.y += rig.par.y;
    portalCam.lookAt(P.target); if (P.roll && !rig.calm) portalCam.rotateZ(P.roll);
    portalCam.fov = P.fov; portalCam.aspect = camera.aspect; portalCam.updateProjectionMatrix();

    // draw only the incoming set, in its own fog, lit for its own camera
    const shown = []; for (const k in g) if (g[k]) { shown.push([g[k], g[k].visible]); g[k].visible = k === P.set; }
    keep.fog.copy(scene.fog.color); const density = scene.fog.density; keep.bg.copy(scene.background);
    scene.fog.color.copy(P.fogColor); scene.fog.density = P.fog; scene.background.copy(P.fogColor);
    lightRig.aim?.(portalCam, P.target);
    const prev = gl.getRenderTarget();
    gl.setRenderTarget(portalTarget); gl.clear(); gl.render(scene, portalCam); gl.setRenderTarget(prev);

    // restore the main pass: outgoing set only, its fog and lighting
    lightRig.aim?.(camera, world.target);
    scene.fog.color.copy(keep.fog); scene.fog.density = density; scene.background.copy(keep.bg);
    for (const [obj, vis] of shown) obj.visible = vis;
    if (P.hide && g[P.hide]) g[P.hide].visible = false;
  }, 0.5);
  return null;
}

const PORTAL_FRAG = /* glsl */ `
  uniform sampler2D tPortal; uniform float uOn, uCover, uMode, uTime, uAspect; uniform vec3 uRim;
  float h21(vec2 p) { p = fract(p * vec2(123.34, 456.21)); p += dot(p, p + 45.32); return fract(p.x * p.y); }
  float vnoise(vec2 p) { vec2 i = floor(p), f = fract(p); vec2 u = f * f * (3.0 - 2.0 * f);
    return mix(mix(h21(i), h21(i + vec2(1, 0)), u.x), mix(h21(i + vec2(0, 1)), h21(i + vec2(1, 1)), u.x), u.y); }
  void mainImage(const in vec4 inputColor, const in vec2 uv, out vec4 outputColor) {
    if (uOn < 0.5) { outputColor = inputColor; return; }
    vec2 p = (uv - 0.5) * vec2(uAspect, 1.0);
    float d = length(p), ang = atan(p.y, p.x);
    // organic membrane edge: two octaves of angular noise drifting over time
    float n = vnoise(vec2(ang * 2.2 + 7.0, uTime * 0.5)) * 0.65 + vnoise(vec2(ang * 6.0 - 3.0, uTime * 0.9)) * 0.35;
    float maxR = length(vec2(uAspect, 1.0)) * 0.5 * 1.18;
    float k = uMode > 0.0 ? uCover : 1.0 - uCover;            // iris openness
    float R = k * maxR;
    float edge = d - R * (1.0 + (n - 0.5) * 0.26 * (1.0 - k * 0.6));
    float inside = 1.0 - smoothstep(-0.018, 0.018, edge);
    float wIn = uMode > 0.0 ? inside : 1.0 - inside;          // weight of the incoming set
    // the membrane bends light: sample the incoming set slightly refracted near the edge
    float band = exp(-pow(edge / 0.022, 2.0)) * step(0.001, R) * smoothstep(0.0, 0.12, k) * smoothstep(1.0, 0.85, k);
    vec2 refr = (p / max(d, 1e-4)) * exp(-pow(edge / 0.06, 2.0)) * step(0.001, R) * 0.03 * (uMode > 0.0 ? 1.0 : -1.0);
    vec3 incoming = texture2D(tPortal, uv - refr / vec2(uAspect, 1.0)).rgb;
    vec3 col = mix(inputColor.rgb, incoming, wIn);
    col += uRim * band * (0.45 + 0.35 * n);
    outputColor = vec4(col, inputColor.a);
  }`;
class PortalEffect extends Effect {
  constructor() {
    super("PortalEffect", PORTAL_FRAG, {
      uniforms: new Map([["tPortal", new THREE.Uniform(portalTarget.texture)], ["uOn", new THREE.Uniform(0)], ["uCover", new THREE.Uniform(0)],
        ["uMode", new THREE.Uniform(1)], ["uTime", new THREE.Uniform(0)], ["uAspect", new THREE.Uniform(1)], ["uRim", new THREE.Uniform(new THREE.Color("#ff8fb4").multiplyScalar(0.7))]]),
    });
  }
}

/* No MSAA on the composer (the fixed DPR and the grain hide aliasing); bloom at half resolution, off on the low tier. */
function Effects() {
  const bloomOn = useUI((s) => TIERS[s.quality].bloom);
  // Built directly: with React 19 a `ref` prop on <Bloom> is serialised by the wrapper and throws on the circular effect.
  const bloom = useMemo(() => new BloomEffect({ mipmapBlur: true, intensity: 0.6, luminanceThreshold: 1.0, luminanceSmoothing: 0.25, radius: 0.7, resolutionScale: 0.5, kernelSize: KernelSize.MEDIUM }), []);
  const portal = useMemo(() => new PortalEffect(), []);
  const size = useThree((s) => s.size);
  useFrame((state) => {
    bloom.intensity = world.ch.bloom;
    const u = portal.uniforms, P = world.portal;
    u.get("uOn").value = P.on ? 1 : 0;
    u.get("uCover").value = P.cover;
    u.get("uMode").value = P.mode;
    u.get("uTime").value = rig.reduceMotion ? 0 : state.clock.elapsedTime;
    u.get("uAspect").value = size.width / Math.max(1, size.height);
  });
  return (
    <EffectComposer multisampling={0} enableNormalPass={false} stencilBuffer={false}>
      <primitive object={portal} dispose={null} />
      {bloomOn && <primitive object={bloom} dispose={null} />}
      <Vignette offset={0.28} darkness={0.62} />
      <Noise premultiply blendFunction={BlendFunction.SOFT_LIGHT} opacity={0.3} />
      <ToneMapping mode={ToneMappingMode.ACES_FILMIC} />
    </EffectComposer>
  );
}

/* Hands R3F's render step to the shared GSAP ticker and keeps the pixel ratio on the governor's tier. */
function LoopBridge() {
  const advance = useThree((s) => s.advance);
  const setDpr = useThree((s) => s.setDpr);
  const tier = useUI((s) => s.quality);
  useEffect(() => { loop.advance = (t) => advance(t); return () => { loop.advance = null; }; }, [advance]);
  useEffect(() => { setDpr(quality.dpr()); }, [tier, setDpr]);
  return null;
}

/* Real asset progress (bytes of the three GLBs) mirrored into the UI store for the DOM loader. */
function ProgressReporter() {
  const progress = useProgress((s) => s.progress);
  useEffect(() => { ui.set({ progress: Math.round(progress) }); }, [progress]);
  return null;
}

function World({ onReady }) {
  return (
    <>
      <ProgressReporter />
      <Canvas
        className="world-canvas"
        flat
        frameloop="never"
        dpr={quality.dpr()}
        gl={{ antialias: false, powerPreference: "high-performance", alpha: false, stencil: false, depth: true }}
        camera={{ fov: 36, near: 0.05, far: 160, position: [0.4, 0.25, 7.4] }}
        onCreated={({ gl }) => { gl.outputColorSpace = THREE.SRGBColorSpace; adaptToGPU(gl); }}
      >
        <LoopBridge />
        <Director />
        <PortalRender />
        <Lights />
        <Environment resolution={128} frames={1}>
          <Lightformer form="rect" intensity={2.2} color="#ffffff" position={[0, 4, 3]} scale={[6, 1.2, 1]} />
          <Lightformer form="rect" intensity={1.2} color="#ff9ab8" position={[-5, 1, -2]} rotation-y={Math.PI / 2} scale={[4, 2, 1]} />
          <Lightformer form="ring" intensity={1.6} color="#ffe6ee" position={[3, 2, 4]} scale={1.5} />
        </Environment>
        <Suspense fallback={null}>
          <GISet />
          <MucosaSet />
          <MicrobeSet />
          <ArenaSet />
          <Ready onReady={onReady} />
        </Suspense>
        <Dust />
        {debug.post && <Effects />}
      </Canvas>
    </>
  );
}
export default memo(World);

/* Warm-up before "Ready": every set's shaders and buffers are prepared exactly as real frames will use them.
 * Frames render into the composer's linear half-float buffer, and three.js keys programs on the output colour
 * space, so compiling against the screen built the wrong variants and every set recompiled (~700 ms, measured)
 * the first time it scrolled into view. Here: compile with a linear half-float target bound, then draw everything
 * once into a 4x4 target with culling off, which also uploads all geometry and instance buffers. */
function Ready({ onReady }) {
  const state = useRef({ frames: 0, done: false });
  const gl = useThree((s) => s.gl); const scene = useThree((s) => s.scene); const camera = useThree((s) => s.camera);
  useFrame(() => {
    const s = state.current;
    if (s.done || ++s.frames < 3) return;   // let the environment map and first-frame state settle
    s.done = true;
    const saved = [];
    scene.traverse((o) => { saved.push([o, o.visible, o.frustumCulled]); o.visible = true; o.frustumCulled = false; });
    const rt = new THREE.WebGLRenderTarget(4, 4, { type: THREE.HalfFloatType, depthBuffer: true });
    const prev = gl.getRenderTarget();
    gl.setRenderTarget(rt);
    const compiling = gl.compileAsync ? gl.compileAsync(scene, camera) : Promise.resolve(gl.compile(scene, camera));
    gl.setRenderTarget(prev);
    compiling.finally(() => {
      scene.traverse((o) => { o.visible = true; });
      gl.setRenderTarget(rt); gl.render(scene, camera); gl.setRenderTarget(prev);
      saved.forEach(([o, v, c]) => { o.visible = v; o.frustumCulled = c; });
      rt.dispose();
      onReady?.();
    });
  });
  return null;
}
