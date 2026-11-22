import * as THREE from "three";
import { useFrame, useThree } from "@react-three/fiber";
import { chapters, fogColorFor, setOrder } from "./chapters";
import { rig } from "./store";

/* Resolved per-frame world state. Mutated once per frame by <Director/> (priority -1), read by every set.
 * `portal` describes the second camera used while moving between sets (see PortalRender in World.jsx). */
export const world = {
  pos: new THREE.Vector3(), target: new THREE.Vector3(), fov: 40, roll: 0,
  ch: { ...chapters[0].world, inflamDriven: 0 }, veil: 0, fog: 0.02, fogColor: new THREE.Color(),
  sets: { gi: 1, mucosa: 0, microbe: 0, arena: 0 }, time: 0, seg: { a: 0, b: 0, t: 0 },
  portal: {
    on: false, set: null, hide: null, cover: 0, mode: 1,
    pos: new THREE.Vector3(), target: new THREE.Vector3(), fov: 40, roll: 0, fog: 0.02, fogColor: new THREE.Color(),
  },
};

const smooth3 = (t) => t * t * (3 - 2 * t);
const smooth5 = (t) => t * t * t * (t * (t * 6 - 15) + 10);
const clamp01 = (t) => Math.min(1, Math.max(0, t));
const fwd = new THREE.Vector3();
const UP = new THREE.Vector3(0, 1, 0);
const tmp = new THREE.Vector3();
const camOf = (c, mobile) => ({ p: mobile && c.cam.mp ? c.cam.mp : c.cam.p, t: mobile && c.cam.mt ? c.cam.mt : c.cam.t, fov: mobile && c.cam.mfov ? c.cam.mfov : c.cam.fov });

/* the window of a set-to-set segment in which both sets are on screen */
const P0 = 0.08, P1 = 0.92;

/* Uniform Catmull-Rom on arrays: continuous velocity through every endpoint of a set.
 * Neighbours from another set are replaced by the endpoint itself, so the path eases in and out at set edges. */
function catmull(out, p0, p1, p2, p3, t) {
  const t2 = t * t, t3 = t2 * t;
  for (let k = 0; k < 3; k++) {
    const a = p0[k], b = p1[k], c = p2[k], d = p3[k];
    out.setComponent(k, 0.5 * (2 * b + (-a + c) * t + (2 * a - 5 * b + 4 * c - d) * t2 + (-a + 3 * b - 3 * c + d) * t3));
  }
  return out;
}

/* Camera in the outgoing set: keeps travelling for the whole transition ("in" dives toward the subject while the
 * lens narrows, "out" pulls back while it widens). */
function poseOut(c, mode, s, pos, target) {
  fwd.set(c.t[0] - c.p[0], c.t[1] - c.p[1], c.t[2] - c.p[2]);
  const d = fwd.length(); fwd.divideScalar(d);
  pos.set(...c.p).addScaledVector(fwd, mode > 0 ? d * 0.7 * s : -d * 1.2 * s);
  target.set(...c.t);
  return c.fov + (mode > 0 ? -12 : 14) * s;
}
/* Camera in the incoming set: already moving when it first appears, and it lands exactly on the chapter frame. */
function poseIn(c, mode, s, pos, target) {
  const e = 1 - s;
  fwd.set(c.t[0] - c.p[0], c.t[1] - c.p[1], c.t[2] - c.p[2]);
  const d = fwd.length(); fwd.divideScalar(d);
  pos.set(...c.p).addScaledVector(fwd, mode > 0 ? -d * 0.85 * e : d * 0.55 * e);
  target.set(...c.t);
  return c.fov + (mode > 0 ? 16 : -10) * e;
}

export function resolve(progress, mobile, time) {
  const last = chapters.length - 1;
  const i = Math.min(last, Math.max(0, Math.floor(progress)));
  const j = Math.min(last, i + 1);
  const raw = j === i ? 0 : Math.min(1, Math.max(0, progress - i));
  const a = chapters[i], b = chapters[j];
  const crossing = a.set !== b.set;
  const ca = camOf(a, mobile), cb = camOf(b, mobile);
  const P = world.portal;
  P.on = false; P.hide = null; world.roll = 0;
  for (const s of setOrder) world.sets[s] = 0;

  if (crossing) {
    /* Scale transformation, one continuous move with no cut:
     * both cameras move for the whole segment; the incoming set opens inside the outgoing one through a growing
     * membrane iris ("in"), or the outgoing set shrinks into a closing iris inside the larger one ("out").
     * When the iris has fully covered the frame (P1), the main camera is exactly where the portal camera was. */
    const mode = b.tr === "out" ? -1 : 1;
    const s = smooth5(raw);
    const cover = smooth3(clamp01((raw - P0) / (P1 - P0)));
    if (raw < P1) {
      world.fov = poseOut(ca, mode, s, world.pos, world.target);
      world.roll = Math.sin(Math.PI * raw) * 0.05 * mode;
      world.sets[a.set] = 1;
      if (raw > P0) {
        P.on = true; P.set = b.set; P.hide = b.set; P.cover = cover; P.mode = mode;
        P.fov = poseIn(cb, mode, s, P.pos, P.target);
        P.roll = -Math.sin(Math.PI * raw) * 0.05 * mode;
        P.fog = b.world.fog; P.fogColor.set(fogColorFor(b.set));
        world.sets[b.set] = 1;    // keep its animation running; PortalRender hides it from the main pass
      }
      world.fog = a.world.fog; world.fogColor.set(fogColorFor(a.set));
    } else {
      world.fov = poseIn(cb, mode, s, world.pos, world.target);
      world.roll = -Math.sin(Math.PI * raw) * 0.05 * mode;
      world.sets[b.set] = 1;
      world.fog = b.world.fog; world.fogColor.set(fogColorFor(b.set));
    }
  } else {
    // inside a set: one continuous spline; a light ease keeps a hint of dwell at each composed frame
    const t = THREE.MathUtils.lerp(raw, smooth3(raw), 0.35);
    const prev = i > 0 && chapters[i - 1].set === a.set ? camOf(chapters[i - 1], mobile) : ca;
    const next = j < last && chapters[j + 1].set === b.set ? camOf(chapters[j + 1], mobile) : cb;
    catmull(world.pos, prev.p, ca.p, cb.p, next.p, t);
    catmull(world.target, prev.t, ca.t, cb.t, next.t, t);
    world.fov = THREE.MathUtils.lerp(ca.fov, cb.fov, smooth3(raw));
    world.sets[a.set] = 1;
  }

  const tc = smooth3(raw);
  const orbit = THREE.MathUtils.lerp(a.world.orbit, b.world.orbit, tc);
  if (orbit > 0 && !rig.calm && !crossing) {
    const ang = Math.sin(time * 0.11) * orbit * 3.2;
    tmp.copy(world.pos).sub(world.target).applyAxisAngle(UP, ang);
    world.pos.copy(world.target).add(tmp);
  }

  for (const k in a.world) world.ch[k] = THREE.MathUtils.lerp(a.world[k], b.world[k] ?? a.world[k], tc);
  world.ch.inflamDriven = a.world.inflam < 0 || b.world.inflam < 0 ? (a.world.inflam < 0 && b.world.inflam < 0 ? 1 : a.world.inflam < 0 ? 1 - tc : tc) : 0;

  if (!crossing) {
    world.fog = world.ch.fog;
    world.fogColor.set(fogColorFor(a.set));
  }
  world.veil = 0;
  world.seg = { a: i, b: j, t: raw };
  world.time = time;
  return world;
}

export function Director() {
  const { camera, scene, size, gl } = useThree();
  if (import.meta.env.DEV && typeof window !== "undefined") window.__mt = { world, rig, camera, scene, gl };
  useFrame((state, dt) => {
    rig.mobile = size.width < 760;
    resolve(rig.smooth, rig.mobile, state.clock.elapsedTime);
    // pointer micro-parallax on top of the authored path (eased, clamped, off for reduced motion)
    const k = 1 - Math.exp(-4 * Math.min(dt, 0.05));
    rig.par.x += ((rig.calm ? 0 : rig.pointer.x * 0.12) - rig.par.x) * k;
    rig.par.y += ((rig.calm ? 0 : rig.pointer.y * 0.08) - rig.par.y) * k;
    camera.position.copy(world.pos);
    camera.position.x += rig.par.x; camera.position.y += rig.par.y;
    camera.lookAt(world.target);
    if (world.roll && !rig.calm) camera.rotateZ(world.roll);
    if (Math.abs(camera.fov - world.fov) > 0.01) { camera.fov = world.fov; camera.updateProjectionMatrix(); }
    if (!scene.fog) scene.fog = new THREE.FogExp2(world.fogColor, world.fog);
    scene.fog.color.copy(world.fogColor); scene.fog.density = world.fog;
    if (!scene.background) scene.background = new THREE.Color();
    scene.background.copy(world.fogColor);
  }, -1);
  return null;
}
