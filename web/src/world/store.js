import { useSyncExternalStore } from "react";

/* Per-frame rig: mutated by the scroll conductor, read inside useFrame. Never triggers React renders. */
export const rig = {
  exact: 0, smooth: 0, index: 0, direction: 1,
  pointer: { x: 0, y: 0 }, par: { x: 0, y: 0 }, mobile: false,
  /* reduceMotion: the visitor pressed "Reduce motion": the camera snaps between chapters, nothing animates.
   * calm: the operating system asks for reduced motion (on Windows this follows "Animate controls and elements
   * inside windows", often switched off for speed). Scroll-driven motion stays continuous, because the visitor
   * drives it; only self-running motion (dust, idle orbit, pointer parallax, camera roll) is removed. */
  reduceMotion: false, calm: false,
};

/* the visitor's explicit motion choice, remembered per device ("reduced" | "full" | null) */
export const motionPref = {
  get() { try { return localStorage.getItem("micro-trace-motion"); } catch { return null; } },
  set(v) { try { localStorage.setItem("micro-trace-motion", v); } catch { /* private mode: choice lasts this page only */ } },
};

/* UI state shared by DOM and 3D (low frequency). */
let state = {
  chapter: 0,
  subtype: "scan",       // scan | fragile | replication
  uMode: "U0",           // U0 | U2 (U2 only when the export carries it)
  u3: false,
  acc: 0.5,              // U3 acceptance target (share of forecasts kept)
  safety: "coverage",    // coverage | strata | width
  quality: 0,            // index into quality TIERS
  sim: null,             // latest simulator response (or static baseline)
  simParticipant: null,
  hoverSpecies: null,
  progress: 0,
};
const listeners = new Set();
export const ui = {
  get: () => state,
  set: (patch) => {
    const next = typeof patch === "function" ? patch(state) : patch;
    let changed = false;
    for (const k in next) if (state[k] !== next[k]) { changed = true; break; }
    if (!changed) return;                       // no-op updates must not wake every subscriber
    state = { ...state, ...next }; listeners.forEach((l) => l());
  },
  subscribe: (l) => { listeners.add(l); return () => listeners.delete(l); },
};
export function useUI(selector = (s) => s) {
  return useSyncExternalStore(ui.subscribe, () => selector(state), () => selector(state));
}
