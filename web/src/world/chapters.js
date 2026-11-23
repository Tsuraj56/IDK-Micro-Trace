/* Chapter ledger: one entry per [data-cam] section, in document order.
 * Connected sets at different scales, joined through a tissue-coloured veil (dense fog) so no set is seen teleporting:
 *   gi       macro anatomy at the origin (BodyParts3D, ~4.2 units tall)
 *   mucosa   mucosal wall at MUCOSA (villi -> crypts terrain, 16 x 10 units)
 *   microbe  bacteria in the mucus layer at MICROBE
 *   arena    the conformal arena (286 out-of-fold U0 intervals on a curved wall) at ARENA
 * Inside a set the camera follows one continuous Catmull-Rom path through these endpoints (director.js), so
 * scrolling never stops and restarts at a chapter boundary. Between sets, `tr` on the entering chapter picks the
 * scale push-through: "in" dives into a smaller scale, "out" pulls back to a larger one.
 */
export const SETS = { gi: [0, 0, 0], mucosa: [0, -40, 0], microbe: [0, -80, 0], arena: [0, -120, 0] };
const at = (set, v) => [SETS[set][0] + v[0], SETS[set][1] + v[1], SETS[set][2] + v[2]];

const FOG = { gi: "#0d060b", mucosa: "#2a0c1c", microbe: "#3b1226", arena: "#0d060b" };

/* world channels interpolated between neighbouring chapters:
 * fog: exp2 density, threads: cohort-thread visibility, locked: emphasis on the sealed test threads,
 * hist/persist/fcast: C1 trajectory reveal, board: C1 error pillars,
 * inflam: mucosa inflammation (0 healthy .. 1 flare; -1 = driven by the simulator),
 * key: endoscope light, bloom: bloom intensity, giFocus: disease-to-anatomy highlight, orbit: idle drift */
const base = { fog: 0.02, threads: 0, locked: 0, hist: 0, persist: 0, fcast: 0, board: 0, inflam: 0.12, key: 1, bloom: 0.55, giFocus: 0, orbit: 0 };
const muc = { ...base, fog: 0.045, key: 0.8 };
const mic = { ...base, fog: 0.035, key: 1.1, bloom: 0.75 };
const are = { ...base, fog: 0.012, key: 0.8, bloom: 0.85 };

export const chapters = [
  /* hero: gut (4.2 units) fills ~62% of the height, its centre lifted ~11% above screen centre, clear of the title */
  { id: "hero", set: "gi", cam: { p: [0.6, -0.55, 10.8], t: [0.15, -0.95, 0], fov: 38, mp: [0, -1.1, 14.5], mt: [0, -1.8, 0], mfov: 46 },
    world: { ...base, threads: 0.35, orbit: 0.06 } },
  { id: "cohort", set: "gi", cam: { p: [-3.1, 1.2, 5.6], t: [-1.55, 0.1, 0], fov: 36, mp: [-1.6, 1.6, 9.6], mt: [0, 0.3, 0], mfov: 44 },
    world: { ...base, threads: 1, giFocus: 1, orbit: 0.02 } },
  { id: "data", set: "gi", cam: { p: [3.4, 1.9, 5.2], t: [1.45, 0.7, 0], fov: 36, mp: [1.8, 1.8, 9.8], mt: [0, 0.4, 0], mfov: 44 },
    world: { ...base, threads: 1, giFocus: 0.4 } },
  { id: "locked", set: "gi", cam: { p: [-4.2, -1.1, 4.4], t: [-1.7, -0.75, 0.1], fov: 38, mp: [-2.4, -0.4, 9.4], mt: [0, -0.4, 0], mfov: 46 },
    world: { ...base, threads: 1, locked: 1, giFocus: 0.6 } },
  { id: "observe", set: "mucosa", tr: "in", cam: { p: at("mucosa", [-6.4, 2.5, 5.6]), t: at("mucosa", [-3.4, 1.35, -1.9]), fov: 42, mp: at("mucosa", [-4.4, 3.2, 9.4]), mt: at("mucosa", [-2.6, 1.5, -1.9]), mfov: 54 },
    world: { ...muc, hist: 1 } },
  { id: "anchor", set: "mucosa", cam: { p: at("mucosa", [-1.7, 2.9, 6.8]), t: at("mucosa", [-0.9, 1.4, -1.9]), fov: 42, mp: at("mucosa", [-0.9, 3.6, 10.4]), mt: at("mucosa", [-0.6, 1.6, -1.9]), mfov: 54 },
    world: { ...muc, hist: 1, persist: 1 } },
  { id: "forecast", set: "mucosa", cam: { p: at("mucosa", [3.0, 3.3, 7.6]), t: at("mucosa", [1.9, 1.45, -1.9]), fov: 42, mp: at("mucosa", [1.6, 4.0, 11.2]), mt: at("mucosa", [1.2, 1.6, -1.9]), mfov: 54 },
    world: { ...muc, hist: 1, persist: 1, fcast: 1, bloom: 0.7 } },
  /* the error pillars stand on the colonic crypt plain in front of the trajectory */
  /* pillar row spans x -0.55..6.3 (centre 2.9, 6.9 units); at ~10.5 units and fov 40 it fills ~57% of the width,
   * and aiming 1.9 units left of its centre puts it in the right-hand part of the frame, clear of the copy column */
  { id: "board", set: "mucosa", cam: { p: at("mucosa", [1.5, 3.2, 11.8]), t: at("mucosa", [0.95, 1.3, 1.3]), fov: 40, mp: at("mucosa", [2.9, 4.4, 16]), mt: at("mucosa", [2.9, 2.6, 1.3]), mfov: 58 },
    world: { ...muc, board: 1, bloom: 0.7 } },
  { id: "scan", set: "microbe", tr: "in", cam: { p: at("microbe", [0.4, 2.6, 12.5]), t: at("microbe", [0, -0.2, 0]), fov: 44, mp: at("microbe", [0, 2.8, 19]), mfov: 54 },
    world: { ...mic }, subtype: "scan" },
  { id: "fragile", set: "microbe", cam: { p: at("microbe", [0, 0.6, 14.5]), t: at("microbe", [0, 0, 0]), fov: 44, mp: at("microbe", [0, 0.8, 21]), mfov: 54 },
    world: { ...mic }, subtype: "fragile" },
  { id: "replication", set: "microbe", cam: { p: at("microbe", [-4.2, 1.0, 9.4]), t: at("microbe", [-3.0, 0.1, 0]), fov: 42, mp: at("microbe", [-2.6, 1.2, 14]), mfov: 52 },
    world: { ...mic }, subtype: "replication" },
  { id: "arena", set: "arena", tr: "out", cam: { p: at("arena", [0, 3.3, 6.5]), t: at("arena", [0, 3.1, -10]), fov: 56, mp: at("arena", [0, 3.4, 9.5]), mfov: 70 },
    world: { ...are }, safety: "coverage" },
  { id: "strata", set: "arena", cam: { p: at("arena", [3.2, 4.6, 0.8]), t: at("arena", [8.6, 4.3, -4.6]), fov: 44, mp: at("arena", [1.8, 4.8, 3.2]), mfov: 60 },
    world: { ...are }, safety: "strata" },
  { id: "width", set: "arena", cam: { p: at("arena", [-2.6, 6.4, 5.8]), t: at("arena", [0.6, 2.6, -9]), fov: 52, mp: at("arena", [-1.2, 6.8, 9.4]), mfov: 66 },
    world: { ...are }, safety: "width" },
  { id: "proof", set: "arena", cam: { p: at("arena", [0, 8, 9.5]), t: at("arena", [0, 2, -6]), fov: 50, mp: at("arena", [0, 9, 13]), mfov: 60 },
    world: { ...are, bloom: 0.55 } },
  { id: "simulator", set: "mucosa", tr: "in", cam: { p: at("mucosa", [1.6, 4.0, 8.4]), t: at("mucosa", [-1.4, 1.1, -1.2]), fov: 46, mp: at("mucosa", [-0.4, 5.6, 11]), mt: at("mucosa", [-0.4, 1.2, -1.2]), mfov: 58 },
    world: { ...base, fog: 0.04, hist: 1, fcast: 1, key: 0.85, bloom: 0.7, inflam: -1 } },
  { id: "footer", set: "gi", tr: "out", cam: { p: [0, 0.4, 9.8], t: [0, 0.1, 0], fov: 34, mp: [0, 0.6, 13.5], mfov: 44 },
    world: { ...base, threads: 0.5, orbit: 0.08 } },
];

/* top navigation: chapter index ranges, derived from chapter ids so the ranges can never drift from the list */
const at_ = (id) => { const k = chapters.findIndex((c) => c.id === id); if (k < 0) throw new Error(`unknown chapter ${id}`); return k; };
const span = (a, b) => [at_(a), at_(b)];
export const NAV_RANGES = {
  cohort: span("cohort", "locked"), forecast: span("observe", "board"), discovery: span("scan", "replication"),
  safety: span("arena", "width"), simulator: span("simulator", "simulator"),
};

export const fogColorFor = (set) => FOG[set];
export const setOrder = ["gi", "mucosa", "microbe", "arena"];
