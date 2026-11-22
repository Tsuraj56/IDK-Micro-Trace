import { ui } from "./store";

/* Quality governor: start high on discrete GPUs, medium on integrated GPUs and phones, watch real frame intervals,
 * and step down only after a sustained miss. Cheapest levers first: pixel ratio (low renders below native and is
 * upscaled), then bloom, then instance and particle counts and the transition portal's resolution. Never steps back
 * up within a visit, so the picture does not oscillate. */
export const TIERS = [
  { name: "high", dpr: 1.5, bloom: true, villi: 1, particles: 1, dust: true, portal: 1 },
  { name: "medium", dpr: 1.0, bloom: true, villi: 0.6, particles: 0.6, dust: true, portal: 0.75 },
  { name: "low", dpr: 0.75, bloom: false, villi: 0.35, particles: 0.4, dust: false, portal: 0.5 },
];

/* Integrated GPUs (Intel UHD / Iris, AMD APUs, phone GPUs) start on medium. On dual-GPU laptops the browser often
 * runs on the integrated chip unless Windows assigns it the discrete one. */
export function isIntegratedGPU(gl) {
  try {
    const ctx = gl.getContext();
    const ext = ctx.getExtension("WEBGL_debug_renderer_info");
    const name = ext ? ctx.getParameter(ext.UNMASKED_RENDERER_WEBGL) : ctx.getParameter(ctx.RENDERER);
    return /intel|iris|uhd|radeon\(tm\) graphics|radeon graphics|vega \d+ graphics|mali|adreno|powervr|apple gpu/i.test(String(name));
  } catch { return false; }
}

const WINDOW = 60;         // frames per verdict
const BUDGET_MS = 21;      // ~48 fps sustained
const WARMUP_MS = 3000;    // ignore shader warm-up and asset decode

export const quality = {
  tier: 0,
  get t() { return TIERS[this.tier]; },
  dpr() { return Math.min(typeof devicePixelRatio === "number" ? devicePixelRatio : 1, TIERS[this.tier].dpr); },
};

let samples = [], since = 0, readyAt = 0;

const mark = () => { document.documentElement.dataset.quality = TIERS[quality.tier].name; };

/* diagnostics: ?q=high|medium|low pins a tier (governor off); ?post=0 skips post-processing */
const params = typeof location !== "undefined" ? new URLSearchParams(location.search) : new URLSearchParams();
const pinned = TIERS.findIndex((t) => t.name === params.get("q"));
export const debug = { pinned: pinned >= 0, post: params.get("post") !== "0" };

export function initQuality({ mobile }) {
  quality.tier = pinned >= 0 ? pinned : mobile || integrated ? 1 : 0;
  samples = []; since = 0; readyAt = debug.pinned ? 0 : performance.now();
  ui.set({ quality: quality.tier }); mark();
}

/* called once the WebGL context exists: integrated GPUs start one tier lower (unless a tier is pinned) */
let integrated = false;
export function adaptToGPU(gl) {
  integrated = isIntegratedGPU(gl);
  if (pinned >= 0 || !integrated || quality.tier >= 1) return;
  quality.tier = 1; ui.set({ quality: 1 }); mark();
}

/* called once per frame with the real interval in ms */
export function sampleFrame(deltaMs) {
  if (!readyAt || document.hidden || deltaMs > 250) return;
  const now = performance.now();
  if (now - readyAt < WARMUP_MS || now - since < 1500) return;
  samples.push(deltaMs);
  if (samples.length < WINDOW) return;
  samples.sort((a, b) => a - b);
  const median = samples[Math.floor(samples.length / 2)];
  samples = [];
  if (median > BUDGET_MS && quality.tier < TIERS.length - 1) {
    quality.tier += 1; since = now;
    ui.set({ quality: quality.tier }); mark();
    if (import.meta.env.DEV) console.info(`[quality] median frame ${median.toFixed(1)} ms -> ${TIERS[quality.tier].name}`);
  }
}
