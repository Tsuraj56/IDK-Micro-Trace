/* Site data (exported by micro_trace.webapp.export; development partition only). */
let cache = null;
export async function loadSiteData() {
  if (cache) return cache;
  const res = await fetch("/data/site_data.json");
  if (!res.ok) throw new Error(`site_data.json ${res.status}`);
  cache = await res.json();
  cache.featured = pickFeatured(cache.simulator.participants);
  return cache;
}
export const getSiteData = () => cache;

/* The C1 story participant: most visits, with a real rise in calprotectin, chosen deterministically. */
function pickFeatured(parts) {
  let best = null, bestScore = -Infinity;
  for (const p of parts) {
    if (p.visits.length < 5) continue;
    const ys = p.visits.map((v) => Math.log10(v.indexFc + 1)).concat(Math.log10(p.visits.at(-1).futureFc + 1));
    const range = Math.max(...ys) - Math.min(...ys);
    const score = p.visits.length * 0.25 + range + (ys.at(-1) > ys.at(-2) ? 0.6 : 0);
    if (score > bestScore) { bestScore = score; best = p; }
  }
  return best ?? parts[0];
}

export const log2fc = (v) => Math.max(0, 10 ** v - 1);
export const fc2log = (v) => Math.log10(v + 1);

/* Interval bounds of the active conformal mode: U0 always exists; U2 only when the export carries it. */
const keysFor = (mode) => (mode === "U2" ? ["u2Lo", "u2Hi"] : ["u0Lo", "u0Hi"]);
export const hasU2 = (rows) => rows.length > 0 && rows.every((r) => r.u2Lo != null && r.u2Hi != null);
export const hasU3 = (rows) => rows.length > 0 && rows.every((r) => r.rej != null);

/* Live coverage of the C3 out-of-fold rows, for the DOM figures. Strata use the index-visit FC (known at
 * forecast time), never the retrospective next-visit FC. `minFc` inclusive, `maxFc` exclusive, in ug/g. */
export function coverage(rows, mode, { minFc = -Infinity, maxFc = Infinity } = {}) {
  const [lo, hi] = keysFor(mode);
  const sel = rows.filter((r) => r.indexFc >= minFc && r.indexFc < maxFc);
  const hit = sel.filter((r) => r.y >= r[lo] && r.y <= r[hi]).length;
  return { n: sel.length, cov: sel.length ? hit / sel.length : 0 };
}

/* Share of intervals containing both clinical cutoffs (50 and 250 ug/g). */
export function spanning(rows, mode) {
  const [lo, hi] = keysFor(mode);
  const a = Math.log10(51), b = Math.log10(251);
  const n = rows.filter((r) => r[lo] <= a && r[hi] >= b).length;
  return { n, share: rows.length ? n / rows.length : 0 };
}

/* U3 selective abstention (only when the export carries it): keep forecasts whose rejection level is below the
 * acceptance target. rej = highest target at which the forecast is withheld, 0 = never withheld. */
export function acceptance(rows, acc) {
  if (!hasU3(rows)) return { n: rows.length, share: 1, mae: 0, cov: 0 };
  const kept = rows.filter((r) => r.rej < acc - 1e-9);
  const n = kept.length;
  const mae = n ? kept.reduce((s, r) => s + Math.abs(r.y - r.yHat), 0) / n : 0;
  const cov = n ? kept.filter((r) => r.y >= r.u2Lo && r.y <= r.u2Hi).length / n : 0;
  return { n, share: rows.length ? n / rows.length : 0, mae, cov };
}

/* Scoreboard models: story.js lists which models to show; the errors come from the exported C1 block. */
export function boardModels(site, spec) {
  const list = spec.models.map((m) => {
    const e = site.c1.models[m.key];
    if (!e) throw new Error(`site_data.c1.models lacks ${m.key}`);
    return { ...m, mae: e.mae, label: spec.label(e) };
  });
  return list.sort((a, b) => b.mae - a.mae);
}
