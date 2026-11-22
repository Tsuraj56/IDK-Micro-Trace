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

/* Live coverage of the C3 out-of-fold rows, for the DOM figures. */
export function coverage(rows, mode, { flareOnly = false, accepted = false } = {}) {
  const sel = rows.filter((r) => (!flareOnly || r.fc >= 250) && (!accepted || r.acc50));
  const lo = mode === "U1" ? "u1Lo" : "u2Lo", hi = mode === "U1" ? "u1Hi" : "u2Hi";
  const hit = sel.filter((r) => r.y >= r[lo] && r.y <= r[hi]).length;
  return { n: sel.length, cov: sel.length ? hit / sel.length : 0 };
}

/* U3 selective abstention on the wall: keep forecasts whose rejection level is below the acceptance target.
 * rej = highest target at which the forecast is withheld (train-fold tau), 0 = never withheld. */
export function acceptance(rows, acc) {
  const kept = rows.filter((r) => (r.rej ?? (r.acc50 ? 0 : 0.5)) < acc - 1e-9);
  const n = kept.length;
  const mae = n ? kept.reduce((s, r) => s + Math.abs(r.y - r.yHat), 0) / n : 0;
  const cov = n ? kept.filter((r) => r.y >= r.u2Lo && r.y <= r.u2Hi).length / n : 0;
  return { n, share: rows.length ? n / rows.length : 0, mae, cov };
}
