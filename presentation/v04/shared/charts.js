// SVG research figures, redrawn from paper v0.4 data. Coordinates are stage pixels (1920×1080 basis).
import { MAE, CONTRASTS, C1, C2, C3, COHORT } from './data.js';

const sc = (d0, d1, r0, r1) => (v) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
const f3 = (v) => v.toFixed(3), f4 = (v) => v.toFixed(4);
const pct = (v, d = 1) => (v * 100).toFixed(d) + '%';
const GROUP_COL = { baseline: 'var(--pale)', clinical: 'var(--blue)', microbiome: 'var(--lav)' };

// ---------- C1: MAE dot plot with animated, clearly-labelled axis rescale ----------
export function maeChart({ W = 1060, H = 640, left = 290, right = 150, top = 40, accent = 'var(--amber)' } = {}) {
  const rows = MAE; const rowH = (H - top - 70) / (rows.length + 2);
  let y = top; const ys = []; let lastG = null; const gaps = [];
  rows.forEach((r) => { if (lastG && r.group !== lastG) { y += rowH * 0.7; gaps.push(y - rowH * 0.35); } ys.push(y + rowH / 2); y += rowH; lastG = r.group; });
  const plotR = W - right, axisY = y + 10;
  const doms = { full: [0, 0.55], zoom: [0.2, 0.34] };
  const ticks = { full: [0, 0.1, 0.2, 0.3, 0.4, 0.5], zoom: [0.2, 0.22, 0.24, 0.26, 0.28, 0.3, 0.32, 0.34] };
  const tickSvg = (k) => { const x = sc(...doms[k], left, plotR); return `<g class="tk tk-${k}">${ticks[k].map((t) => `<line class="grid" x1="${x(t)}" x2="${x(t)}" y1="${top - 10}" y2="${axisY}"/><text class="tick" x="${x(t)}" y="${axisY + 24}" text-anchor="middle">${t.toFixed(2)}</text>`).join('')}</g>`; };
  const svg = `<svg class="chart mae" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    <style>.mae .tk{transition:opacity .9s}.mae[data-dom=full] .tk-zoom,.mae[data-dom=zoom] .tk-full{opacity:0}
      .mae .mv{transition:transform 1.6s cubic-bezier(.65,0,.35,1)}.mae .ci{transform-box:view-box;transform-origin:0 0;transition:transform 1.6s cubic-bezier(.65,0,.35,1),opacity .8s}
      .mae[data-ci=off] .ci{opacity:0}.mae .zoomnote{opacity:0}.mae[data-dom=zoom] .zoomnote{opacity:1}
      .mae .off-mark{opacity:0}.mae .row.off .off-mark{opacity:1}.mae .row.off .dot{opacity:.0}
      .mae .row .nm{transition:fill .6s,opacity .6s}.mae[data-hl] .row:not(.hl) .nm{opacity:.55}.mae[data-hl] .row:not(.hl) .val{opacity:.45}
      .mae .val{font:15px var(--mono);fill:var(--mute)}.mae .row.hl .val{fill:${accent}}</style>
    ${tickSvg('full')}${tickSvg('zoom')}
    <line class="ax" x1="${left}" x2="${plotR}" y1="${axisY}" y2="${axisY}"/>
    ${gaps.map((g) => `<line class="grid" x1="20" x2="${W - 10}" y1="${g}" y2="${g}" style="stroke-dasharray:2 5"/>`).join('')}
    <text class="tick" x="${(left + plotR) / 2}" y="${axisY + 54}" text-anchor="middle" style="font-size:14px;fill:var(--mute)">MAE on log10(FC+1) · development · lower is better</text>
    <text class="tick zoomnote" x="${plotR}" y="${top - 18}" text-anchor="end" style="fill:${accent};font-size:13px">AXIS RESCALED · 0.20–0.34 · bars = 95% CI</text>
    <text class="tick" x="${plotR + 20}" y="${top - 18}" style="font-size:12px">MAE</text>
    ${rows.map((r, i) => `<g class="row g-${r.group}" data-id="${r.id}" transform="translate(0,${ys[i]})">
        <text class="nm lbl" x="${left - 22}" y="6" text-anchor="end" style="fill:${r.best ? accent : 'var(--ink)'};font-size:17px">${r.name}</text>
        <rect class="ci" x="0" y="-1.5" width="1" height="3" fill="${GROUP_COL[r.group]}" opacity=".55"/>
        <g class="mv"><circle class="dot" r="${r.best ? 9 : 7}" fill="${r.best ? accent : GROUP_COL[r.group]}" stroke="var(--void)" stroke-width="2"/>
          <path class="off-mark" d="M-8,-8 L4,0 L-8,8" fill="none" stroke="${GROUP_COL[r.group]}" stroke-width="2"/></g>
        <text class="val" x="${plotR + 20}" y="5">${f4(r.mae)}</text></g>`).join('')}
    <g class="glabels">${['baseline', 'clinical', 'microbiome'].map((g) => { const idx = rows.findIndex((r) => r.group === g); return `<text x="20" y="${ys[idx] - rowH * 0.62}" style="font:600 11px var(--mono);letter-spacing:.18em;fill:${GROUP_COL[g]};opacity:.85">${g.toUpperCase()}</text>`; }).join('')}</g>
  </svg>`;
  const wrap = document.createElement('div'); wrap.innerHTML = svg; const el = wrap.firstElementChild;
  function set({ dom = 'full', ci = false, hl = null } = {}) {
    const x = sc(...doms[dom], left, plotR);
    el.dataset.dom = dom; el.dataset.ci = ci ? 'on' : 'off'; if (hl) el.dataset.hl = hl; else delete el.dataset.hl;
    el.querySelectorAll('.row').forEach((g, i) => {
      const r = rows[i]; const off = r.mae > doms[dom][1];
      const px = Math.min(x(r.mae), plotR);
      g.classList.toggle('off', off); g.classList.toggle('hl', !!hl && (hl === r.id || hl === r.group));
      g.querySelector('.mv').style.transform = `translate(${px}px,0px)`;
      const lo = Math.max(x(r.ci[0]), left), hi = Math.min(x(r.ci[1]), plotR);
      g.querySelector('.ci').style.transform = `translate(${lo}px,0px) scale(${Math.max(hi - lo, 0.001)},1)`;
    });
  }
  set({ dom: 'full' });
  // window-pixel positions of each dot for a domain (used by 3D morphs)
  el.dotPositions = (dom = 'full') => { const x = sc(...doms[dom], left, plotR); return rows.map((r, i) => ({ id: r.id, group: r.group, best: !!r.best, x: Math.min(x(r.mae), plotR), y: ys[i] })); };
  el.set = set; el.W = W; el.H = H;
  return el;
}

// ---------- C1: confirmatory contrasts (Figure 2) ----------
export function contrastChart({ W = 1000, H = 470, left = 290, right = 170, top = 50, accent = 'var(--amber)' } = {}) {
  const x = sc(-0.04, 0.03, left, W - right); const rh = 56;
  const rows = CONTRASTS.map((c, i) => ({ ...c, y: top + 30 + i * rh + (c.fam === 'clinical' ? 34 : 0) }));
  const bottom = rows[rows.length - 1].y + 50;
  return `<svg class="chart contrast" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    ${[-0.04, -0.02, 0, 0.02].map((t) => `<line class="grid" x1="${x(t)}" x2="${x(t)}" y1="${top}" y2="${bottom}"/><text class="tick" x="${x(t)}" y="${bottom + 24}" text-anchor="middle">${t === 0 ? '0' : t.toFixed(2)}</text>`).join('')}
    <line x1="${x(0)}" x2="${x(0)}" y1="${top - 6}" y2="${bottom}" stroke="var(--pale)" stroke-width="1.4" opacity=".6"/>
    <text class="tick" x="${x(0) - 12}" y="${top - 2}" text-anchor="end" style="font-size:13px">← favours reference</text>
    <text class="tick" x="${x(0) + 12}" y="${top - 2}" style="font-size:13px">favours candidate →</text>
    <text class="tick" x="${W - right + 30}" y="${top - 2}" style="font-size:12px;letter-spacing:.1em">HOLM p</text>
    <text x="16" y="${rows[0].y - 30}" style="font:600 11px var(--mono);letter-spacing:.18em;fill:var(--lav)">MICROBIOME FAMILY</text>
    <text x="16" y="${rows[4].y - 30}" style="font:600 11px var(--mono);letter-spacing:.18em;fill:var(--blue)">CLINICAL FAMILY</text>
    ${rows.map((r) => `<g transform="translate(0,${r.y})">
      <text class="lbl" x="${left - 20}" y="6" text-anchor="end" style="font-size:16px">${r.label}</text>
      <line x1="${x(r.ci[0])}" x2="${x(r.ci[1])}" y1="0" y2="0" stroke="${r.fam === 'microbiome' ? 'var(--lav)' : 'var(--blue)'}" stroke-width="2.2"/>
      <rect x="${x(r.d) - 7}" y="-7" width="14" height="14" fill="${r.fam === 'microbiome' ? 'var(--lav)' : 'var(--blue)'}" transform="rotate(45 ${x(r.d)} 0)"/>
      <text x="${W - right + 30}" y="6" style="font:600 16px var(--mono);fill:${r.holm < 0.05 ? accent : 'var(--mute)'}">${r.holm.toFixed(3)}</text></g>`).join('')}
    <text class="tick" x="${(left + W - right) / 2}" y="${bottom + 54}" text-anchor="middle" style="font-size:13px">Difference in MAE (reference − candidate), development, 95% CI</text>
  </svg>`;
}

// ---------- C1: accuracy vs detection ----------
export function riseChart({ accent = 'var(--amber)' } = {}) {
  const cells = Array.from({ length: C1.rises }, (_, i) => { const cx = 30 + (i % 8) * 58, cy = 30 + Math.floor(i / 8) * 58, hit = i < C1.risesFlagged;
    return `<circle cx="${cx}" cy="${cy}" r="19" fill="${hit ? accent : 'none'}" stroke="${hit ? accent : 'rgba(216,196,250,.35)'}" stroke-width="2"/>${hit ? '' : `<line x1="${cx - 7}" y1="${cy - 7}" x2="${cx + 7}" y2="${cy + 7}" stroke="rgba(216,196,250,.25)" stroke-width="1.5"/>`}`; }).join('');
  return `<svg class="chart rise" viewBox="0 0 480 250" width="480" height="250">${cells}</svg>`;
}

// ---------- Cohort flow (Figure 1) ----------
export function flowChart({ W = 1200, H = 720, accent = 'var(--amber)' } = {}) {
  const cx = 430, bw = 560, bh = 66; const ys = [40, 150, 260, 370];
  const box = (x, y, w, h, t1, t2, cls = '', col = 'var(--line)') => `<g class="${cls}"><rect x="${x - w / 2}" y="${y}" width="${w}" height="${h}" rx="6" fill="rgba(23,18,43,.78)" stroke="${col}" stroke-width="1.4"/>
      <text x="${x}" y="${y + 28}" text-anchor="middle" style="font-size:16px;fill:var(--mute)">${t1}</text><text x="${x}" y="${y + 54}" text-anchor="middle" style="font:600 19px var(--mono);fill:var(--ink)">${t2}</text></g>`;
  let s = `<svg class="chart flow" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">`;
  COHORT.flow.forEach((f, i) => {
    s += `<g data-s="${i === 0 ? 0 : 1}">`;
    if (i > 0) s += `<line x1="${cx}" x2="${cx}" y1="${ys[i - 1] + bh}" y2="${ys[i]}" stroke="var(--dim)" stroke-width="1.4"/><line x1="${cx}" x2="${cx + 380}" y1="${ys[i] - 22}" y2="${ys[i] - 22}" stroke="var(--dim)" stroke-width="1" stroke-dasharray="3 4"/><text x="${cx + 392}" y="${ys[i] - 17}" style="font:15px var(--mono);fill:var(--dim)">excluded ${f.excluded}</text>`;
    s += box(cx, ys[i], bw, bh, f.label, `n = ${f.n}`) + '</g>';
  });
  const by = 500, py = 620;
  s += `<g data-s="2"><path d="M${cx},${ys[3] + bh} L${cx - 220},${by} M${cx},${ys[3] + bh} L${cx + 300},${by}" stroke="var(--dim)" fill="none" stroke-width="1.4"/>
    ${box(cx - 220, by, 400, bh, 'Development partition', `${COHORT.devAll.participants} participants · ${COHORT.devAll.pairs} pairs`, '', 'var(--blue)')}
    ${box(cx + 300, by, 440, bh, 'Test partition (sealed · evaluated post hoc)', `${COHORT.testAll.participants} participants · ${COHORT.testAll.pairs} pairs`, '', '#E89A6E')}</g>`;
  s += `<g data-s="3"><line x1="${cx - 220}" x2="${cx - 220}" y1="${by + bh}" y2="${py}" stroke="var(--blue)" stroke-width="1.4"/><line x1="${cx + 300}" x2="${cx + 300}" y1="${by + bh}" y2="${py}" stroke="#E89A6E" stroke-width="1.4"/>
    ${box(cx - 220, py, 420, bh + 16, 'PRIMARY · IBD development (CD + UC)', `56 participants · 286 pairs`, '', accent)}
    <text x="${cx - 220}" y="${py + bh + 46}" text-anchor="middle" style="font:15px var(--mono);fill:var(--mute)">34 CD · 22 UC</text>
    ${box(cx + 300, py, 420, bh + 16, 'IBD test (post hoc)', `13 participants · 55 pairs`, '', '#E89A6E')}
    <text x="${cx + 300}" y="${py + bh + 46}" text-anchor="middle" style="font:15px var(--mono);fill:var(--mute)">8 CD · 5 UC</text></g>`;
  return s + '</svg>';
}

// ---------- Participant grouping explainer ----------
export function groupingChart({ accent = 'var(--amber)' } = {}) {
  const people = 6, visits = 5; let a = '', b = '';
  for (let p = 0; p < people; p++) for (let v = 0; v < visits; v++) {
    const x = 40 + v * 34, y = 40 + p * 34; const hue = ['#AA82E8', '#70A4D5', '#D8C4FA', '#E8B66E', '#9d76e6', '#8fb8e0'][p];
    const testNaive = (p * 7 + v * 3) % 5 === 0; const testGrouped = p >= 5;
    a += `<rect x="${x - 11}" y="${y - 11}" width="22" height="22" rx="4" fill="${hue}" opacity="${testNaive ? 1 : 0.35}" stroke="${testNaive ? '#fff' : 'none'}" stroke-width="2"/>`;
    b += `<rect x="${x - 11 + 300}" y="${y - 11}" width="22" height="22" rx="4" fill="${hue}" opacity="${testGrouped ? 1 : 0.35}" stroke="${testGrouped ? '#fff' : 'none'}" stroke-width="2"/>`;
  }
  return `<svg class="chart grouping" viewBox="0 0 520 300" width="520" height="300">
    <text x="20" y="16" style="font:600 12px var(--mono);letter-spacing:.14em;fill:#E89A6E">VISIT-LEVEL SPLIT ✕</text>${a}
    <text x="320" y="16" style="font:600 12px var(--mono);letter-spacing:.14em;fill:var(--blue)">PARTICIPANT-GROUPED ✓</text>${b}
    <text x="20" y="270" style="font-size:14px;fill:var(--mute)">rows = people · outlined = held out</text>
    <text x="20" y="292" style="font-size:14px;fill:var(--mute)">Same person on both sides → optimistic error. <tspan fill="${accent}">Illustrative.</tspan></text></svg>`;
}

// ---------- C2: forest plot (Figure 3A, redrawn) ----------
export function c2Forest({ W = 1000, H = 600, left = 400, right = 110, top = 40, accent = 'var(--amber)' } = {}) {
  const x = sc(-0.14, 0.14, left, W - right); const rh = 48; const rows = C2.forest;
  const bottom = top + rows.length * rh + 10;
  return `<svg class="chart forest" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    ${[-0.1, -0.05, 0, 0.05, 0.1].map((t) => `<line class="grid" x1="${x(t)}" x2="${x(t)}" y1="${top - 10}" y2="${bottom}"/><text class="tick" x="${x(t)}" y="${bottom + 24}" text-anchor="middle">${t === 0 ? '0' : t.toFixed(2)}</text>`).join('')}
    <line x1="${x(0)}" x2="${x(0)}" y1="${top - 14}" y2="${bottom}" stroke="var(--pale)" stroke-dasharray="4 4" opacity=".6"/>
    ${rows.map((r, i) => { const y = top + i * rh + rh / 2; const col = r.kind === 'species' ? accent : 'var(--blue)';
      return `<g data-s="${i === 0 ? 2 : 1}"><text x="${left - 18}" y="${y + 5}" text-anchor="end" style="font-size:${i === 0 ? 17 : 14.5}px;fill:${i === 0 ? accent : 'var(--mute)'};${i === 0 ? 'font-style:italic' : ''}">${r.name}</text>
      <line x1="${x(r.lo)}" x2="${x(r.hi)}" y1="${y}" y2="${y}" stroke="${col}" stroke-width="${i === 0 ? 3 : 1.8}"/>
      <circle cx="${x(r.b)}" cy="${y}" r="${i === 0 ? 9 : 6}" fill="${r.pass ? col : 'var(--void)'}" stroke="${col}" stroke-width="2"/>
      <text x="${W - right + 14}" y="${y + 5}" style="font:14px var(--mono);fill:${r.pass ? accent : 'var(--dim)'}">${r.fdr.toFixed(3)}</text></g>`; }).join('')}
    <text class="tick" x="${W - right + 14}" y="${top - 16}" style="font-size:11px;letter-spacing:.1em">FDR</text>
    <text class="tick" x="${(left + W - right) / 2}" y="${bottom + 52}" text-anchor="middle" style="font-size:13px">Within-participant effect on log10(FC+1) per within-participant SD (95% CI) · filled = FDR &lt; 0.05</text>
    <text class="tick" x="${left - 18}" y="${bottom + 52}" text-anchor="end" style="font-size:11px;fill:var(--dim)">Redrawn from paper Fig. 3A; pathway positions read from figure</text>
  </svg>`;
}

// ---------- C2: leave-one-participant-out strip (Figure 3B, schematic redraw) ----------
export function lopoStrip({ W = 900, H = 230, accent = 'var(--amber)' } = {}) {
  // 56 drops ordered by estimate; 46 keep FDR<0.05, 10 fail (largest FDR 0.146; min |effect| 0.075). Shape follows Fig. 3B.
  const n = C2.hit.lopoDrops, fail = C2.hit.lopoFailFDR;
  const est = Array.from({ length: n }, (_, i) => { const t = i / (n - 1); return -0.0975 + 0.009 * Math.min(1, t * 6) + 0.0035 * t + (t > 0.76 ? (t - 0.76) * 0.04 : 0) + (t > 0.9 ? (t - 0.9) * 0.05 : 0); });
  est[n - 1] = -0.075;
  const x = sc(0, n - 1, 60, W - 30), y = sc(-0.1, -0.072, H - 50, 20);
  return `<svg class="chart lopo" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    <line x1="60" x2="${W - 30}" y1="${y(C2.hit.beta)}" y2="${y(C2.hit.beta)}" stroke="var(--pale)" stroke-dasharray="4 4" opacity=".5"/>
    <text x="${W - 30}" y="${y(C2.hit.beta) - 8}" text-anchor="end" style="font:12px var(--mono);fill:var(--mute)">full-sample β −0.086</text>
    ${est.map((e, i) => { const bad = i >= n - fail; return bad ? `<rect x="${x(i) - 5}" y="${y(e) - 5}" width="10" height="10" fill="#E89A6E"/>` : `<circle cx="${x(i)}" cy="${y(e)}" r="5" fill="var(--blue)"/>`; }).join('')}
    ${[-0.095, -0.085, -0.075].map((t) => `<text class="tick" x="50" y="${y(t) + 4}" text-anchor="end">${t.toFixed(3)}</text>`).join('')}
    <text x="60" y="${H - 14}" style="font:12px var(--mono);fill:var(--mute)">56 leave-one-participant-out drops, ordered · <tspan fill="var(--blue)">● FDR &lt; 0.05 (46)</tspan> · <tspan fill="#E89A6E">■ FDR ≥ 0.05 (10, max 0.146)</tspan> · schematic redraw of Fig. 3B</text>
  </svg>`;
}

// ---------- C3: coverage bars with nominal line ----------
export function coverageChart({ W = 900, H = 430, left = 270, accent = 'var(--amber)' } = {}) {
  const rows = [
    { k: 'Participant-weighted', v: C3.devIBD.pw, ci: C3.devIBD.ci, main: true },
    { k: 'Visit-level', v: C3.devIBD.visit },
    ...C3.strata.filter((s) => /Crohn|Ulcer|≥ 250/.test(s.k)).map((s) => ({ k: s.k, v: s.pw, ci: s.ci, sub: true })),
  ];
  const x = sc(0.6, 1.0, left, W - 90); const rh = 62;
  return `<svg class="chart cov" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    ${[0.6, 0.7, 0.8, 0.9, 1.0].map((t) => `<line class="grid" x1="${x(t)}" x2="${x(t)}" y1="20" y2="${30 + rows.length * rh}"/><text class="tick" x="${x(t)}" y="${54 + rows.length * rh}" text-anchor="middle">${Math.round(t * 100)}%</text>`).join('')}
    <line x1="${x(0.9)}" x2="${x(0.9)}" y1="6" y2="${30 + rows.length * rh}" stroke="${accent}" stroke-width="2" stroke-dasharray="6 5"/>
    <text x="${x(0.9)}" y="0" dy="2" text-anchor="middle" style="font:600 12px var(--mono);fill:${accent};letter-spacing:.1em">NOMINAL 90%</text>
    ${rows.map((r, i) => { const y = 40 + i * rh; return `<g data-s="${r.sub ? 3 : 1}">
      <text x="${left - 18}" y="${y + 18}" text-anchor="end" style="font-size:${r.main ? 18 : 16}px;fill:${r.sub ? 'var(--mute)' : 'var(--ink)'}">${r.k}</text>
      <rect x="${x(0.6)}" y="${y + 4}" width="${x(r.v) - x(0.6)}" height="22" rx="2" fill="${r.sub ? 'rgba(112,164,213,.55)' : 'var(--lav)'}" opacity="${r.main ? 0.95 : 0.7}"/>
      ${r.ci ? `<line x1="${x(r.ci[0])}" x2="${x(Math.min(r.ci[1], 1))}" y1="${y + 15}" y2="${y + 15}" stroke="var(--ink)" stroke-width="1.6"/><line x1="${x(r.ci[0])}" x2="${x(r.ci[0])}" y1="${y + 9}" y2="${y + 21}" stroke="var(--ink)" stroke-width="1.6"/><line x1="${x(Math.min(r.ci[1], 1))}" x2="${x(Math.min(r.ci[1], 1))}" y1="${y + 9}" y2="${y + 21}" stroke="var(--ink)" stroke-width="1.6"/>` : ''}
      <text x="${W - 80}" y="${y + 21}" style="font:600 17px var(--mono);fill:var(--ink)">${pct(r.v)}</text></g>`; }).join('')}
  </svg>`;
}

// ---------- C3: interval usefulness on the FC scale ----------
export function intervalChart({ W = 1000, H = 420, accent = 'var(--amber)', bars = true } = {}) {
  // log10(FC+1) axis from 0 to 3.4 (≈ 0 to 2,500 µg/g)
  const x = sc(0, 4, 70, W - 40); const L = (ug) => Math.log10(ug + 1);
  const centre = L(COHORT.medianIndexFC), half = C3.devIBD.widthLog / 2;
  const lo = centre - half, hi = centre + half; const ug = (l) => Math.round(10 ** l - 1);
  const n = 286, span = Math.round(C3.devIBD.spanBoth * n);
  // schematic: 286 bars of the median width; exactly `span` of them cross both cutoffs (count from Table 4)
  let barSvg = '';
  const fr = (v) => v - Math.floor(v);
  if (bars) for (let i = 0; i < n; i++) {
    const r1 = fr(Math.sin(i * 12.9898) * 43758.5453), r2 = fr(Math.sin(i * 78.233) * 12345.678);
    const w = C3.devIBD.widthLog, h = w / 2;
    const a = L(250) - h, b = L(50) + h; // centre range that spans both cutoffs
    const c = i < span ? a + 0.02 + r1 * (b - a - 0.04) : (r2 < 0.5 ? a - 0.03 - r1 * 0.5 : b + 0.03 + r1 * 0.3);
    const yy = 250 + ((i * 97) % n) * 0.5;
    barSvg += `<line x1="${x(c - h)}" x2="${x(c + h)}" y1="${yy}" y2="${yy}" stroke="${i < span ? 'rgba(170,130,232,.5)' : 'rgba(112,164,213,.7)'}" stroke-width=".6"/>`;
  }
  const tks = [0, 10, 50, 250, 1000, 5000];
  return `<svg class="chart intervals" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    ${tks.map((t) => `<text class="tick" x="${x(L(t))}" y="${H - 6}" text-anchor="middle">${t.toLocaleString()}</text>`).join('')}
    <text class="tick" x="${W - 40}" y="${H - 26}" text-anchor="end" style="font-size:12px">FC, µg/g (log scale)</text>
    ${[50, 250].map((c) => `<line x1="${x(L(c))}" x2="${x(L(c))}" y1="20" y2="${H - 40}" stroke="${accent}" stroke-width="1.6" stroke-dasharray="5 5"/><text x="${x(L(c))}" y="14" text-anchor="middle" style="font:600 13px var(--mono);fill:${accent}">${c} µg/g</text>`).join('')}
    <g data-s="2"><rect x="${x(lo)}" y="96" width="${x(hi) - x(lo)}" height="46" rx="23" fill="rgba(170,130,232,.22)" stroke="var(--lav)" stroke-width="2"/>
      <circle cx="${x(centre)}" cy="119" r="7" fill="var(--pale)"/>
      <text x="${x(lo)}" y="170" text-anchor="middle" style="font:14px var(--mono);fill:var(--mute)">${ug(lo)}</text><text x="${x(hi)}" y="170" text-anchor="middle" style="font:14px var(--mono);fill:var(--mute)">${ug(hi).toLocaleString()}</text>
      <text x="${x(centre)}" y="80" text-anchor="middle" style="font-size:15px;fill:var(--pale)">one interval of median width (1.864 log10 units), centred on the median index FC · illustrative</text></g>
    ${bars ? `<g data-s="3">${barSvg}<text x="70" y="${250 - 12}" style="font:13px var(--mono);fill:var(--mute)">286 development intervals · <tspan fill="var(--lav)">${span} span both cutoffs (72.4%)</tspan> · schematic layout, counts from Table 4</text></g>` : ''}
  </svg>`;
}

// ---------- C3: gate ----------
export function gateChart({ W = 640, H = 120, accent = 'var(--amber)' } = {}) {
  const x = sc(-0.3, 0.5, 30, W - 30);
  return `<svg class="chart gate" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    <line x1="${x(-0.3)}" x2="${x(0.5)}" y1="60" y2="60" stroke="var(--line)" stroke-width="8" stroke-linecap="round"/>
    <line x1="${x(0.2)}" x2="${x(0.5)}" y1="60" y2="60" stroke="rgba(112,164,213,.45)" stroke-width="8" stroke-linecap="round"/>
    <line x1="${x(0.2)}" x2="${x(0.2)}" y1="38" y2="82" stroke="var(--blue)" stroke-width="2"/><text x="${x(0.2)}" y="28" text-anchor="middle" style="font:13px var(--mono);fill:var(--blue)">gate ≥ 0.20</text>
    <circle cx="${x(C3.gate.spearman)}" cy="60" r="10" fill="${accent}"/><text x="${x(C3.gate.spearman)}" y="104" text-anchor="middle" style="font:600 14px var(--mono);fill:${accent}">Spearman −0.0895</text>
    <text x="${x(0)}" y="104" dx="70" style="font:12px var(--mono);fill:var(--dim)"></text>
  </svg>`;
}

// ---------- Problem: illustrative FC trajectory ----------
export function trajectoryChart({ W = 980, H = 420, accent = 'var(--amber)' } = {}) {
  const L = (u) => Math.log10(u + 1); const y = sc(0, 3, H - 50, 20);
  const pts = [[0, 60], [40, 140], [75, 310], [120, 180], [160, 90], [205, 150]]; // illustrative only
  const x = sc(0, 300, 80, W - 60);
  const path = pts.map((p, i) => `${i ? 'L' : 'M'}${x(p[0])},${y(L(p[1]))}`).join(' ');
  const last = pts[pts.length - 1];
  return `<svg class="chart traj" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
    ${[50, 250].map((c) => `<line x1="80" x2="${W - 60}" y1="${y(L(c))}" y2="${y(L(c))}" stroke="${accent}" stroke-dasharray="5 6" opacity=".7"/><text x="${W - 56}" y="${y(L(c)) + 5}" style="font:600 13px var(--mono);fill:${accent}">${c}</text>`).join('')}
    ${[10, 100, 1000].map((t) => `<text class="tick" x="70" y="${y(L(t)) + 4}" text-anchor="end">${t}</text>`).join('')}
    <text class="tick" x="70" y="12" text-anchor="end" style="font-size:11px">FC µg/g</text>
    <g data-s="0"><path d="${path}" fill="none" stroke="var(--lav)" stroke-width="2.4"/>${pts.map((p) => `<circle cx="${x(p[0])}" cy="${y(L(p[1]))}" r="6" fill="var(--lav)"/>`).join('')}
      <circle cx="${x(last[0])}" cy="${y(L(last[1]))}" r="11" fill="none" stroke="var(--pale)" stroke-width="2"/><text x="${x(last[0])}" y="${y(L(last[1])) + 36}" text-anchor="middle" style="font:600 14px var(--mono);fill:var(--pale)">TODAY</text></g>
    <g data-s="1"><line x1="${x(last[0])}" x2="${x(last[0] + 54)}" y1="${y(L(last[1]))}" y2="${y(L(last[1]))}" stroke="var(--pale)" stroke-dasharray="3 5"/>
      <text x="${x(last[0] + 54)}" y="${y(L(last[1])) + 10}" text-anchor="middle" style="font:600 38px var(--serif);fill:var(--amber)">?</text>
      <text x="${x(last[0] + 54)}" y="${y(L(last[1])) + 46}" text-anchor="middle" style="font:600 14px var(--mono);fill:var(--amber)">NEXT VISIT</text>
      <text x="${x(last[0] + 27)}" y="${y(L(last[1])) - 14}" text-anchor="middle" style="font:12px var(--mono);fill:var(--mute)">median 54 days</text></g>
    <text x="80" y="${H - 14}" style="font:12px var(--mono);fill:var(--dim)">Illustrative trajectory — not a real participant</text>
  </svg>`;
}

export { pct, f3, f4 };
