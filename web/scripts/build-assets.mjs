/* MICRO-TRACE 3D asset pipeline.
 *
 *   node scripts/build-assets.mjs [--bp3d <dir with FJ*.obj>]
 *
 * Writes binary glTF (meshopt-compressed, smooth normals, UVs, PBR materials) to public/models/:
 *   human_gi_tract.glb       BodyParts3D anatomy (CC BY-SA 2.1 JP), large + small intestine by segment
 *   mucosal_crypt_villi.glb  sculpted mucosa: ileal villi field -> colonic crypt plain (instanced villi)
 *   microbiome_species.glb   ten morphologically distinct bacteria (rods, fusiform chains, cocci, flagella)
 * and public/models/gi_paths.json (colon / terminal-ileum centrelines for the cohort threads).
 */
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import * as THREE from "three";
import { mergeVertices, mergeGeometries } from "three/examples/jsm/utils/BufferGeometryUtils.js";
import { Document, NodeIO } from "@gltf-transform/core";
import { EXTMeshGPUInstancing, EXTMeshoptCompression, KHRMaterialsClearcoat, KHRMaterialsSheen, KHRMeshQuantization } from "@gltf-transform/extensions";
import { prune, dedup, reorder, quantize } from "@gltf-transform/functions";
import { MeshoptEncoder, MeshoptSimplifier } from "meshoptimizer";

const here = path.dirname(fileURLToPath(import.meta.url));
const outDir = path.resolve(here, "../public/models");
fs.mkdirSync(outDir, { recursive: true });
const arg = (k, d) => { const i = process.argv.indexOf(k); return i > 0 ? process.argv[i + 1] : d; };
const BP3D_DIR = arg("--bp3d", process.env.BP3D_DIR);

/* ---------------- deterministic noise ---------------- */
function mulberry32(a) { return () => { a |= 0; a = (a + 0x6d2b79f5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
const rand = mulberry32(20261119);
const perm = new Uint8Array(512);
{ const p = [...Array(256).keys()]; for (let i = 255; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); [p[i], p[j]] = [p[j], p[i]]; } for (let i = 0; i < 512; i++) perm[i] = p[i & 255]; }
const grad3 = [[1,1,0],[-1,1,0],[1,-1,0],[-1,-1,0],[1,0,1],[-1,0,1],[1,0,-1],[-1,0,-1],[0,1,1],[0,-1,1],[0,1,-1],[0,-1,-1]];
function noise3(x, y, z) { // simplex 3D, range ~[-1,1]
  const F3 = 1 / 3, G3 = 1 / 6; const s = (x + y + z) * F3; const i = Math.floor(x + s), j = Math.floor(y + s), k = Math.floor(z + s);
  const t = (i + j + k) * G3; const x0 = x - (i - t), y0 = y - (j - t), z0 = z - (k - t);
  let i1, j1, k1, i2, j2, k2;
  if (x0 >= y0) { if (y0 >= z0) [i1,j1,k1,i2,j2,k2] = [1,0,0,1,1,0]; else if (x0 >= z0) [i1,j1,k1,i2,j2,k2] = [1,0,0,1,0,1]; else [i1,j1,k1,i2,j2,k2] = [0,0,1,1,0,1]; }
  else { if (y0 < z0) [i1,j1,k1,i2,j2,k2] = [0,0,1,0,1,1]; else if (x0 < z0) [i1,j1,k1,i2,j2,k2] = [0,1,0,0,1,1]; else [i1,j1,k1,i2,j2,k2] = [0,1,0,1,1,0]; }
  const pts = [[x0, y0, z0, 0, 0, 0], [x0 - i1 + G3, y0 - j1 + G3, z0 - k1 + G3, i1, j1, k1], [x0 - i2 + 2 * G3, y0 - j2 + 2 * G3, z0 - k2 + 2 * G3, i2, j2, k2], [x0 - 1 + 0.5, y0 - 1 + 0.5, z0 - 1 + 0.5, 1, 1, 1]];
  let n = 0; const ii = i & 255, jj = j & 255, kk = k & 255;
  for (const [px, py, pz, a, b, c] of pts) { let tt = 0.6 - px * px - py * py - pz * pz; if (tt < 0) continue; const g = grad3[perm[ii + a + perm[jj + b + perm[kk + c]]] % 12]; tt *= tt; n += tt * tt * (g[0] * px + g[1] * py + g[2] * pz); }
  return 32 * n;
}
const fbm = (x, y, z, o = 4) => { let a = 0.5, f = 1, s = 0; for (let i = 0; i < o; i++) { s += a * noise3(x * f, y * f, z * f); a *= 0.5; f *= 2.03; } return s; };

/* ---------------- glTF writer ---------------- */
function newDoc() {
  const doc = new Document();
  doc.createBuffer();
  return doc;
}
function addMaterial(doc, name, o) {
  const m = doc.createMaterial(name).setBaseColorFactor([...o.color, o.alpha ?? 1]).setRoughnessFactor(o.roughness ?? 0.5).setMetallicFactor(0);
  if (o.alpha !== undefined && o.alpha < 1) m.setAlphaMode("BLEND");
  if (o.doubleSided) m.setDoubleSided(true);
  if (o.clearcoat) { const ext = doc.createExtension(KHRMaterialsClearcoat); m.setExtension("KHR_materials_clearcoat", ext.createClearcoat().setClearcoatFactor(o.clearcoat).setClearcoatRoughnessFactor(o.clearcoatRoughness ?? 0.15)); }
  if (o.sheen) { const ext = doc.createExtension(KHRMaterialsSheen); m.setExtension("KHR_materials_sheen", ext.createSheen().setSheenColorFactor(o.sheen).setSheenRoughnessFactor(0.6)); }
  return m;
}
function addMesh(doc, name, geom, material) {
  const buf = doc.getRoot().listBuffers()[0];
  const g = geom.index ? geom : mergeVertices(geom);
  if (!g.attributes.uv) throw new Error(`${name}: missing uv`);
  const prim = doc.createPrimitive()
    .setAttribute("POSITION", doc.createAccessor().setType("VEC3").setArray(new Float32Array(g.attributes.position.array)).setBuffer(buf))
    .setAttribute("NORMAL", doc.createAccessor().setType("VEC3").setArray(new Float32Array(g.attributes.normal.array)).setBuffer(buf))
    .setAttribute("TEXCOORD_0", doc.createAccessor().setType("VEC2").setArray(new Float32Array(g.attributes.uv.array)).setBuffer(buf))
    .setIndices(doc.createAccessor().setType("SCALAR").setArray(new Uint32Array(g.index.array)).setBuffer(buf))
    .setMaterial(material);
  return doc.createMesh(name).addPrimitive(prim);
}
async function writeDoc(doc, file, extraNodes = []) {
  const scene = doc.createScene("Scene");
  for (const n of doc.getRoot().listNodes()) if (!n.getParentNode() && !extraNodes.includes(n)) scene.addChild(n);
  await MeshoptEncoder.ready;
  // quantize normals/uvs only: float positions keep node transforms identity, so geometry can be reused
  // (InstancedMesh, custom materials, object-space shaders) without carrying a dequantization matrix
  // (meshopt() would quantize positions too, so the steps are composed explicitly)
  await doc.transform(dedup(), prune(), reorder({ encoder: MeshoptEncoder, target: "size" }), quantize({ pattern: /^(NORMAL|TEXCOORD_\d+)$/ }));
  doc.createExtension(EXTMeshoptCompression).setRequired(true).setEncoderOptions({ method: EXTMeshoptCompression.EncoderMethod.QUANTIZE });
  const io = new NodeIO().registerExtensions([EXTMeshoptCompression, KHRMeshQuantization, KHRMaterialsClearcoat, KHRMaterialsSheen, EXTMeshGPUInstancing]).registerDependencies({ "meshopt.encoder": MeshoptEncoder });
  await io.write(path.join(outDir, file), doc);
  const tris = doc.getRoot().listMeshes().reduce((s, m) => s + m.listPrimitives().reduce((a, p) => a + p.getIndices().getCount() / 3, 0), 0);
  console.log(`${file}: ${(fs.statSync(path.join(outDir, file)).size / 1024).toFixed(0)} KB, ${tris.toLocaleString()} unique triangles`);
}
const tri = (g) => (g.index ? g.index.count : g.attributes.position.count) / 3;

/* simplify with meshoptimizer while keeping silhouette, then recompute smooth normals */
async function simplify(geom, ratio, error = 0.004) {
  await MeshoptSimplifier.ready;
  const g = mergeVertices(geom.deleteAttribute ? geom : geom, 1e-4);
  const idx = new Uint32Array(g.index.array);
  const pos = new Float32Array(g.attributes.position.array);
  const target = Math.floor((idx.length * ratio) / 3) * 3;
  const [out] = MeshoptSimplifier.simplify(idx, pos, 3, target, error, ["LockBorder"]);
  const s = new THREE.BufferGeometry();
  s.setAttribute("position", new THREE.BufferAttribute(pos, 3));
  s.setIndex(new THREE.BufferAttribute(out, 1));
  return s;
}
/* weld on position only (parametric uv seams would split normals), smooth normals, then triplanar uv */
function finishSmooth(g, uvScale = 2) {
  for (const k of Object.keys(g.attributes)) if (k !== "position") g.deleteAttribute(k);
  const m = mergeVertices(g, 1e-4); m.computeVertexNormals();
  return triplanarUV(m, uvScale);
}

/* box/triplanar-style UVs: project on the plane facing each vertex normal's dominant axis */
function triplanarUV(g, scale = 1) {
  const p = g.attributes.position, n = g.attributes.normal, uv = new Float32Array(p.count * 2);
  for (let i = 0; i < p.count; i++) {
    const ax = Math.abs(n.getX(i)), ay = Math.abs(n.getY(i)), az = Math.abs(n.getZ(i));
    let u, v; if (ax >= ay && ax >= az) { u = p.getZ(i); v = p.getY(i); } else if (ay >= az) { u = p.getX(i); v = p.getZ(i); } else { u = p.getX(i); v = p.getY(i); }
    uv[i * 2] = u * scale; uv[i * 2 + 1] = v * scale;
  }
  g.setAttribute("uv", new THREE.BufferAttribute(uv, 2));
  return g;
}

/* =====================================================================
 * 1. human_gi_tract.glb  (BodyParts3D)
 * ===================================================================== */
function parseObj(file) {
  const v = [], f = [];
  for (const line of fs.readFileSync(file, "utf8").split(/\r?\n/)) {
    if (line.startsWith("v ")) { const [, x, y, z] = line.trim().split(/\s+/).map(Number); v.push(x, z, -y); } // Z-up mm -> Y-up, front = +z
    else if (line.startsWith("f ")) {
      const ids = line.trim().split(/\s+/).slice(1).map((t) => parseInt(t.split("/")[0], 10) - 1);
      for (let k = 1; k < ids.length - 1; k++) f.push(ids[0], ids[k], ids[k + 1]);
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.Float32BufferAttribute(v, 3));
  g.setIndex(f);
  return g;
}

const GI_GROUPS = [
  // name, element ids, anatomical role
  ["colon_cecum", [2599], "large"],
  ["colon_appendix", [2565], "large"],
  ["colon_ascending", [2566], "large"],
  ["colon_transverse", [2572], "large"],
  ["colon_descending", [2567], "large"],          // BodyParts3D's descending colon element runs through the sigmoid
  ["colon_taeniae", [2568, 2569, 2570], "large"], // taenia libera / mesocolica / omentalis: longitudinal muscle bands
  ["colon_rectum", [2571], "large"],
  ["small_duodenum", [2573], "small"],
  ["small_jejunum", [...Array(23).keys()].map((i) => 2606 + i), "small"],
  ["small_ileum_proximal", [2574, 2575, 2585, 2596, 2600, 2601, 2602, 2603, 2604, 2605], "small"],
  ["small_ileum_middle", [2576, 2577, 2578, 2579, 2580, 2581, 2582, 2583, 2584, 2586], "small"],
  ["small_ileum_terminal", [2587, 2588, 2589, 2590, 2591, 2592, 2593, 2594, 2595, 2597, 2598], "small"],
];

function principalSlabs(geom, n) { // centreline estimate: centroids of slabs along the principal axis
  const p = geom.attributes.position; const c = new THREE.Vector3(); for (let i = 0; i < p.count; i++) c.add(new THREE.Vector3().fromBufferAttribute(p, i)); c.divideScalar(p.count);
  const cov = [[0,0,0],[0,0,0],[0,0,0]]; const t = new THREE.Vector3();
  for (let i = 0; i < p.count; i++) { t.fromBufferAttribute(p, i).sub(c); const a = [t.x, t.y, t.z]; for (let r = 0; r < 3; r++) for (let s = 0; s < 3; s++) cov[r][s] += a[r] * a[s]; }
  let ax = new THREE.Vector3(1, 1, 1).normalize(); // power iteration
  for (let it = 0; it < 40; it++) { ax = new THREE.Vector3(cov[0][0]*ax.x+cov[0][1]*ax.y+cov[0][2]*ax.z, cov[1][0]*ax.x+cov[1][1]*ax.y+cov[1][2]*ax.z, cov[2][0]*ax.x+cov[2][1]*ax.y+cov[2][2]*ax.z).normalize(); }
  let lo = Infinity, hi = -Infinity; const proj = new Float32Array(p.count);
  for (let i = 0; i < p.count; i++) { proj[i] = t.fromBufferAttribute(p, i).sub(c).dot(ax); lo = Math.min(lo, proj[i]); hi = Math.max(hi, proj[i]); }
  const sums = Array.from({ length: n }, () => [new THREE.Vector3(), 0]);
  for (let i = 0; i < p.count; i++) { const b = Math.min(n - 1, Math.floor(((proj[i] - lo) / (hi - lo)) * n)); sums[b][0].add(t.fromBufferAttribute(p, i)); sums[b][1]++; }
  return sums.filter((s) => s[1] > 0).map((s) => s[0].divideScalar(s[1]));
}

async function buildGI() {
  if (!BP3D_DIR || !fs.existsSync(BP3D_DIR)) { console.warn("skip human_gi_tract.glb: pass --bp3d <dir with FJ*.obj>"); return; }
  const parts = GI_GROUPS.map(([name, ids, role]) => {
    const geoms = ids.map((id) => parseObj(path.join(BP3D_DIR, `FJ${id}.obj`)));
    return { name, role, geom: geoms.length > 1 ? mergeGeometries(geoms) : geoms[0] };
  });
  // centre + scale (mm -> units, whole lower GI ~ 4.2 units tall)
  const box = new THREE.Box3(); parts.forEach((p) => { p.geom.computeBoundingBox(); box.union(p.geom.boundingBox); });
  const centre = box.getCenter(new THREE.Vector3()); const scale = 4.2 / (box.max.y - box.min.y);
  const doc = newDoc();
  const serosa = addMaterial(doc, "serosa_large", { color: [0.80, 0.42, 0.45], roughness: 0.42, clearcoat: 0.55, clearcoatRoughness: 0.22, sheen: [0.9, 0.55, 0.6] });
  const small = addMaterial(doc, "serosa_small", { color: [0.86, 0.55, 0.52], roughness: 0.45, clearcoat: 0.5, clearcoatRoughness: 0.25, sheen: [0.95, 0.65, 0.62] });
  const paths = {};
  for (const p of parts) {
    p.geom.translate(-centre.x, -centre.y, -centre.z); p.geom.scale(scale, scale, scale);
    let g = mergeVertices(p.geom, 1e-4);
    // some BodyParts3D elements are wound inside-out: a negative signed volume means flip every triangle
    { const pa = g.attributes.position, ix = g.index.array; let vol = 0; const a = new THREE.Vector3(), b = new THREE.Vector3(), c = new THREE.Vector3();
      for (let k = 0; k < ix.length; k += 3) { a.fromBufferAttribute(pa, ix[k]); b.fromBufferAttribute(pa, ix[k + 1]); c.fromBufferAttribute(pa, ix[k + 2]); vol += a.dot(b.cross(c)) / 6; }
      if (vol < 0) { for (let k = 0; k < ix.length; k += 3) { const t = ix[k + 1]; ix[k + 1] = ix[k + 2]; ix[k + 2] = t; } g.index.needsUpdate = true; }
      console.log(`  ${p.name}: signed volume ${vol.toFixed(4)}${vol < 0 ? " -> flipped" : ""}`); }
    if (tri(g) > 60000) g = await simplify(g, 60000 / tri(g), 0.002);
    g = finishSmooth(g, 1.6);
    const mesh = addMesh(doc, p.name, g, p.role === "large" ? serosa : small);
    doc.createNode(p.name).setMesh(mesh).setExtras({ role: p.role });
    if ((p.role === "large" && p.name !== "colon_taeniae") || p.name === "small_ileum_terminal") paths[p.name] = principalSlabs(g, p.name === "colon_transverse" ? 14 : 8).map((v) => v.toArray().map((x) => +x.toFixed(4)));
  }
  await writeDoc(doc, "human_gi_tract.glb");
  // chain colon segments in transit order, orienting each so it starts near the previous end
  const order = ["small_ileum_terminal", "colon_cecum", "colon_ascending", "colon_transverse", "colon_descending", "colon_rectum"];
  const chain = [];
  for (const k of order) {
    let pts = paths[k].map((a) => new THREE.Vector3(...a));
    if (chain.length) { const last = chain[chain.length - 1]; if (pts[pts.length - 1].distanceTo(last) < pts[0].distanceTo(last)) pts.reverse(); }
    else if (pts[0].y < pts[pts.length - 1].y) pts.reverse();
    chain.push(...pts);
  }
  fs.writeFileSync(path.join(outDir, "gi_paths.json"), JSON.stringify({
    transit: chain.map((v) => v.toArray().map((x) => +x.toFixed(4))), segments: paths,
    credit: "BodyParts3D, (c) The Database Center for Life Science licensed under CC Attribution-Share Alike 2.1 Japan",
  }));
}

/* =====================================================================
 * 2. mucosal_crypt_villi.glb
 *    x < 0: ileal mucosa (villi on a fold), x > 0: colonic crypt plain; transition band around x = 0.
 * ===================================================================== */
const MUCOSA = { w: 16, d: 10, res: 224 };   // ~62k triangles: the pits read at this density, the GPU pays half
const cryptField = (x, z) => { // hexagonal crypt openings, depth 0..1
  const s = 0.42; const qx = x / s, qz = z / (s * 0.866);
  const row = Math.round(qz); const col = Math.round(qx - (row & 1) * 0.5);
  let best = 9;
  for (let dr = -1; dr <= 1; dr++) for (let dc = -1; dc <= 1; dc++) {
    const r = row + dr, c = col + dc; const jx = noise3(r * 1.7, c * 1.3, 3.1) * 0.12, jz = noise3(r * 2.1, c * 0.7, 7.7) * 0.12;
    const cx = (c + (r & 1) * 0.5) * s + jx, cz = r * s * 0.866 + jz; best = Math.min(best, Math.hypot(x - cx, z - cz));
  }
  return best;
};
function mucosaHeight(x, z) {
  const colonW = THREE.MathUtils.smoothstep(x, -1.5, 1.5);
  const fold = Math.sin(z * 0.55 + fbm(x * 0.08, 0, z * 0.08) * 2.0) * 0.55 * (1 - colonW) + Math.sin(x * 0.45 + z * 0.12) * 0.35 * colonW; // plicae vs haustra
  const undulate = fbm(x * 0.22, 1.3, z * 0.22, 3) * 0.45;
  const d = cryptField(x, z); const pit = (1 - THREE.MathUtils.smoothstep(d, 0.05, 0.16)) * 0.22; const rim = Math.exp(-((d - 0.17) ** 2) / 0.002) * 0.03;
  const cobble = fbm(x * 9, 2.7, z * 9, 2) * 0.012;
  return fold + undulate + (rim - pit) * (0.35 + 0.65 * colonW) + cobble;
}
function buildVillus() { // leaf/finger villus with enterocyte cobblestone and a rounded tip
  const radial = 10, rings = 12, h = 1.0, pts = [];   // 240 triangles per villus, instanced
  const g = new THREE.BufferGeometry(); const pos = [], uv = [], idx = [];
  for (let r = 0; r <= rings; r++) {
    const t = r / rings; const y = t * h;
    const prof = 0.072 * Math.sqrt(Math.max(0, Math.sin(Math.min(1, t * 1.02) * Math.PI * 0.5 + 0.04))) * (t > 0.88 ? Math.sqrt(Math.max(0, 1 - ((t - 0.88) / 0.12) ** 2)) : 1) + 0.012 * (1 - t);
    for (let s = 0; s <= radial; s++) {
      const a = (s / radial) * Math.PI * 2; let rx = Math.cos(a) * prof * 1.35, rz = Math.sin(a) * prof * 0.8; // leaf-flattened
      const bump = 1 + noise3(Math.cos(a) * 3, y * 9, Math.sin(a) * 3) * 0.08;
      pos.push(rx * bump, t >= 1 ? h + 0.01 : y, rz * bump); uv.push(s / radial, t);
    }
  }
  for (let r = 0; r < rings; r++) for (let s = 0; s < radial; s++) { const a = r * (radial + 1) + s, b = a + radial + 1; idx.push(a, b, a + 1, b, b + 1, a + 1); }
  g.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3)); g.setIndex(idx);
  return finishSmooth(g, 3);
}
async function buildMucosa() {
  const { w, d, res } = MUCOSA;
  const plane = new THREE.PlaneGeometry(w, d, res, Math.round((res * d) / w)); plane.rotateX(-Math.PI / 2);
  const p = plane.attributes.position;
  for (let i = 0; i < p.count; i++) p.setY(i, mucosaHeight(p.getX(i), p.getZ(i)));
  plane.computeVertexNormals();
  const doc = newDoc();
  const epi = addMaterial(doc, "epithelium", { color: [0.6, 0.14, 0.21], roughness: 0.42 });
  const villiMat = addMaterial(doc, "villus", { color: [0.68, 0.19, 0.27], roughness: 0.44 });
  doc.createNode("mucosa_floor").setMesh(addMesh(doc, "mucosa_floor", plane, epi)).setExtras({ width: w, depth: d });

  // villi: Poisson-ish jittered grid over the ileal half, density fading through the transition band
  const villus = buildVillus();
  const T = [], R = [], S = []; const step = 0.215;
  for (let x = -w / 2 + 0.2; x < 1.2; x += step) for (let z = -d / 2 + 0.2; z < d / 2 - 0.2; z += step) {
    const jx = x + (rand() - 0.5) * step * 0.8, jz = z + (rand() - 0.5) * step * 0.8;
    const keep = 1 - THREE.MathUtils.smoothstep(jx, -1.6, 1.0); if (rand() > keep) continue;
    const y = mucosaHeight(jx, jz) - 0.02;
    const e = 0.035, nx = (mucosaHeight(jx - e, jz) - mucosaHeight(jx + e, jz)) / (2 * e), nz = (mucosaHeight(jx, jz - e) - mucosaHeight(jx, jz + e)) / (2 * e);
    const up = new THREE.Vector3(nx, 1, nz).normalize().lerp(new THREE.Vector3(0, 1, 0), 0.55).normalize();
    const q = new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 1, 0), up).multiply(new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(0, 1, 0), rand() * Math.PI));
    const hS = (0.7 + rand() * 0.38) * (0.55 + 0.45 * keep);
    T.push(jx, y, jz); R.push(q.x, q.y, q.z, q.w); const wS = 0.85 + rand() * 0.3; S.push(wS, hS, wS);
  }
  const buf = doc.getRoot().listBuffers()[0];
  const inst = doc.createExtension(EXTMeshGPUInstancing).createInstancedMesh()
    .setAttribute("TRANSLATION", doc.createAccessor().setType("VEC3").setArray(new Float32Array(T)).setBuffer(buf))
    .setAttribute("ROTATION", doc.createAccessor().setType("VEC4").setArray(new Float32Array(R)).setBuffer(buf))
    .setAttribute("SCALE", doc.createAccessor().setType("VEC3").setArray(new Float32Array(S)).setBuffer(buf));
  doc.createNode("ileal_villi").setMesh(addMesh(doc, "villus", villus, villiMat)).setExtension("EXT_mesh_gpu_instancing", inst).setExtras({ count: T.length / 3 });
  console.log(`villi instances: ${T.length / 3} x ${tri(villus)} tris`);
  await writeDoc(doc, "mucosal_crypt_villi.glb");
}

/* =====================================================================
 * 3. microbiome_species.glb
 *    Each cell is one continuous surface swept along a (possibly curved) axis with a radius profile:
 *    rods are spherocylinders, fusiform cells taper, chains pinch at division septa.
 * ===================================================================== */
function sweptCell({ length, radius, curve = 0, taper = 0, cells = 1, septum = 0.6, wrinkle = 0.03, seed = 1, radial = 22, rings = 56, flatten = 1 }) {
  const pos = [], uv = [], idx = [];
  const half = length / 2;
  const axis = (t) => { const x = (t - 0.5) * length; const y = curve * (1 - (2 * t - 1) ** 2) * length * 0.25; return new THREE.Vector3(x, y, 0); };
  const tangent = (t) => axis(Math.min(1, t + 1e-3)).sub(axis(Math.max(0, t - 1e-3))).normalize();
  for (let r = 0; r <= rings; r++) {
    const t = r / rings; const c = axis(t); const T = tangent(t);
    const N = new THREE.Vector3(0, 0, 1).cross(T).normalize(); const B = T.clone().cross(N).normalize();
    // capsule caps
    const capLen = Math.min(0.5, radius / length); let cap = 1;
    if (t < capLen) cap = Math.sqrt(Math.max(0, 1 - ((capLen - t) / capLen) ** 2)); else if (t > 1 - capLen) cap = Math.sqrt(Math.max(0, 1 - ((t - (1 - capLen)) / capLen) ** 2));
    let rad = radius * cap * (1 - taper * (2 * t - 1) ** 2);
    if (cells > 1) { const ph = t * cells; const f = ph - Math.floor(ph); const pinch = Math.exp(-((Math.min(f, 1 - f)) ** 2) / 0.0025); if (t > 0.02 && t < 0.98) rad *= 1 - septum * pinch; }
    for (let s = 0; s <= radial; s++) {
      const a = (s / radial) * Math.PI * 2;
      const n = N.clone().multiplyScalar(Math.cos(a)).add(B.clone().multiplyScalar(Math.sin(a) * flatten));
      const wr = 1 + wrinkle * fbm(Math.cos(a) * 2 + seed, t * length * 3, Math.sin(a) * 2 - seed, 3);
      const pnt = c.clone().addScaledVector(n, rad * wr);
      if (r === 0) pnt.copy(axis(0)).addScaledVector(T, -0.0); if (r === rings) pnt.copy(axis(1));
      pos.push(pnt.x, pnt.y, pnt.z); uv.push(s / radial, t);
    }
  }
  for (let r = 0; r < rings; r++) for (let s = 0; s < radial; s++) { const a = r * (radial + 1) + s, b = a + radial + 1; idx.push(a, b, a + 1, b, b + 1, a + 1); }
  const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute("uv", new THREE.Float32BufferAttribute(uv, 2)); g.setIndex(idx);
  g.userData.axis = axis; g.userData.half = half; return g;
}
function flagellum(start, dir, { len = 3, amp = 0.12, wl = 0.7, r = 0.018, seed = 0 }) { // helical filament
  const pts = []; const d = dir.clone().normalize(); const n1 = new THREE.Vector3(0, 1, 0).cross(d); if (n1.lengthSq() < 1e-4) n1.set(1, 0, 0); n1.normalize(); const n2 = d.clone().cross(n1);
  for (let i = 0; i <= 48; i++) { const t = i / 48; const s = t * len; const env = Math.min(1, t * 4); const ph = (s / wl) * Math.PI * 2 + seed;
    pts.push(start.clone().addScaledVector(d, s).addScaledVector(n1, Math.cos(ph) * amp * env).addScaledVector(n2, Math.sin(ph) * amp * env).addScaledVector(new THREE.Vector3(0, -1, 0), t * t * len * 0.15)); }
  const g = new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 96, r, 6, false); g.deleteAttribute("normal"); return g;
}
function pilus(start, dir, len = 0.25, r = 0.006) { const g = new THREE.CylinderGeometry(r, r * 1.3, len, 5, 1, false); g.translate(0, len / 2, 0); g.applyQuaternion(new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 1, 0), dir.clone().normalize())); g.translate(start.x, start.y, start.z); g.deleteAttribute("normal"); return g; }
function surfacePoint(cellArgs, t, a) { // approximate point on a straight cell surface
  const x = (t - 0.5) * cellArgs.length; const y = (cellArgs.curve ?? 0) * (1 - (2 * t - 1) ** 2) * cellArgs.length * 0.25;
  return { p: new THREE.Vector3(x, y + Math.cos(a) * cellArgs.radius * 0.95, Math.sin(a) * cellArgs.radius * 0.95), n: new THREE.Vector3(0, Math.cos(a), Math.sin(a)) };
}
function cluster(cellGeoms) { return mergeGeometries(cellGeoms.map((g) => { if (g.attributes.normal) g.deleteAttribute("normal"); return g; })); }
function coccusChain(n, r, { pair = false, jitter = 0.08 } = {}) { // cocci joined by flattened division planes
  const gs = [];
  for (let i = 0; i < n; i++) {
    const s = sweptCell({ length: r * 2.15, radius: r, wrinkle: 0.025, seed: i * 3.1, radial: 22, rings: 26 });
    const x = (i - (n - 1) / 2) * r * 1.82; const y = Math.sin(i * 1.7) * r * (pair ? 0 : jitter * 4);
    s.rotateZ(Math.PI / 2 + (rand() - 0.5) * 0.3); s.rotateY((rand() - 0.5) * 0.4); s.translate(x, y, Math.cos(i * 2.3) * r * jitter * 3); gs.push(s);
  }
  return cluster(gs);
}

const SPECIES = [
  // id, display, guild, morphology, builder
  { id: "barnesiella_intestinihominis", name: "Barnesiella intestinihominis", guild: "protective", role: "CD future predictor (lower FC)",
    build: () => sweptCell({ length: 1.25, radius: 0.36, wrinkle: 0.035, seed: 2 }) }, // short Bacteroidetes coccobacillus
  { id: "fusicatenibacter_saccharivorans", name: "Fusicatenibacter saccharivorans", guild: "protective", role: "UC future predictor (lower FC)",
    build: () => sweptCell({ length: 4.2, radius: 0.32, taper: 0.45, cells: 3, septum: 0.55, curve: 0.18, seed: 5 }) }, // spindle cells in a chain
  { id: "faecalibacterium_prausnitzii", name: "Faecalibacterium prausnitzii", guild: "protective", role: "SCFA butyrate guild",
    build: () => sweptCell({ length: 2.6, radius: 0.3, curve: 0.55, cells: 2, septum: 0.35, seed: 7 }) },
  { id: "roseburia_intestinalis", name: "Roseburia intestinalis", guild: "protective", role: "SCFA butyrate guild",
    build: () => { const a = { length: 2.8, radius: 0.27, curve: 0.4 }; const c = sweptCell({ ...a, seed: 9 }); const fl = [];
      for (let k = 0; k < 5; k++) { const sp = surfacePoint(a, 0.62 + k * 0.06, Math.PI * (0.3 + k * 0.35)); fl.push(flagellum(sp.p, sp.n.clone().add(new THREE.Vector3(0.5, 0, 0)), { len: 2.4, seed: k, r: 0.016 })); }
      return cluster([c, ...fl]); } }, // subterminal flagella tuft
  { id: "blautia_obeum", name: "Blautia obeum", guild: "protective", role: "Pooled future-FC stable (5/5 folds)",
    build: () => sweptCell({ length: 1.5, radius: 0.42, flatten: 0.88, wrinkle: 0.03, seed: 11 }) }, // oval coccobacillus
  { id: "escherichia_coli", name: "Escherichia coli", guild: "pathobiont", role: "Pathobiont guild",
    build: () => { const a = { length: 2.2, radius: 0.36 }; const c = sweptCell({ ...a, seed: 13, wrinkle: 0.045 }); const ex = [];
      for (let k = 0; k < 7; k++) { const t = 0.12 + rand() * 0.76, ang = rand() * Math.PI * 2; const sp = surfacePoint(a, t, ang); ex.push(flagellum(sp.p, sp.n.clone().add(new THREE.Vector3(-0.8, 0, 0)), { len: 3.4, amp: 0.13, wl: 0.8, seed: k * 1.3, r: 0.015 })); }
      for (let k = 0; k < 40; k++) { const sp = surfacePoint(a, 0.15 + rand() * 0.7, rand() * Math.PI * 2); ex.push(pilus(sp.p, sp.n, 0.18 + rand() * 0.12)); }
      return cluster([c, ...ex]); } }, // peritrichous flagella + fimbriae
  { id: "ruminococcus_gnavus", name: "Ruminococcus gnavus", guild: "pathobiont", role: "Pathobiont guild (mucin forager)",
    build: () => coccusChain(5, 0.34) },
  { id: "veillonella_dispar", name: "Veillonella dispar", guild: "pathobiont", role: "Current-FC hit (higher FC)",
    build: () => { const a = coccusChain(2, 0.22, { pair: true }); const b = coccusChain(2, 0.22, { pair: true }); b.rotateZ(1.2); b.translate(0.15, 0.42, 0.1); const c = coccusChain(2, 0.22, { pair: true }); c.rotateY(1.4); c.translate(-0.3, -0.3, 0.25); return cluster([a, b, c]); } },
  { id: "dialister_invisus", name: "Dialister invisus", guild: "pathobiont", role: "CD future predictor (higher FC)",
    build: () => { const a = sweptCell({ length: 0.8, radius: 0.26, seed: 17, radial: 22, rings: 30 }); const b = sweptCell({ length: 0.8, radius: 0.26, seed: 19, radial: 22, rings: 30 }); b.translate(0.72, 0.02, 0); return cluster([a, b]); } },
  { id: "bacteroides_fragilis", name: "Bacteroides fragilis", guild: "pathobiont", role: "CD current-FC hit (higher FC)",
    build: () => sweptCell({ length: 1.9, radius: 0.4, wrinkle: 0.06, seed: 23, flatten: 0.92 }) }, // capsulated rod
];

async function buildBacteria() {
  const doc = newDoc();
  const mats = {
    protective: addMaterial(doc, "protective_envelope", { color: [0.94, 0.86, 0.84], roughness: 0.3 }),
    pathobiont: addMaterial(doc, "pathobiont_envelope", { color: [0.62, 0.12, 0.33], roughness: 0.22 }),
  };
  const manifest = [];
  for (const sp of SPECIES) {
    let g = sp.build();
    g = finishSmooth(g, 2);
    g.computeBoundingBox(); const c = g.boundingBox.getCenter(new THREE.Vector3()); g.translate(-c.x, -c.y, -c.z);
    const mesh = addMesh(doc, sp.id, g, mats[sp.guild]);
    doc.createNode(sp.id).setMesh(mesh).setExtras({ name: sp.name, guild: sp.guild, role: sp.role });
    manifest.push({ id: sp.id, name: sp.name, guild: sp.guild, role: sp.role, triangles: tri(g) });
  }
  await writeDoc(doc, "microbiome_species.glb");
  fs.writeFileSync(path.join(outDir, "microbiome_species.json"), JSON.stringify(manifest, null, 2));
}

await buildGI();
await buildMucosa();
await buildBacteria();
