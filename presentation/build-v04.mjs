// Builds the three paper-v0.4 decks into single, offline, self-contained HTML files.
//   cd presentation; node build-v04.mjs
import { readFileSync, writeFileSync, mkdirSync, copyFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { join, dirname } from 'node:path';
import { build } from 'esbuild';

const require = createRequire(import.meta.url);
const SRC = 'v04', OUT = 'v04/dist';
mkdirSync(OUT, { recursive: true });

const faces = [];
const font = (pkg, family, weights, styles = ['normal']) => {
  for (const w of weights) for (const st of styles) {
    const file = require.resolve(`${pkg}/files/${pkg.split('/')[1]}-latin-${w}-${st}.woff2`);
    faces.push(`@font-face{font-family:'${family}';font-style:${st};font-weight:${w};font-display:block;src:url(data:font/woff2;base64,${readFileSync(file).toString('base64')}) format('woff2')}`);
  }
};
font('@fontsource/space-grotesk', 'Space Grotesk', [300, 400, 500, 600]);
font('@fontsource/jetbrains-mono', 'JetBrains Mono', [400, 500]);
font('@fontsource/instrument-serif', 'Instrument Serif', [400], ['normal', 'italic']);
const FONT_CSS = faces.join('');

const decks = [
  ['A.html', 'MICRO_TRACE_A_Microscopic_Odyssey.html'],
  ['B.html', 'MICRO_TRACE_B_Scientific_Investigation.html'],
  ['C.html', 'MICRO_TRACE_C_Living_Data_Story.html'],
];
const only = process.argv[2];
for (const [src, out] of decks) {
  if (only && !src.startsWith(only)) continue;
  let html = readFileSync(join(SRC, src), 'utf8');
  html = html.replace(/<link rel="stylesheet" href="([^"]+)">/g, (_, p) => `<style>${readFileSync(join(SRC, p), 'utf8')}</style>`);
  const m = html.match(/<script type="module" src="([^"]+)"><\/script>/);
  if (!m) throw new Error(`${src}: module script not found`);
  const res = await build({
    entryPoints: [join(SRC, m[1])], bundle: true, minify: true, format: 'esm', target: 'es2020', write: false, legalComments: 'none',
    nodePaths: [join(process.cwd(), 'node_modules')],
  });
  const js = res.outputFiles[0].text.replace(/<\/script/gi, '<\\/script');
  html = html.replace(m[0], () => `<script type="module">${js}</script>`);
  html = html.replace('<head>', () => `<head>\n<style>${FONT_CSS}</style>`);
  if (/(src|href)="https?:\/\//.test(html)) throw new Error(`${src}: external URL left in page`);
  writeFileSync(join(OUT, out), html);
  console.log(`${out}  ${(html.length / 1048576).toFixed(2)} MB`);
}
if (!only) {
  let idx = readFileSync(join(SRC, 'index.html'), 'utf8');
  idx = idx.replace('<head>', () => `<head>\n<style>${FONT_CSS}</style>`);
  writeFileSync(join(OUT, 'index.html'), idx);
  console.log('index.html');
}
