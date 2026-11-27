// Packs a deck into one self-contained HTML file that runs with no internet:
// Three.js + add-ons bundled by esbuild, fonts embedded.
//   cd presentation; npm install; npm run build            -> micro-trace-fusi-offline.html   (fusi-story.html)
//   node build-offline.mjs <input.html> <output.html>
import { readFileSync, writeFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { build } from 'esbuild';

const require = createRequire(import.meta.url);
const [input = 'fusi-story.html', output = 'micro-trace-fusi-offline.html'] = process.argv.slice(2);
let html = readFileSync(input, 'utf8');

// 1. module script -> bundled ESM (importmap no longer needed)
const mod = html.match(/<script type="module">([\s\S]*?)<\/script>/);
if (!mod) throw new Error('module script not found');
const res = await build({
  stdin: { contents: mod[1], resolveDir: process.cwd(), loader: 'js' },
  bundle: true, minify: true, format: 'esm', target: 'es2020', write: false, legalComments: 'none',
});
const js = res.outputFiles[0].text.replace(/<\/script/gi, '<\\/script');
html = html.replace(/<script type="importmap">[\s\S]*?<\/script>\s*/, '');
html = html.replace(mod[0], () => `<script type="module">${js}</script>`);

// 2. fonts embedded as woff2 data URIs (latin subset)
const faces = [];
const font = (pkg, family, weights, styles = ['normal']) => {
  for (const w of weights) for (const st of styles) {
    const file = require.resolve(`${pkg}/files/${pkg.split('/')[1]}-latin-${w}-${st}.woff2`);
    const b64 = readFileSync(file).toString('base64');
    faces.push(`@font-face{font-family:'${family}';font-style:${st};font-weight:${w};font-display:block;src:url(data:font/woff2;base64,${b64}) format('woff2')}`);
  }
};
font('@fontsource/space-grotesk', 'Space Grotesk', [300, 400, 500, 600, 700]);
font('@fontsource/jetbrains-mono', 'JetBrains Mono', [400, 500]);
if (html.includes('Instrument+Serif')) font('@fontsource/instrument-serif', 'Instrument Serif', [400], ['normal', 'italic']);
html = html.replace(/<link rel="preconnect"[^>]*>\s*/g, '').replace(/<link href="https:\/\/fonts\.googleapis[^>]*>\s*/, '');
html = html.replace('<style>', () => `<style>${faces.join('')}\n`);

if (/https?:\/\/(cdn|fonts)/.test(html.replace(/<script type="module">[\s\S]*?<\/script>/, ''))) throw new Error('external URL left in page');
writeFileSync(output, html);
console.log(`${output}  ${(html.length / 1048576).toFixed(1)} MB`);
