# MICRO-TRACE 3D site

A scroll-driven WebGL presentation of MICRO-TRACE (C1–C4) with a live simulator. Development partition only; the
20% test set (18 participants / 74 pairs) is never loaded. See ADR-015 in `docs/project_notes/decisions.md`.

## Run

```powershell
# 1. data + simulator bundle (from the repo root)
$env:PYTHONPATH = "micro_trace\src"
micro_trace\.venv\Scripts\python.exe -m micro_trace.webapp.export

# 2. API (port 8000)
micro_trace\.venv\Scripts\python.exe -m uvicorn micro_trace.webapp.api:app --app-dir micro_trace/src --port 8000

# 3. site (port 5173, proxies /api)
cd web; npm install; npm run dev
```

Without the API the site still runs: the simulator shows the stored out-of-fold baseline and disables its sliders.

## 3D assets

`npm run assets -- --bp3d <folder of BodyParts3D FJ*.obj>` rebuilds `public/models/*.glb` from
`partof_BP3D_4.0_obj_99.zip` (elements FJ2565–FJ2628). The villi, crypts and bacteria are sculpted in the script.

## Where things live

- `src/content/story.js`: every sentence on the page, including the claims flagged for review ([C-1]..[C-6])
- `src/world/chapters.js`: the chapter ledger (camera endpoints, set, world channels per scroll section)
- `src/world/director.js`: resolves camera, fog veil and channels from the scroll conductor each frame
- `src/world/sets/*`: GI anatomy + cohort threads, mucosa + C1 trajectory and error pillars, microbes + metabolite
  streams + cross-omic attention links, C3 arena with U3 gates
- `src/world/loop.js`: the single frame loop (GSAP ticker drives Lenis, the conductor, then the R3F render)
- `src/world/quality.js`: quality tiers and the frame-time governor

## Performance checks

`node .qa/bench.mjs http://127.0.0.1:4173/ 1920 1080 --dsf 1.25` wheel-scrolls the whole production build in headless
Chrome and reports frame-time percentiles, long tasks and where they happened; `.qa/prof.mjs` CPU-profiles a scroll
range. (`.qa/` is git-ignored and uses the design-taste skill's CDP client.) Benchmark the production build
(`npm run build; npm run preview`), not `npm run dev`: dev mode is unminified and React StrictMode double-renders.

## Credits

Anatomy: BodyParts3D, (c) The Database Center for Life Science, licensed under CC Attribution-Share Alike 2.1 Japan.
Microbes, villi and crypts are sculpted procedurally from published morphology.
