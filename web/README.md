# MICRO-TRACE 3D site

A scroll-driven WebGL presentation of the MICRO-TRACE v2 study (C1-C3: does stool metagenomics forecast next-visit
faecal calprotectin beyond today's calprotectin; within-participant markers; conformal intervals) with a live
simulator. It shows the development partition only: the 13 test participants appear as count-only stubs and no test
outcome, feature or pair is loaded (see `ADR-015` in `docs/project_notes/decisions.md`). Participants are
pseudonymised and only relative days are shown. The simulator is bound to the final model (LAD AR(1)+horizon) and
its U0 intervals. Research use only, not for clinical decisions.

## Build and preview

Node.js (a version supported by Vite 6) and npm are needed. From the repository root:

```bash
# 1. data and simulator bundle (needs the committed v2 reports; writes web/public/data/site_data.json)
cd micro_trace
uv sync --frozen --extra webapp
uv run --frozen python -m micro_trace.webapp.export
cd ../web

# 2. build and serve from the unified backend (recommended)
npm install
npm run build                    # production build into web/dist
cd ../micro_trace
uv run --frozen python -m uvicorn micro_trace.webapp.api:app --port 8000
# Open http://127.0.0.1:8000/ (frontend) and http://127.0.0.1:8000/docs (API docs)

# Optional frontend hot-reload dev mode (run API on 8000, then Vite on 5173):
cd ../web && npm run dev         # development server, http://localhost:5173 (proxies /api to port 8000)
```

Benchmark and judge the production build (`npm run build`, served from `http://127.0.0.1:8000/` or `npm run preview`), not `npm run dev`: dev mode is
unminified and React StrictMode double-renders.

## API (live simulator & frozen ML models)

The backend serves both `web/dist` and `/api/*` from `http://127.0.0.1:8000`:

- `GET /api/health` — backend status, loaded models, and frontend serving flag
- `GET /api/models`, `GET /api/models/{model_id}` — frozen `primary_ibd` model catalog (`Persistence`, `LAD_AR1`, `LAD_AR1_horizon`, `M1`, `M2`) and feature schemas
- `POST /api/predict`, `POST /api/predict/compare` — live inference with `U0` conformal intervals and Platt flare probabilities (`fc_ge_250`, `rise_0.30`)
- `GET /api/participants`, `GET /api/participants/{pid}`, `GET /api/slider-schema`, `POST /api/simulate` — cohort simulator endpoints (requires `export`)

Start the server from `micro_trace/`:

```bash
cd micro_trace
uv run --frozen python -m uvicorn micro_trace.webapp.api:app --port 8000
```

Without the API the site still runs: the simulator shows the stored out-of-fold baseline and disables its sliders.

Allowed browser origins are set with `MICRO_TRACE_CORS_ORIGINS`, a comma-separated list of explicit origins. When it
is unset or empty the API allows only `http://localhost:5173`, `http://127.0.0.1:5173`, `http://localhost:4173` and
`http://127.0.0.1:4173`; a wildcard (`*`) is rejected at start-up. Example for a deployed site:

```bash
MICRO_TRACE_CORS_ORIGINS=https://example.org uv run --frozen python -m uvicorn micro_trace.webapp.api:app --port 8000
```

(`https://example.org` is a placeholder: [[OWNER: set the real origin(s) before any public deployment]].) On Windows
PowerShell use `$env:MICRO_TRACE_CORS_ORIGINS = "https://example.org"` first. Slider inputs are validated against
finite bounds.

## 3D assets

`npm run assets -- --bp3d <folder of BodyParts3D FJ*.obj>` rebuilds `public/models/*.glb` from
`partof_BP3D_4.0_obj_99.zip` (elements FJ2565-FJ2628). The villi, crypts and bacteria are sculpted in the script.

## Where things live

- `src/content/story.js`: every sentence on the page
- `src/world/chapters.js`: the chapter ledger (camera endpoints, set, world channels per scroll section)
- `src/world/director.js`: resolves camera, fog veil and channels from the scroll conductor each frame
- `src/world/sets/*`: the 3D sets (GI anatomy and cohort threads, mucosa and C1 trajectory, microbes, C3 arena)
- `src/world/loop.js`: the single frame loop (GSAP ticker drives Lenis, the conductor, then the R3F render)
- `src/world/quality.js`: quality tiers and the frame-time governor
- `public/data/site_data.json`: static data for every scene, produced by `python -m micro_trace.webapp.export`

## Performance checks

`node .qa/bench.mjs http://127.0.0.1:4173/ 1920 1080 --dsf 1.25` wheel-scrolls the whole production build in headless
Chrome and reports frame-time percentiles and long tasks; `.qa/prof.mjs` CPU-profiles a scroll range. (`.qa/` is
git-ignored and not part of the repository.)

## Credits

Anatomy: BodyParts3D, (c) The Database Center for Life Science, licensed under CC Attribution-Share Alike 2.1 Japan.
Microbes, villi and crypts are sculpted procedurally from published morphology.
