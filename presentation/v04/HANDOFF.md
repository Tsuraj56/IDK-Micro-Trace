# MICRO-TRACE presentations — handoff for a new AI session

Last updated: 2026-11-27. Written at the end of the session that built the three paper-v0.4 decks.
Read this whole file before changing anything. Also read the repo's `CLAUDE.md` (project rules and memory system).

> **This work is continuing on a different machine.** Every path below is **relative to the project root** (the folder that contains `CLAUDE.md` and `presentation/`). Absolute `C:\Users\punna\...` paths refer to the original laptop and won't exist on the new one.

## 0. Setting up on the new machine

The project arrives in one of two ways:
- **Handoff bundle zip** `MICRO-TRACE_handoff_bundle.zip`. Extract it anywhere; the extracted folder is the project root. It contains the paper and the presentation source, so no other files are needed.
- **Git** (only if the user has pushed): `git clone https://github.com/Tsuraj56/IDK-Micro-Trace.git` and `git checkout feat/one-take-presentation`. As of 2026-11-27 this branch had **not** been pushed, and the remote's `main` does not contain this work.

Requirements: Node.js 18+ and a Chromium browser (Chrome or Edge). Python is optional (only for the local test server).

```
cd presentation
npm install          # three@0.170.0, esbuild@0.24.0, @fontsource fonts (node_modules is not in the bundle)
node build-v04.mjs   # rebuilds presentation/v04/dist/*.html
```

Local test server (optional): `python -m http.server 8765 --directory presentation`, then open `http://localhost:8765/v04/dist/index.html`.
The built `dist/*.html` files also work when double-clicked (`file://`), with no server.
**`dist/` is git-ignored** (`.gitignore` line 7). The handoff bundle includes the built files, but a git clone does not; run the build to get them.

Bundle extras (not in git):
- `source_materials/MICRO_TRACE_paper_draft_v0.4.docx` — the authoritative paper
- `MICRO-TRACE_Presentations.zip` — the shareable zip of the 4 built files

---

## 1. The project in one paragraph

MICRO-TRACE is a research project on the IBDMDB / HMP2 longitudinal cohort. It asks: **"Does stool metagenomics forecast intestinal inflammation beyond today's faecal calprotectin (FC)?"** It has three research questions: **C1** forecasting next-visit FC, **C2** within-participant microbial associations with same-visit FC, and **C3** participant-grouped conformal prediction intervals. The main result is a careful **negative result**: no detectable added value of stool metagenomics in this cohort. The user is preparing to present it to **research judges** and wanted cinematic, scientifically accurate HTML presentations.

## 2. What was asked for (original brief, condensed)

- Three genuinely different, cinematic, research-accurate HTML presentations, plus an index page:
  - **A · Microscopic Odyssey**: immersive 3D microbial world.
  - **B · The Scientific Investigation**: premium editorial research film.
  - **C · The Living Data Story**: bacteria turn into data; 3D ⇄ 2D.
- Purple/violet scientific-documentary look. Palette: void `#080711`, deep violet `#17122B`, indigo `#35205B`, violet `#7445B5`, lavender `#AA82E8`, pale lavender `#D8C4FA`, cool blue `#70A4D5`, amber `#E8B66E` (amber reserved for key findings).
- Realistic-ish procedural bacteria (rods, cocci, chains, vibrios, spirilla) with fluorescence. **No human bodies or anatomy.**
- Opening: a mysterious microscopic ocean, cold open from darkness, title emerges from the story.
- Continuous-canvas motion (Morph / Magic Move feel): persistent objects, camera moves and object transformations rather than slide fades. Motion should be purposeful; text must stay stable long enough to read.
- 12-scene story in 5 acts (see section 6). Findings get the most screen time.
- Full-screen 16:9, keyboard navigation, presenter mode, speaker notes, timers, progress, WebGL fallback, no console errors, runs on ordinary laptops.
- **Strict scientific accuracy**: the paper v0.4 is authoritative over the old HTML. Never invent results, imply causation, or claim clinical use. Label development vs post hoc test vs illustrative. Mark missing info as "requires author input".

## 3. Source materials

- **Paper (authoritative):** `source_materials/MICRO_TRACE_paper_draft_v0.4.docx` in the handoff bundle. To read it without Word: unzip the .docx and parse `word/document.xml` (paragraphs `<w:p>`, text runs `<w:t>`). The figures are `word/media/image1-4.png`. All the numbers the decks need are already in `presentation/v04/shared/data.js`.
- **Old deck (reference only, outdated science):** `micro-trace.html` was on the original laptop's Desktop and is not in the bundle. It was a 4.4 MB Three.js deck with a human anatomy model. Its claims are superseded, so it isn't needed.

## 4. Where everything is

Project root: the extracted bundle folder (originally `C:\Users\punna\Documents\IDK-Micro-Trace`). Git branch `feat/one-take-presentation` (main branch is `main`, remote `origin` = github.com/Tsuraj56/IDK-Micro-Trace). Nothing has been pushed. The bundle has no `.git` folder; if you need git on the new machine, either clone after the user pushes, or `git init` and treat the bundle as the new baseline.

```
presentation/
  build-v04.mjs                 builds v04/* into v04/dist/* (esbuild bundles Three.js 0.170, inlines CSS + fonts)
  package.json / package-lock.json   run `npm install` here (node_modules is not shipped)
  node_modules/                 three, esbuild, @fontsource (Instrument Serif, Space Grotesk, JetBrains Mono) — created by npm install
  README.md                     has a "Paper v0.4 decks" section at the top
  (older decks: cosmos, fusi-story, gut-themes, maya-*  — PRE-v0.4, outdated claims, do not present)
  v04/
    A.html  A.js                Variation A source
    B.html  B.js                Variation B source
    C.html  C.js                Variation C source
    index.html                  start page source
    HANDOFF.md                  this file
    shared/
      data.js      ALL numbers + scene list + speaker notes (single source of truth)
      engine.js    deck engine: 16:9 stage, steps, keys, HUD, presenter window, notes, timers, hash, tweens
      microbes.js  Three.js world: renderer+bloom, procedural morphotypes, membrane shader, Swarm (morphing instanced organisms), marine snow, backdrop, CamRig
      charts.js    SVG figures redrawn from the paper (MAE, contrasts, rises, flow, grouping, forest, LOPO, coverage, intervals, gate, trajectory)
      base.css     shared tokens, HUD, step-reveal ([data-s]) system, chart styles
    dist/                       BUILT, self-contained offline files (open these)
      index.html
      MICRO_TRACE_A_Microscopic_Odyssey.html
      MICRO_TRACE_B_Scientific_Investigation.html
      MICRO_TRACE_C_Living_Data_Story.html
```

The shareable zip `MICRO-TRACE_Presentations.zip` (the 4 dist files, with index renamed `START_HERE_index.html`) sits at the bundle root. On the original laptop, copies were also on the Desktop, at the project root and in `presentation/`.

**Build:** `cd presentation; node build-v04.mjs` builds all four; `node build-v04.mjs A` (or `B` / `C`) builds one. The dist files are ~0.95 MB each and work offline from `file://`.
**Important:** the `A/B/C.html` sources in `v04/` do NOT run when double-clicked (they import bare `three`). Always open `dist/`.

**Dev server for testing:** `python -m http.server 8765 --directory presentation` (the original machine had this as the `"presentation"` config in `.claude/launch.json`, which is included in the bundle). URL: `http://localhost:8765/v04/dist/<file>.html#scene.step`.

## 5. Published web links (claude.ai artifacts)

All are **private** (owner only). The user wants them public; only the user can change this, via each page's **Share** menu. Sharing must be done for all four, or the start page's cards lead to decks people can't open.

- Start page: https://claude.ai/artifact/41FhXk9q6YzP862GA98dCj (cards link to the three deck URLs)
- A: https://claude.ai/artifact/EhTi7hvVcTTLkz6W89dymw
- B: https://claude.ai/artifact/8zvZNtH7vFQd3oGYrz9sfE
- C: https://claude.ai/artifact/THLqjjErUxxdebrXX3yEGP

Web versions were made by stripping `<!doctype>/<html>/<head>/<body>` from the dist files (the host adds its own shell). Copies were in the old session's scratchpad (`...\scratchpad\web\`), which may be gone. To republish, regenerate them from `dist/` the same way and publish to the existing URL (pass `url`), after an Artifact `read`.
**Not verified:** the live links were never viewed rendering (the test browser was not signed in). The presenter window (P) generally won't open inside an artifact; N (notes overlay) works.
Public-hosting alternatives offered to the user: Netlify Drop (drag the extracted zip folder onto app.netlify.com/drop), or GitHub Pages (needs agreement on what gets exposed). The user has not chosen yet.

## 6. Story structure (same in all three decks)

`SCENES` in `data.js` defines the order, act labels, titles and target minutes. Steps per scene:

| # | id | Act | A steps | B steps | C steps |
|---|----|-----|---|---|---|
| 1 | identity | I Enter the unknown (cold open + title) | 4 | 4 | 4 |
| 2 | problem | II The problem | 3 | 3 | 2 |
| 3 | dataset | III The investigation | 5 | 5 | 5 |
| 4 | method | III Architecture | 4 | 4 | 4 |
| 5 | c1 | IV The evidence | 5 | 5 | 5 |
| 6 | c2 | IV | 5 | 5 | 5 |
| 7 | c3 | IV | 5 | 5 | 5 |
| 8 | reveal | V What it revealed | 5 | 5 | 4 |
| 9 | close | V Thank you | 1 | 1 | 1 |

Totals: A 37 steps, B 37, C 35.

## 7. How each variation works (design + code)

**Common engine (`engine.js`).** `createDeck({deckName, variant, stepsPerScene, cues, onChange})`.
- The stage is a 1920×1080 `#stage` scaled to fit (letterboxed, `overflow:hidden`). Each scene is `<section data-scene="id">`.
- Step reveals: any element with `data-s="n"` gets class `.in` when step ≥ n; `data-until="m"` hides it after step m.
- Keys: → / Space / Enter / PgDn next; ← / Backspace / PgUp back; F fullscreen; P presenter window (popup, controls the deck, notes + cues + scene timer vs target + total + next + scene list); N notes overlay; B blackout; H hide HUD; R reset timers; Home/End. Clicking the right ¾ advances, the left ¼ goes back. The URL hash is `#scene.step`.
- `onChange({id, step, dir, prevI, instant})` is the director callback. Navigation is idempotent, so going backward re-runs the same (scene, step) state.
- Test hooks (harmless; keep or strip): `window.deck` (go/next/prev), `window.__mt` (world, swarm, and `advance(seconds)` to step animation time without frames), and `?nogl` in the URL forces the 2D fallback. A 2.5 s timer removes the loading veil even if rAF is throttled.
- `tween(obj, to, dur, ease, delay)` and `stepTweens(dt)` provide the small tween system.

**`microbes.js`.**
- `createWorld` sets up the renderer (ColorManagement off; colours are display-referred), UnrealBloom and adaptive pixel ratio.
- `buildMorphotypes()` makes rod (capsule + flagellum + pili), coccus, chain, vibrio, spiral, bacillus (plain capsule, stretches into bars) and node (icosphere).
- The custom membrane shader does wrap lighting, fresnel rim fluorescence, noise texture, amber glow (`aGlow`), fade-to-fog (`aFade`) and fog.
- `Swarm(world, counts)` gives one InstancedMesh per type, plus agents with cur/target {x,y,z,s,sx,color,glow,fade,drift,align,ax,ay,az,spin}. `layout(fn, {list, dur, stagger, instant, fnEase})` morphs agents to new targets.
- `marineSnow` is the infinite particle field with fake depth of field. `backdrop` is the violet volume with light shafts.
- `CamRig` handles tweened poses plus gentle drift; `atPose(pose, fn)` lets you project layout targets at the destination pose. `screenToWorld` and `pxToWorld` are helpers.

**A · Microscopic Odyssey (`A.js`).**
- The camera travels along −z through one long ecosystem (z 64 → −316), with poses in `P`.
- Cold open: exposure 0 and fog 16, then step 2 slowly reveals (7–13 s).
- World: pins label 4 specimen organisms (rod, chain, spiral, vibrio).
- Identity: 68 organisms align into a "trace" line between the wordmark and the question.
- Dataset: 131 cocci act as participants and recolour in sync with the Figure-1 flow SVG.
- Method: a 44-node network with lines.
- C1: 11 rods fly to the MAE chart dot positions and the SVG dots fade in after 4.3 s.
- C2: the camera dives into a sphere of 118 species plus 361 pathway points plus 7 guild nodes; *R. bicirculans* (`rods[11]`) glows amber.
- Reveal: the camera pulls far back.
- Close: back to the opening view, with the trace line under the wordmark.
- `ecoClear(pose, R)` keeps the sightline clear in data scenes.

**B · Scientific Investigation (`B.js`).**
- Every scene is a page on one big `#board` (positions in `POS`). Transitions pan the board with a mid-flight zoom-out (Web Animations).
- The 3D canvas is clipped to a circle (`clip-path`), giving a darkfield "microscope aperture". Its position and radius per scene/step are in `AP`, and a `.ring` reticle follows it.
- `setViewOffset` plus an fov change re-centre and magnify the field inside the aperture.
- Editorial typography (Instrument Serif), journal running head, captioned figures.
- C1 has 5 swaps: zero-based Table 2A → zoomed MAE with CIs → contrasts → accuracy vs detection → winning equation.
- C2 includes the robustness checklist "Then we tried to break it".

**C · Living Data Story (`C.js`).**
- One persistent population: 286 bacilli = development visit pairs, 131 cocci = participants, 27 nodes (11 models + 7 guilds + 9 top pathways) and 118 mixed organisms = species.
- The camera dolly-zooms between PERSP (z 62, fov 42) and FLAT (z 232, fov 11); data lives on the plane z = 0, using `planePts` and `pxW`.
- World: sorts by morphotype into 3 clusters.
- Identity/close: the 286 bacilli form a trace.
- Problem: organisms sit on the trajectory chart.
- Dataset: participants, then pairs attached to their owner (illustrative split; totals 178 CD / 108 UC exact), then 5 participant-grouped folds.
- C1: the 11 nodes ARE the MAE dots (SVG dots hidden) and glide with the axis rescale. Then 6 nodes become contrast diamonds. Then the 286-rod grid shows 181 correct signs, then 32 rises with 2 amber.
- C2: R. bic + 9 pathway nodes fly onto forest-plot rows; 56 bacilli draw the LOPO strip.
- C3: the 286 bacilli stretch into intervals on a log FC axis; 270 covered / 16 missed, then 207 span both cutoffs.

## 8. The science — verified numbers (all in `shared/data.js`)

**Cohort (Table 1, Figure 1).**
- Release: 131 participants (66 CD, 38 UC, 27 nonIBD); 1,638 samples → 1,595 visits.
- Flow: 131 → 98 with any FC (−33) → 95 with a same-collection metagenome+FC visit (−3) → 93 with a consecutive pair (−2).
- Split (seed 42, by participant, stratified): development 75 participants / 371 pairs; test 18 / 74.
- **Primary IBD:** dev **56** (34 CD, 22 UC) / **286 pairs** (178 CD, 108 UC); test **13** (8 CD, 5 UC) / **55 pairs**. NonIBD only in the all-participant sensitivity analysis.
- Median index FC 149.2 µg/g (IQR 23.2–236.0); median horizon 54 days.

**C1 (Table 2).** Development MAE on log10(FC+1):

| Model | MAE |
|---|---|
| Training mean | 0.5029 |
| Persistence | 0.2662 |
| LAD AR(1) | 0.2615 |
| LAD AR(1)+horizon (best) | **0.2569** |
| M1 clinical | 0.2748 |
| M1+seq | 0.2631 |
| M1 trajectory | 0.2658 |
| M2 taxonomy | 0.2643 |
| M3 pathways | 0.2663 |
| M4 taxonomy+pathways | 0.2690 |
| M5 both+history | 0.2697 |

- Four microbiome contrasts all fail Holm (p 0.296–0.908). M1 is worse than LAD AR(1) (−0.0133) and LAD AR(1)+h (−0.0180), both Holm p 0.008.
- Sign accuracy 63.3% (mean reversion alone ≈ 60%); the best line flagged **2 of 32** two-fold rises (sensitivity 0.0625).
- With the family fixed to QuantileRegressor: M1 0.2622 vs M2–M5 0.2643–0.2645 (post hoc).
- Final model: `next log10(FC+1) = 1.0381 + 0.5634·FC₀ − 0.2238·log1p(days) + 0.0887·FC₀·log1p(days)`.
- Post hoc test: 5 models 0.194–0.198 (within 0.004); MDE 0.032–0.046.

**C2 (Table 3, Figure 3).**
- Tested 118 species, 361 pathways, 7 guilds (486 total). One passed FDR 0.05: ***Ruminococcus bicirculans*** β −0.086 (95% CI −0.131 to −0.042), FDR 0.035.
- No pathway passed (lowest FDR 0.062); no guild passed (0.182).
- Method-sensitive: FDR failed with a 1e-5 pseudocount, with a non-CLR log10 transform, and in 10/56 LOPO drops (max FDR 0.146). Selected in 1/100 half-samples. FC floor: β −0.083, FDR 0.031. All 75: β −0.071, FDR 0.058. Post hoc test −0.0035.
- This is an association, not a cause, and not a validated biomarker.

**C3 (Table 4).**
- Nominal 90%. Development IBD: participant-weighted coverage **92.7%** (87.8–96.6), visit-level 94.4%.
- Median width 1.864 log10 units = **1,228 µg/g**; **72.4%** span both 50 and 250 µg/g.
- CD 98.4%, UC 83.9%, index FC ≥ 250: 85.3%.
- U2 (locally weighted) and U3 (abstention) were **dropped** by a gate (Spearman −0.0895 vs required 0.20). There is no working abstention.

**Test-stage disclosure (must stay visible in scene 11):**
- The frozen test run crashed (age at consent missing for 3/13).
- Later runs produced the results; the scorer ran 5 times and 4 of those read test outcomes.
- Code changed after the freeze.
- So ALL test numbers are post hoc. The test set has 13 IBD participants, so a moderate benefit cannot be excluded.

**Conclusion wording:** "We found no detectable added value of stool metagenomics for forecasting faecal calprotectin in this cohort." Never write "proves no value".

**Removed outdated claims (must never return):**
- MicroTrace-Attn as a successful model
- R² = 0.48
- "70 team features beat 648 raw"
- Disease-specific predictive bacteria (Barnesiella / Fusicatenibacter / Dialister as early-warning)
- 88.5% flare coverage
- Working abstention
- "3.45 → 493.7" FC range
- "thousands of species"
- Any microbiome-improvement claim
- Human anatomy visuals

**Illustrative elements, labelled on screen; counts exact:**
- The example FC trajectory
- Pair-to-participant assignment
- Fold membership
- Interval bar positions
- Which rods are "correct sign" or "rises"
- Pathway positions in the Figure-3A redraw
- The LOPO strip shape (schematic of Fig 3B)

**Requires author input:** author names and affiliations (shown as a dashed "AUTHOR INPUT" placeholder in the closing scene of each deck).

## 9. Testing that was done

- Built and served locally. Every scene of all three decks was screenshotted at 1600×900.
- An automated full pass forward and back ran through every step with `__mt.advance`: **0 errors** (A 42, B 42, C 39 steps).
- The `?nogl` fallback renders the 2D content.
- The presenter window was verified by routing it into an iframe; its buttons drive the deck. (A real popup was blocked by the test browser.)
- Performance: ~43 fps on Intel Iris Xe at 1600×900 with bloom; the adaptive pixel ratio lowers resolution if slow.
- Pitfalls found and fixed:
  - A hidden or background browser pane throttles rAF to ~2 fps. Use `__mt.advance` or show the pane.
  - Content overflowing the stage confused viewport-fit screenshots; fixed with `#stage{overflow:hidden}`.
  - Exposure must be reset after the cold open.

## 10. Git history (branch `feat/one-take-presentation`, not pushed)

- `1af3712` feat(presentation): three cinematic decks rebuilt from paper v0.4
- `08ababc` chore(presentation): add earlier story decks and retire one-take deck
- `aace527` chore: add coding test prep material (unrelated Java exam prep in `coding-test-prep/`; the user may want it out of this repo)

Untracked on the original laptop: three copies of the zip and an extracted `presentation/MICRO-TRACE_Presentations/` folder. Neither is needed.
Commit messages end with a `Co-Authored-By:` trailer for the AI model, per the session's attribution rules.

## 11. Open items / likely next steps

- *(2026-11-27)* Restructured all three decks from 12 scenes to 9 scenes: merged cold open into `identity`, dropped `world` and `questions`, rebuilt `method` as **Architecture**, and retitled `close` as **Thank you** (totals: A 37, B 37, C 35).

1. **Make the links public.** The user wants this. Options:
   - (a) The user flips each artifact's Share menu to public or "anyone with link" (all four).
   - (b) Netlify Drop.
   - (c) GitHub Pages; agree first on exposure, e.g. a separate repo or a `gh-pages` branch containing only `v04/dist`.
2. Verify the published claude.ai links actually render the 3D (not yet checked).
3. Author names and affiliations, then replace the AUTHOR INPUT placeholder in `A.html`, `B.html` and `C.html` (closing scene), rebuild, re-zip, republish.
4. Optional polish ideas not done:
   - True depth-of-field.
   - Rehearsal timing pass against the target minutes in `SCENES`.
   - Shorter C3 interval chart labels in A.
5. Housekeeping:
   - Decide whether to commit or ignore the zip copies and the extracted folder.
   - Decide whether `coding-test-prep/` belongs in this repo.
   - Push the branch and open a PR to `main` only when the user asks.
6. After any edit, run this checklist:
   - Rebuild (`node build-v04.mjs`).
   - Re-test (forward/back pass via `deck` + `__mt.advance`, check the console).
   - Re-zip (rename index → `START_HERE_index.html`).
   - Republish the web copies to the same URLs.

## 12. User preferences learned

- Wants actual working deliverables, not plans or mockups.
- Values scientific honesty for judges.
- Likes things saved inside the project (`IDK-Micro-Trace`, `presentation`) and also on the Desktop.
- Wants easy sharing: a single zip file and public links.
- Writes briefly. Give short, direct answers with exact paths.
- Original machine: Windows 11 laptop, Chrome, PowerShell default shell plus Git Bash. The new machine may differ; check before assuming tools.
