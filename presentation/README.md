# MICRO-TRACE · presentation decks

## Paper v0.4 decks (current, 2026-11-27)

Three creative variations of one 9-scene story, all built from `MICRO_TRACE_paper_draft_v0.4` via one data file (`v04/shared/data.js`). Open `v04/dist/index.html`, or any of these single-file, offline decks:

- `v04/dist/MICRO_TRACE_A_Microscopic_Odyssey.html`: immersive camera journey through a microbial ocean.
- `v04/dist/MICRO_TRACE_B_Scientific_Investigation.html`: editorial research film on a panning document board with a microscope aperture.
- `v04/dist/MICRO_TRACE_C_Living_Data_Story.html`: organisms are the data (131 participants, 286 visit pairs → 286 intervals).

Keys: F full screen · → / Space next · ← back · P presenter window · N notes · B blackout · H hide HUD · R reset timers. Rebuild after editing: `node build-v04.mjs` (or `node build-v04.mjs A`). Append `?nogl` to the URL to preview the 2D fallback.

The older decks below predate paper v0.4 and contain superseded claims; do not present them.


Two decks live here. Both use only numbers from the C1/C2/C3 simple-English report (development partition only).

## 1. Inside the Gut (newest)

A 19-slide story told in plain gut language. 30,000 points of light morph between scenes:

- **Opening:** "Look inside." → the lights become the words *38 trillion* (bacteria in you) → they form a colon ("Every point of light is a microbe in your gut").
- **I · The storm:** inflammation flares red along the gut; three questions.
- **II · The evidence:** every ring is a person (131 / 1,595 / 636), the sealed box, microbes sorted into 7 teams (guilds).
- **III · Which microbes matter (C2):** the balance tips; mixed together there is silence, split into CD / UC the signals appear (Barnesiella, Dialister, Fusicatenibacter); threads that never settle.
- **IV · The forecast (C1):** where inflammation is heading, with attention flowing from past visits into the next one; baselines, four ideas, scoreboard.
- **V · An honest forecast (C3):** a narrow red range misses the flare, the wide teal range catches it; saying "I'm not sure" removes the most uncertain visits.
- **Epilogue:** the box opens once → thank you.

Screen text is kept short so the speakers carry the story. Every slide has a full narration script.

- `micro-trace-cosmos-offline.html`: single file, no internet needed. Double-click it, then press **F**.
- `cosmos.html`: the source; loads Three.js and fonts from the web. Rebuild: `npm run build:cosmos`.

**Presenter view:** press **P** on the audience screen to open a second window with the narration script, a timer, the next slide and NEXT / BACK buttons (it controls the deck). "→ PRESS" in the script marks where a key press reveals the next step. Press **M** for a soft ambient soundtrack (off by default).

## 2. Fusi's Story

A 19-slide, 5-chapter 3D story of the C1/C2/C3 results, narrated by a real gut bacterium, **Fusi** (*Fusicatenibacter saccharivorans*), shown in 3D with eyes and a speech bubble that follows it. All numbers come from the C1/C2/C3 simple-English report (development partition only).

Fusi is the anchor: it is "invisible" when all patients are pooled and lights up as a key ulcerative colitis finding (lower next-visit FC, FDR 0.0053, 5/5 folds) once CD and UC are split.

The camera flies through one continuous 3D gut, with a new stage for each chapter: Prologue → Fusi's world (ecosystem, calprotectin storm, three questions) → The evidence (131 participant strands, participant split + sealed vault, 7 guilds) → Who matters? C2 (pathobiont vs calprotectin gauge, the CD/UC split twist, cross-omic threads) → The forecast C1 (attention flowing into the next visit, baselines, four breakthroughs, scoreboard) → Trust C3 (U1 vs U2 bands in a flare, the abstain field) → Epilogue.

- `micro-trace-fusi-offline.html`: single file, no internet needed. Double-click it, then press **F**.
- `fusi-story.html`: the source; loads Three.js and fonts from the web. Rebuild: `npm run build`.

## Presenting

Keys (both decks): → / Space / clicker = next (steps within a slide first) · ← = back · F fullscreen · N presenter notes · B blackout · H hide HUD · Home / End. Click the right ¾ of the screen to advance, left ¼ to go back. The URL hash remembers the slide (`#9` reloads slide 9). Use Chrome or Edge with hardware acceleration on; the deck lowers its resolution automatically on slow GPUs.

## Rebuild the offline files after editing

```powershell
cd presentation; npm install; npm run build:cosmos; npm run build
```

## Credits

Microbes, calprotectin and data visualisations are procedural (Three.js 0.170.0). Fonts: Instrument Serif, Space Grotesk, JetBrains Mono (Fontsource / Google Fonts).
