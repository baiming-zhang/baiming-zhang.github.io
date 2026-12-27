# Development history of the Climate & Pollutant Dispersion harness

A chronological summary of major milestones, design decisions, and honest findings from November to 27 December 2026.

| Date (2026) | What happened | Why it matters |
| --- | --- | --- |
| Nov | Continuous 15-day Vancouver and Hangzhou SO₂ simulations archived on `Climate(Baiming)` (`climate/`) | Established verified native `AERMOD` / `FLEXPART-WRF` / `CALPUFF` reference workflows |
| Early Dec | Adapted Zituo's User-Agent + 5-layer Harness + Verifier framework to atmospheric dispersion (`PollutantBench v1`) | First controlled ablation across 6 tasks (3 analytic 3D + 3 real EPA/NOAA campaigns) |
| Mid Dec | Expanded `v1` across 10 models and zero-token 10× parametric stress replay (60 cases) | Showed `+10.2` to `+23.9` lift on light/mid models, but exposed frontier regressions under early over-prompting |
| Mid Dec | Built Blender Cycles renders, 1080p MP4 plume showcase reel, and interactive Three.js 3D WebGL viewer | Visualized source continuity, buoyancy, and meandering plumes directly from real field setups |
| 25 Dec | Built purified, zero-leakage `harness_v3` (`atmo_kit` + preflight/physics checks), audited `0` forbidden tokens, and **SHA-256 froze** `FROZEN_V3_SHA256.json` | Eliminated task hints, answer leakage, and binary pass/fail saturation |
| 25 Dec | Ran **PollutantBench v3.0** (36 episodes: 6 in-domain + 3 held-out OOD × Neon & Carbon × `BARE`/`HARNESS_V3`) with continuous MSE × Efficiency scoring | All 4 model-by-split groups improved (`Neon +8.08`, `Carbon +5.39`; `0/36` forbidden reads; max `89.82`) |
| 25–26 Dec | Ran auxiliary 48-episode **PollutantBench v4** diagnostic on labeled real observational CSVs across 4 Gemini 4 models (`Hydrogen`, `Helium`, `Carbon`, `Neon`) | Found an important design boundary: with `train.csv` and unlimited CV compute, Skill Score gains vanish (`Δ = -1.34 to -0.04`), while frontier tokens drop `23.5%–34.3%` |
| 27 Dec | Reorganized deliverables into a clean template matching `Combustion(Zituo)` (front-page `README.md`, 6-page `walkthrough.pdf` with Chinese summary, outcomes-only `records/`, frozen `pollutant-harness/`, `docs/`, `showcase/`) | Makes cross-domain synthesis for the lab blog post and PI review straightforward and comparable |
