# Agentic Atmospheric Pollutant Simulation: Benchmarks, Zero-Leakage Domain Harnesses, and Physical Verification

**Author:** Baiming Zhang  
**Track:** Atmospheric Dispersion & Environmental Modeling (`Agentic-Physical-Worlds`)  
**Live Blog Summary:** https://baiming-zhang.github.io/project/agent-climate/pollutant-harness/blog.html  
**Interactive v3.0 Dashboard:** https://baiming-zhang.github.io/project/agent-climate/pollutant-harness/v3.html  
**Interactive 3D Viewer & Reels:** https://baiming-zhang.github.io/project/agent-climate/pollutant-harness/showcase.html  

---

## Executive Summary

Atmospheric pollutant dispersion modeling requires coupling stiff advection-diffusion PDEs, legacy regulatory binaries (`AERMOD`, `MMIF/AERMET`, `FLEXPART-WRF`), ill-posed inverse source attribution, and noisy field tracer campaigns. Across two benchmark generations (`PollutantBench v1` and `PollutantBench v3.0`), we adapted the **User-Agent + Five-Stage Domain Harness + Blind Verifier** architecture to atmospheric dispersion and measured exactly where domain harnesses provide real accuracy, OOD generalization, and runtime gains.

- **PollutantBench v1 (10 LLMs × 60 parametric cases):** Interactive five-stage harness lifted mid-tier and lighter models by **+10.2 to +23.9 points** (`GPT-6.1 Terra: 29.51 → 53.45`, `Claude Sonnet 5.5: 38.56 → 56.57`, `GPT-6 Luna: 9.06 → 19.23`, `Gemini 4 Neon: 74.67 → 81.31`).
- **PollutantBench v3.0 (9 hardened tasks: 6 in-domain + 3 held-out OOD):** SHA-256 frozen, zero-leakage harness (`0/36` forbidden reads, single-shot blind submission, continuous MSE × Efficiency score, max `89.82`) achieved **positive net gains across all 4 model-by-split groups**:
  - **Gemini 4 Neon (High):** `67.55 → 75.63` (**+8.08** overall; **+11.45** in-domain, **+1.34** OOD; wall time **-15.5%**, tokens **-17.8%**).
  - **Gemini 4 Carbon (High):** `64.88 → 70.26` (**+5.39** overall; **+2.09** in-domain, **+11.98** OOD; wall time **-11.6%**, tokens **-5.4%**).

---

## 1. Interactive Harness & 60-Case Generalization (`PollutantBench v1`)

We adapted the five-stage interactive harness—*Interpret & Clarify, Design & Construct, Review & Admit, Execute & Check, Diagnose & Revise*—to six dispersion tasks (three analytical 3D transport/PDE problems and three real US EPA/NOAA field experiments: **Prairie Grass 1956**, **Kincaid SO₂ 1980–81**, and **NOAA Sagebrush IOP5 2013**). Each evaluated code base was replayed under 10× scaled initial conditions and forcing perturbations to form a 60-case generalization suite at zero additional inference cost.

| Model | Tier | `F_off_I_off` (60-Case) | `FULL` (60-Case) | Pass / 60 (B → F) | Δ Score |
| :--- | :--- | ---: | ---: | :---: | ---: |
| GPT-6.1 Terra | Mid | 29.51 | 53.45 | 20 → 40 | **+23.94** |
| Claude Sonnet 5.5 | Strong | 38.56 | 56.57 | 30 → 47 | **+18.01** |
| GPT-6 Luna | Light | 9.06 | 19.23 | 10 → 20 | **+10.17** |
| Gemini 4 Neon | Frontier | 74.67 | 81.31 | 57 → 58 | **+6.64** |
| Gemini 4 Hydrogen | Mid | 80.31 | 83.06 | 60 → 60 | **+2.75** |
| GPT-6.2 Astra | Frontier | 64.63 | 66.06 | 50 → 50 | **+1.43** |
| GPT-6.2 Sol | Strong | 69.12 | 68.04 | 50 → 46 | -1.08 |
| Claude Opus 5.5 | Strong | 84.15 | 81.16 | 60 → 59 | -2.99 |
| GPT-6.3 Astra | Frontier | 83.57 | 75.82 | 59 → 49 | -7.75 |
| Gemini 4 Carbon | Frontier | 76.17 | 67.93 | 55 → 51 | -8.24 |

*Visual assets:* `plots/fig0_architecture_ablation.png`, `plots/fig9_generalization_60x.png`, `videos/PollutantBench_v1_Showcase_Reel.mp4`, and four Blender Cycles renders (`plots/blender_01..04_*.jpg`).

---

## 2. Zero-Leakage Frozen Harness & Held-Out OOD (`PollutantBench v3.0`)

To remove frontier-model regressions and binary saturation, `PollutantBench v3.0` introduced a purified, domain-general harness (`atmo_kit`, `engine_preflight.py`, `physics_check.py`, `handbook.py`) audited for zero task/answer leakage and **SHA-256 frozen** before running held-out OOD tasks. Episodes run under single-shot blind submission (`max_submissions = 1`) with continuous MSE × Efficiency scoring:

```text
S_total = V * [100 / (1 + (e / tau_c)^2)] * [0.65 + 0.20 / (1 + T_eff / 400k) + 0.15 / (1 + t_wall / 600s)]
```

**Tasks (9 total):**
- *Phase A — In-Domain (6):* `vancouver_aermod_depo`, `vancouver_mmif_aermet`, `vancouver_flexpart_so2`, `stiff_3d_terrain_pde`, `vancouver_multistack_inversion`, `nocturnal_inversion_buoyancy`.
- *Phase B — Held-Out OOD (3):* `ood_aermod_area_urban_pm25`, `ood_2d_reactive_photochem_plume`, `ood_timevarying_puff_source_localization`.

| Split | Model | `BARE` | `HARNESS_V3` | Net Δ | Accuracy (B → V3) | Wall Time Δ | Eff. Token Δ |
| :--- | :--- | ---: | ---: | ---: | :---: | ---: | ---: |
| Phase A · In-Domain (6) | Gemini 4 Neon (High) | 59.13 | 70.58 | **+11.45** | 72.2 → 86.5 | -17.1% | -20.7% |
| Phase A · In-Domain (6) | Gemini 4 Carbon (High) | 62.45 | 64.53 | **+2.09** | 80.5 → 82.5 | -14.2% | -4.6% |
| Phase B · Held-Out OOD (3) | Gemini 4 Neon (High) | 84.39 | 85.73 | **+1.34** | 99.1 → 99.8 | -9.0% | -5.9% |
| Phase B · Held-Out OOD (3) | Gemini 4 Carbon (High) | 69.74 | 81.72 | **+11.98** | 85.5 → 99.8 | +0.0% | -7.9% |
| All 9 Tasks Combined | Gemini 4 Neon (High) | 67.55 | 75.63 | **+8.08** | 81.2 → 91.0 | -15.5% | -17.8% |
| All 9 Tasks Combined | Gemini 4 Carbon (High) | 64.88 | 70.26 | **+5.39** | 82.2 → 88.3 | -11.6% | -5.4% |

Key breakthroughs include ill-posed inverse attribution (`vancouver_multistack_inversion` on Neon: `8.93 → 74.91`, `+65.98`) and unseen coupled reactive photochemistry (`ood_2d_reactive_photochem_plume` on Carbon: `45.20 → 80.82`, `+35.63`).

---

## 3. Takeaway for Cross-Domain Agentic Simulation

Our auxiliary diagnostic on 48 unlimited-compute episodes using labeled observational CSVs (`v4`, 4 Gemini 4 families) clarifies an important benchmark design boundary: **domain harnesses deliver large accuracy gains when agents must drive legacy regulatory engines, integrate stiff/reactive PDEs, solve inverse localization problems, or model field campaigns without training labels**. When labeled tabular training sets and unlimited local CV compute are given instead, unassisted frontier models already saturate the irreducible atmospheric noise floor (`ΔSkill ≈ 0`), although the frozen harness still saves `23.5%–34.3%` tokens on Carbon and Neon.

---

## 4. Assets Ready for Lab Repo & OneDrive Sync

- **Web Summary & Interactive Dashboards:** `blog.html`, `v3.html`, `index.html`, `showcase.html`, `deck.html`
- **Publication Figures & Slides:** `fig_v3_ab_comparison.{pdf,png}`, `plots/fig0_architecture_ablation.png`, `plots/fig9_generalization_60x.png`, `PollutantBench_v1_Deck.{pdf,pptx}`
- **Visual Media:** `videos/PollutantBench_v1_Showcase_Reel.mp4`, `plots/blender_01..04_*.jpg`, `models/*.glb`
- **Structured Results:** `results_v3_full.csv`, `data/summary_60x.csv`, `data/ablation_summary.csv`
