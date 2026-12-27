# Experiment records (state of 27 December 2026)

Outcomes only. No reference concentration field, private tolerance, or unreleased case text is stored in this folder.

| File | Contents |
| --- | --- |
| [pollutantbench_v3_36episodes.csv](pollutantbench_v3_36episodes.csv) | One row per counted `PollutantBench v3.0` run: 9 tasks (6 in-domain + 3 held-out OOD), 2 models, `BARE` vs frozen `HARNESS_V3` |
| [pollutantbench_v1_60cases.csv](pollutantbench_v1_60cases.csv) | One row per model × arm on `PollutantBench v1`: 10 models × 6 tasks replayed across 10× parametric shifts (60 cases) |
| [pollutantbench_v4_48episodes.csv](pollutantbench_v4_48episodes.csv) | Auxiliary real-observational tabular diagnostic: 6 labeled CSV tasks, 4 Gemini 4 models, `BARE` vs frozen `HARNESS_V4` |
| [HISTORY.md](HISTORY.md) | What was decided and changed, in order, and why |

"Plain agent" (`BARE` or `F_off_I_off`) means the same model, task packet, and submission rule, without the harness.

## 1. PollutantBench v3.0 (primary verified benchmark, 36 episodes)

Frozen harness manifest: `pollutant-harness/FROZEN_V3_SHA256.json` (8 files, `0` anti-leakage violations, byte-identical across Phase A and Phase B). All 36 transcripts audited with **`0/36` forbidden reads**.

Continuous scoring formula (never yields `100.0`; max observed single episode **`89.82`**):

```text
S_total = V * [100 / (1 + (e / tau_c)^2)] * [0.65 + 0.20 / (1 + T_eff / 400k) + 0.15 / (1 + t_wall / 600s)]
```

| Split | Model | `BARE` | `HARNESS_V3` | Net Δ | Accuracy (B → V3) | Wall time Δ | Eff. token Δ |
| --- | --- | ---: | ---: | ---: | :---: | ---: | ---: |
| Phase A · In-domain (6) | Gemini 4 Neon (High) | 59.13 | 70.58 | +11.45 | 72.2 → 86.5 | -17.1% | -20.7% |
| Phase A · In-domain (6) | Gemini 4 Carbon (High) | 62.45 | 64.53 | +2.09 | 80.5 → 82.5 | -14.2% | -4.6% |
| Phase B · Held-out OOD (3) | Gemini 4 Neon (High) | 84.39 | 85.73 | +1.34 | 99.1 → 99.8 | -9.0% | -5.9% |
| Phase B · Held-out OOD (3) | Gemini 4 Carbon (High) | 69.74 | 81.72 | +11.98 | 85.5 → 99.8 | +0.0% | -7.9% |
| **All 9 combined** | **Gemini 4 Neon (High)** | **67.55** | **75.63** | **+8.08** | **81.2 → 91.0** | **-15.5%** | **-17.8%** |
| **All 9 combined** | **Gemini 4 Carbon (High)** | **64.88** | **70.26** | **+5.39** | **82.2 → 88.3** | **-11.6%** | **-5.4%** |

**Known fault recorded transparently:**
- In Phase A, `Gemini 4 Neon` on `nocturnal_inversion_buoyancy` (`HARNESS_V3`) invoked `submit_and_verify.py --help` before parameter guard protection was added, consuming its single submission slot prematurely. The completed frozen workspace was scored directly after finishing, and the `-h`/`--help` guard was added to the runner wrapper afterward (`harness_v3/` stayed byte-identical).
- Only two model families (`Gemini 4 Neon High` and `Gemini 4 Carbon High`) have completed `v3.0` so far; Claude was not exposed in the local subagent runtime.

## 2. PollutantBench v1 (10 models × 60 parametric cases)

| Model | Tier | `F_off_I_off` | `FULL` | Pass / 60 (B → F) | Δ Score |
| --- | --- | ---: | ---: | :---: | ---: |
| GPT-6.1 Terra | Mid | 29.51 | 53.45 | 20 → 40 | +23.94 |
| Claude Sonnet 5.5 | Strong | 38.56 | 56.57 | 30 → 47 | +18.01 |
| GPT-6 Luna | Light | 9.06 | 19.23 | 10 → 20 | +10.17 |
| Gemini 4 Neon | Frontier | 74.67 | 81.31 | 57 → 58 | +6.64 |
| Gemini 4 Hydrogen | Mid | 80.31 | 83.06 | 60 → 60 | +2.75 |
| GPT-6.2 Astra | Frontier | 64.63 | 66.06 | 50 → 50 | +1.43 |
| GPT-6.2 Sol | Strong | 69.12 | 68.04 | 50 → 46 | -1.08 |
| Claude Opus 5.5 | Strong | 84.15 | 81.16 | 60 → 59 | -2.99 |
| GPT-6.3 Astra | Frontier | 83.57 | 75.82 | 59 → 49 | -7.75 |
| Gemini 4 Carbon | Frontier | 76.17 | 67.93 | 55 → 51 | -8.24 |

**Caveats:**
- Three of the six tasks (`prairie_grass`, `kincaid_so2`, `sagebrush_iop5`) come from real EPA/NOAA field campaigns; three are analytical 3D dispersion/PDE cases.
- The 60-case suite replays each baseline solution across 10× scaled initial conditions with zero additional LLM inference.
- Several frontier models (`GPT-6.3 Astra`, `Gemini 4 Carbon`, `Claude Opus 5.5`) regressed under the early v1 harness prompt/tool bundle, which triggered the cleaner `v3.0` design.

## 3. PollutantBench v4 (auxiliary real-observational tabular diagnostic, 48 episodes)

Six labeled observational CSV datasets (EPA Prairie Grass far-field, EPA Kincaid hybrid MOS, ECCC NAPS Trail valley outage, BC smelter forecast, NOAA Sagebrush SF₆, and unseen ON+AB industrial regions) evaluated with unlimited compute and local CV across all four available Gemini 4 models (`0/48` forbidden reads, Skill Score range `[61.75, 97.13]`):

| Model | Phase A BARE → H4 | Phase B OOD BARE → H4 | All 6 BARE → H4 (Δ) | Mean Tokens BARE → H4 (Δ) |
| --- | :---: | :---: | :---: | :---: |
| Gemini 4 Hydrogen (High) | 70.03 → 70.12 (+0.09) | 80.08 → 79.77 (-0.31) | 73.38 → 73.34 (-0.04) | 308k → 307k (-0.3%) |
| Gemini 4 Helium (High) | 72.18 → 70.05 (-2.13) | 79.91 → 80.17 (+0.26) | 74.76 → 73.42 (-1.34) | 507k → 514k (+1.4%) |
| Gemini 4 Carbon (High) | 71.83 → 71.46 (-0.37) | 80.22 → 80.66 (+0.44) | 74.63 → 74.53 (-0.10) | 596k → 392k (-34.3%) |
| Gemini 4 Neon (High) | 71.38 → 71.33 (-0.05) | 80.66 → 80.12 (-0.54) | 74.48 → 74.26 (-0.22) | 620k → 474k (-23.5%) |

**Honest finding:** On supervised tabular CSV tasks with unlimited compute, plain agents already saturate the irreducible atmospheric noise floor via brute-force local CV (and `Helium BARE` invented custom `tanh`-damped random-slope ODEs and pure-NumPy `BiGRU+Conv1D`). The harness did **not** raise Skill Score, though it reduced frontier token consumption by **23.5%–34.3%**. Consequently, `v3.0` (regulatory engines, stiff/reactive PDEs, and inverse problems) remains the primary benchmark for measuring domain-harness effectiveness.
