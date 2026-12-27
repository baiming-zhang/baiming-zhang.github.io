<div align="center">
  <img src="docs/images/plume-scientist.svg" alt="A friendly atmospheric scientist mascot with goggles and a rising blue-teal plume" width="100">
  <h1>Agentic Physical Worlds · Climate &amp; Pollutant Dispersion</h1>
  <p><strong>From a request in plain words to a verified dispersion simulation</strong></p>
  <p>
    <a href="walkthrough/walkthrough.pdf">📘 Walkthrough (PDF, 中文摘要在最后一页)</a> &nbsp; · &nbsp;
    <a href="#results">📊 Results</a> &nbsp; · &nbsp;
    <a href="#quick-start">🚀 Quick start</a> &nbsp; · &nbsp;
    <a href="#semantic-tools">🧰 Tools</a> &nbsp; · &nbsp;
    <a href="showcase/">🎬 Visuals</a> &nbsp; · &nbsp;
    <a href="#repository-map">📦 Map</a>
  </p>
</div>

On this branch, `Climate(Baiming)`, an AI agent receives a request such as "simulate SO₂ dispersion from these stacks under nocturnal inversion" or "localize the time-varying puff source from sensor readings", builds and runs an atmospheric dispersion model (`AERMOD`, `MMIF/AERMET`, `FLEXPART-WRF`, stiff PDE, or inverse solver), and hands in the result once. A separate verifier compares it with a private reference that the agent never sees. The software around the agent is called the **harness**. We test whether it helps, by running the same model with and without it.

*State of 27 December 2026.*

**New here?** Read the [walkthrough](walkthrough/walkthrough.pdf): 6 pages with the workflow in eight steps, two worked runs, honest caveats, a domain-transfer checklist, and a Chinese summary on the last page.

![The User issues a request and answers missing physical details. The harness works in five layers: interpret and clarify, design and construct, review and admit, execute and check, diagnose and revise. Sealed output passes through an open corridor to the independent blind verifier.](docs/images/harness-architecture.svg)

<a id="results"></a>

## 📊 Results so far

**Frozen zero-leakage benchmark** (`PollutantBench v3.0`, 9 tasks: 6 in-domain + 3 held-out OOD, continuous MSE × Efficiency score, max `89.82`, never 100, `0/36` forbidden reads):

| Split | Model | Plain agent (`BARE`) | With the harness (`HARNESS_V3`) | Net Δ | Accuracy (B → V3) | Wall time Δ | Eff. token Δ |
| --- | --- | ---: | ---: | ---: | :---: | ---: | ---: |
| Phase A · In-domain (6) | Gemini 4 Neon (High) | 59.13 | **70.58** | **+11.45** | 72.2 → 86.5 | -17.1% | -20.7% |
| Phase A · In-domain (6) | Gemini 4 Carbon (High) | 62.45 | **64.53** | **+2.09** | 80.5 → 82.5 | -14.2% | -4.6% |
| Phase B · Held-out OOD (3) | Gemini 4 Neon (High) | 84.39 | **85.73** | **+1.34** | 99.1 → 99.8 | -9.0% | -5.9% |
| Phase B · Held-out OOD (3) | Gemini 4 Carbon (High) | 69.74 | **81.72** | **+11.98** | 85.5 → 99.8 | +0.0% | -7.9% |
| **All 9 combined** | **Gemini 4 Neon (High)** | **67.55** | **75.63** | **+8.08** | **81.2 → 91.0** | **-15.5%** | **-17.8%** |
| **All 9 combined** | **Gemini 4 Carbon (High)** | **64.88** | **70.26** | **+5.39** | **82.2 → 88.3** | **-11.6%** | **-5.4%** |

![PollutantBench v3.0 comparison of BARE versus SHA-256 frozen HARNESS_V3 across Phase A in-domain, Phase B held-out OOD, and combined means.](docs/images/fig_v3_ab_comparison.png)

All four model-by-split groups improved under one **SHA-256 frozen** version of the harness (`pollutant-harness/FROZEN_V3_SHA256.json`), with zero edits made during held-out OOD evaluation.

**Interactive 60-case stress replay** (`PollutantBench v1`, 10 models × 6 tasks replayed across 10× parametric shifts):

| Model | Tier | Plain agent (`F_off_I_off`) | With the harness (`FULL`) | Pass / 60 (B → F) | Δ Score |
| --- | --- | ---: | ---: | :---: | ---: |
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

The v1 harness helped light and mid-tier models strongly (`+10.2` to `+23.9`) but hurt several frontier models (`GPT-6.3 Astra`, `Gemini 4 Carbon`). Those regressions motivated the purified, frozen `v3.0` harness above.

**Auxiliary real-observational tabular diagnostic** (`PollutantBench v4`, 48 episodes, 4 Gemini 4 models, unlimited compute on labeled EPA/NOAA/NAPS CSVs):

On labeled tabular fitting tasks with unlimited local cross-validation, the tabular harness did **not** beat the plain agent on Skill Score (`Hydrogen: -0.04`, `Helium: -1.34`, `Carbon: -0.10`, `Neon: -0.22`), though it cut frontier token usage by **34.3%** (`Carbon`) and **23.5%** (`Neon`). Every single outcome, caveat and known fault is recorded in [records/](records/README.md).

<a id="quick-start"></a>

## 🚀 Quick start

The frozen harness runs with standard Python (`numpy`, `scipy`, `pandas`, no `scikit-learn` needed). It needs no API key to inspect the tools or run unit checks.

```bash
python3 pollutant-harness/tools/handbook.py
python3 pollutant-harness/tools/engine_preflight.py --help
python3 pollutant-harness/tools/physics_check.py --help
```

| I want to | Go to |
| --- | --- |
| understand the workflow and read the Chinese summary | [walkthrough/](walkthrough/README.md) |
| see every counted run, caveat, and known fault | [records/](records/README.md) |
| prepare a new dispersion study without leakage | [docs/RESEARCH_GUIDE.md](docs/RESEARCH_GUIDE.md) |
| read the tool catalog and `atmo_kit` API | [docs/SEMANTIC_TOOLS.md](docs/SEMANTIC_TOOLS.md) |
| inspect the frozen SHA-256 harness snapshot | [pollutant-harness/](pollutant-harness/README.md) |
| view 3D plume renders, interactive WebGL viewer & reels | [showcase/](showcase/README.md) |
| inspect the earlier 15-day continuous Vancouver/Hangzhou SO₂ runs | [../climate/README.md](../climate/README.md) |

<a id="walkthrough"></a>

## 🔄 How a run goes

| Layer | What happens | It goes back when |
| --- | --- | --- |
| 1. Interpret and clarify | Parse the request, coordinate frame, units, species, and averaging window. | – |
| 2. Design and construct | Choose regulatory deck (`AERMOD`, `MMIF`, `FLEXPART`), PDE scheme, or inverse model. | – |
| 3. Review and admit | Run `engine_preflight.py` and dimensional/unit checks before spending solver time. | A defect returns to layer 2; a missing physical choice returns to the User. |
| 4. Execute and check | Run the engine or solver. Verify logs, mass balance, positivity, and receptor coverage. | A failed check or blow-up returns to layer 5. |
| 5. Diagnose and revise | Inspect residuals, CFL/stiffness, plume rise, or boundary bias; make one justified change. | The revised run returns to layer 2. |

In `v3.0`, each episode is isolated inside its own workspace with `max_submissions = 1` and audited for zero reads outside the workspace (`0/36` violations).

![Two return paths. Clarify the physics returns to task definition with handbook evidence. Diagnose the failure inspects Courant stiffness, units, negatives, and mass-balance residuals. Verified fields proceed to single-shot blind evaluation.](docs/images/harness-process.svg)

**Two worked runs where the harness changed the outcome:**
- **`vancouver_multistack_inversion` (Phase A, Gemini 4 Neon High):** Without the harness, the plain agent failed to respect non-negative scale-free conditioning and scored **8.93** (error `0.6767`). With `atmo_kit.inv_ops` and `physics_check.py`, it reached **74.91** (error `0.0325`, **+65.98**).
- **`ood_2d_reactive_photochem_plume` (Phase B held-out OOD, Gemini 4 Carbon High):** On an unseen coupled reactive PDE, the plain agent suffered stiff-reaction/advection error (`45.20`, error `0.0435`). With the frozen `num_ops` TVD advection + Patankar stiff ODE primitives, it scored **80.82** (error `0.0026`, **+35.63**).

<a id="layers"></a>

## 🧱 The code

The published frozen harness lives in one place: [pollutant-harness/](pollutant-harness/README.md). It is the exact **SHA-256 frozen `harness_v3` snapshot** verified across all 36 `v3.0` episodes (zero benchmark identifiers, zero task constants, zero evaluator coupling).

<a id="semantic-tools"></a>

## 🧰 Tools the agent can call

The frozen toolkit provides **3 CLI entry points + 26 textbook-level functions** in `atmo_kit` (pure `numpy`/`scipy`/`pandas`). Full descriptions are in [docs/SEMANTIC_TOOLS.md](docs/SEMANTIC_TOOLS.md).

| Module / Tool | Role | Key functions / commands |
| --- | --- | --- |
| `handbook.py` | Domain workflow reference | Concise checklist for engines, PBL physics, stiff PDEs & inversions |
| `engine_preflight.py` | Static input & deck checker | Validates AERMOD / MMIF / FLEXPART syntax, paths, timestamps & units |
| `physics_check.py` | Post-run physical verifier | Mass conservation, positivity, bounds, receptor alignment & log-scale diagnostics |
| `atmo_kit.io_engines` | Engine I/O helpers | `parse_aermet_sfc`, `parse_aermet_pfl`, `parse_aermod_plotfile`, `write_aermod_deck`, `check_aermod_logs`, `read_flexpart_partposit`, `audit_flexpart_flxout` |
| `atmo_kit.pbl_ops` | Boundary-layer physics | `wind_from_to_downwind`, `along_cross_wind`, `mo_stability_class`, `mo_wind_profile`, `briggs_plume_rise`, `briggs_rural_sigmas`, `weil_cbl_bigaussian_vertical`, `chamberlain_source_depletion` |
| `atmo_kit.num_ops` | Numerical PDE building blocks | `cfl_substeps`, `tvd_advect_1d`, `thomas_diffuse_1d`, `exact_source_decay`, `patankar_stiff_ode_step` |
| `atmo_kit.inv_ops` | Source attribution | `scale_free_nonneg_invert`, `check_linear_scaling` |

<a id="verification"></a>

## ✅ Checks, and what you need to run it

Verify the frozen harness checksums before any new experiment:

```bash
python3 - <<'EOF'
import hashlib, json, pathlib
root = pathlib.Path("pollutant-harness")
manifest = json.loads((root / "FROZEN_V3_SHA256.json").read_text())["files"]
for rel, exp in sorted(manifest.items()):
    act = hashlib.sha256((root / "tools" / rel).read_bytes()).hexdigest()
    assert act == exp, f"Mismatch: {rel}"
print(f"FREEZE VERIFY PASS: {len(manifest)} files byte-identical.")
EOF
```

- **Works on any Linux, macOS, or WSL machine:** `atmo_kit`, `handbook.py`, `physics_check.py`, `engine_preflight.py`, checksum verification, and all CSV records.
- **Needs your own set-up:** regulatory engine tasks require `AERMOD`, `MMIF/AERMET`, and `FLEXPART-WRF` binaries; running new agent episodes requires your own model access.
- **Not in this repository:** private ground-truth fields, scoring targets, tolerance files, unreleased evaluation prompts, and raw episode directories.

<a id="repository-map"></a>

## 📦 Repository map

| Location | Contents | State |
| --- | --- | --- |
| [walkthrough/](walkthrough/README.md) | 6-page walkthrough PDF (Chinese summary on page 6), workflow, worked runs & checklist | 27 Dec |
| [records/](records/README.md) | Outcomes-only CSVs (`v1` 60-case, `v3.0` 36-ep, `v4` 48-ep), history & known faults | 27 Dec |
| [pollutant-harness/](pollutant-harness/README.md) | Zero-leakage SHA-256 frozen `harness_v3` toolkit snapshot (`atmo_kit` + 3 CLIs) | Frozen 25 Dec |
| [docs/](docs/RESEARCH_GUIDE.md) | [Research guide](docs/RESEARCH_GUIDE.md), [semantic tool reference](docs/SEMANTIC_TOOLS.md), original SVG diagrams | 27 Dec |
| [showcase/](showcase/README.md) | Blender Cycles renders, links to interactive Three.js 3D viewer, MP4 reels & slide deck | Dec 2026 |
| [../climate/README.md](../climate/README.md) | Earlier continuous 15-day Vancouver & Hangzhou SO₂ simulations (when merged into `Climate(Baiming)`) | Nov 2026 |

## 🙌 Attribution

This branch layout and documentation structure closely follow Zituo's `Combustion(Zituo)` branch (26 December 2026), which in turn adapts ideas from [GUAVA's release page](https://github.com/hdacnw/guava-release). All drawings, renders, figures, and benchmark results on this page are original to the Climate &amp; Pollutant Dispersion track.
