# Research Guide: Preparing a New Atmospheric Dispersion Study

This guide explains how to set up a clean, leak-safe atmospheric dispersion or inverse source-attribution task using the frozen `pollutant-harness/` toolkit.

## 1. Choose the Right Modeling Paradigm

| Task class | Typical physics | Primary `atmo_kit` module |
| --- | --- | --- |
| Regulatory stack / area plume (`AERMOD`, `MMIF/AERMET`) | Monin-Obukhov similarity, dry/wet deposition, urban/rural dispersion | `io_engines`, `pbl_ops` |
| Lagrangian particle transport (`FLEXPART-WRF`) | Turbulent puff/particle trajectories, species mass accounting | `io_engines` |
| Coupled advection-diffusion / reactive PDE | Stiff chemistry, terrain-following grids, sharp plume gradients | `num_ops` |
| Multi-stack or time-varying source inversion | Ill-posed linear/nonlinear attribution with non-negativity | `inv_ops` |

## 2. Keep Evaluation Honest and Leak-Safe

1. **Separate actor inputs from reference fields.** Keep ground-truth concentrations, tolerances, and scoring scripts outside the actor's working directory.
2. **Freeze the harness before held-out OOD runs.** Verify `pollutant-harness/FROZEN_V3_SHA256.json` byte-for-byte before launching any unseen test split.
3. **Prefer single-shot blind submission.** Allow at most one official submission per episode (`max_submissions = 1`) and return no numeric ground-truth error to the agent.
4. **Use continuous error × efficiency scoring.** Avoid binary pass/fail saturation; reward lower MSE alongside lower token and wall-clock cost.
5. **Audit transcripts.** Scan tool calls for any path reads outside the episode workspace (`0` forbidden reads required).

## 3. Recommended Five-Layer Loop

1. **Interpret and clarify:** Confirm units (`g/s`, `μg/m³`, `ppb`), meteorological wind convention (FROM vs TOWARD), averaging window, and coordinate origin.
2. **Design and construct:** Assemble the engine deck, PDE discretization, or source-receptor matrix using textbook formulas from `handbook.py` and `atmo_kit`.
3. **Review and admit:** Run `engine_preflight.py` before invoking heavy solvers; verify CFL/stiffness stability and receptor alignment.
4. **Execute and check:** Run the simulation and pass outputs through `physics_check.py` (non-negativity, mass conservation, finite values, physical bounds).
5. **Diagnose and revise:** When a check fails or residuals spike in a regime (e.g., nocturnal inversion or morning fumigation), fix the specific physical or numerical defect and re-check.
