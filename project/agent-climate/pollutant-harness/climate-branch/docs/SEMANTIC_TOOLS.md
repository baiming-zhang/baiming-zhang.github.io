# Semantic Tool Reference (`pollutant-harness/tools/`)

The frozen `harness_v3` snapshot contains **3 command-line tools** and **26 textbook-level Python functions** organized in `atmo_kit`. It has zero benchmark identifiers, zero task constants, and zero evaluator coupling.

## CLI Entry Points

| Script | Purpose |
| --- | --- |
| `handbook.py` | Prints a concise domain-general guide covering wind conventions, AERMOD/MMIF/FLEXPART checks, PBL scaling, stiff PDE stability, and inverse conditioning. |
| `engine_preflight.py` | Static pre-execution checker for regulatory input decks, meteorology headers, species formatting, coordinates, and missing files before launching a solver. |
| `physics_check.py` | Post-run physical sanity verifier checking finiteness, positivity, mass-balance bounds, receptor coverage, and numerical diagnostics. |

## `atmo_kit` Python API

Import inside any episode script with:

```python
import sys
sys.path.insert(0, "pollutant-harness/tools")
import atmo_kit
print(atmo_kit.quickref())
```

### `io_engines.py` — Regulatory & Lagrangian I/O
- `parse_aermet_sfc`, `parse_aermet_pfl`: Parse surface and profile meteorology files safely.
- `parse_aermod_plotfile`, `write_aermod_deck`, `check_aermod_logs`: Construct decks, scan warnings/fatal errors, and read concentration plotfiles.
- `read_flexpart_partposit`, `audit_flexpart_flxout`, `format_flexpart_species_row`, `write_flexpart_available`: Inspect particle positions, flux outputs, species definitions, and meteorology availability indices.

### `pbl_ops.py` — Planetary Boundary-Layer & Plume Physics
- `wind_from_to_downwind`, `along_cross_wind`: Meteorological FROM-to-TOWARD conversion and downwind/crosswind coordinate rotation.
- `mo_stability_class`, `mo_wind_profile`: Monin-Obukhov stability classification and logarithmic wind profile scaling.
- `briggs_plume_rise`, `briggs_rural_sigmas`, `venkatram_surface_sigmas`: Buoyant plume rise and rural/surface dispersion parameterizations.
- `reflected_gaussian_vertical`, `weil_cbl_bigaussian_vertical`: Reflected Gaussian and convective boundary-layer bi-Gaussian vertical concentration kernels.
- `chamberlain_source_depletion`: First-order dry-deposition source depletion factor.

### `num_ops.py` — Advection-Diffusion & Stiff Chemistry
- `cfl_substeps`: Compute stable Courant-limited substeps.
- `tvd_advect_1d`: Positivity-preserving flux-limited TVD advection operator.
- `thomas_diffuse_1d`: Implicit tridiagonal (Thomas) diffusion solver.
- `exact_source_decay`: Exact exponential integration for linear source/decay terms.
- `patankar_stiff_ode_step`: Positivity-preserving Patankar update for stiff coupled reactive systems.

### `inv_ops.py` — Source Attribution & Conditioning
- `scale_free_nonneg_invert`: Column-scaled non-negative regularized least-squares inversion.
- `check_linear_scaling`: Verifies linear source-receptor scaling and conditioning diagnostics.
