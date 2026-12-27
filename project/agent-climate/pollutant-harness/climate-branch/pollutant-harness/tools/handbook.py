#!/usr/bin/env python3
"""General atmospheric dispersion and numerical modeling reference handbook.

Textbook-level engineering principles only; contains no dataset identifiers,
site-specific settings, verifier thresholds, or task-specific recipes.

Usage:
    python3 tools/handbook.py --topic list
    python3 tools/handbook.py --topic aermod
"""
from __future__ import annotations

import argparse

TOPICS: dict[str, str] = {
    "aermod": """\
AERMOD Regulatory Dispersion Modeling Guide
-------------------------------------------
1. Pathway block structure:
   Standard input decks contain five ordered pathways:
     CO STARTING ... CO FINISHED   (control options and averaging period)
     SO STARTING ... SO FINISHED   (source locations, parameters, emissions)
     RE STARTING ... RE FINISHED   (receptor coordinates and elevations)
     ME STARTING ... ME FINISHED   (meteorological files, station IDs, dates)
     OU STARTING ... OU FINISHED   (output requests and formatting)
   Comment lines begin with '**'. Check that every block opens and closes once.

2. Regulatory defaults vs non-default options:
   - The DFAULT keyword restricts runs to standard EPA regulatory algorithms.
   - Non-default physical parameterizations such as gas/particle dry or wet
     depletion and deposition require the ALPHA option on CO MODELOPT rather
     than DFAULT. Consult the AERMOD User's Guide for keyword compatibility.
   - For deposition runs, verify seasonal and land-use category tables have
     the required integer counts and valid category indices, and confirm
     physical units on diffusivity, reactivity, and Henry's law constants.
   - Separating concentration and deposition output types (or checking combined
     output tags) prevents silent overwrite or column confusion.

3. Meteorology and datum consistency:
   - Confirm SURFFILE and PROFFILE exist and span the entire STARTEND window.
   - Match SURFDATA and UAIRDATA station identifiers and years against the
     surface file header and records.
   - Match PROFBASE elevation and units to the station datum used when the
     meteorological profile was prepared.

4. Output formatting and log inspection:
   - Use OU FILEFORM EXP for machine-readable scientific notation when values
     span multiple orders of magnitude, preventing fixed-width overflow.
   - Always inspect the error/message file after execution for fatal E-codes
     and unexpected warnings (W-codes), and verify units (e.g., concentration
     in ug/m^3 vs deposition flux/accumulation in g/m^2).
""",
    "met_pipeline": """\
Mesoscale-to-AERMET Meteorological Pipeline Guide
-------------------------------------------------
1. Timezone sign conventions:
   - Mesoscale meteorological preprocessors and WRF-based tools generally use
     standard UTC offsets (negative west of Greenwich, positive east).
   - AERMET UPPERAIR LOCATION follows the historical west-positive convention
     when converting UTC soundings to local standard time (LST).
   - When an upstream preprocessor already writes onsite/prognostic records in
     LST, avoid applying the UTC-to-LST shift a second time.
   - Physical sanity check: on clear-sky days, upward sensible heat flux in
     the final surface file should peak near local solar noon. A large shift
     of the diurnal peak indicates a timezone sign or double-shift error.

2. Vertical grid and cloud/mixing-height consistency:
   - Interface heights (layer tops) must be strictly positive and monotonic.
   - Selected layer indices must remain within the defined layer range.
   - Confirm START/STOP timestamps fall completely inside the available input
     meteorology files.

3. Fixed-width formats and missing-data sentinels:
   - Pair every READ block in meteorological preprocessing decks with a
     matching FORMAT block whose Fortran field count and types align with the
     listed variables.
   - Confirm onsite/profile height counts match the declared profile columns.
   - Inspect Stage message logs for fatal errors and verify that missing-data
     sentinel codes do not leak into active simulation hours.
""",
    "lagrangian": """\
Lagrangian Particle Dispersion Modeling Guide
---------------------------------------------
1. Input structure and spatial domain:
   - Maintain the required ordered sections (paths, command options, age
     classes, output grid, receptors, releases).
   - Confirm horizontal output grid bounds, grid spacing, and strictly
     positive, monotonically increasing vertical output heights.
   - Confirm every release lies within the driving meteorological domain with
     valid time window (start <= end), heights (0 <= z1 <= z2), positive mass,
     and positive particle count.

2. Species definitions and input file matching:
   - Fixed-width species tables require exact column alignment (including
     padded species names); even a one-space shift can cause misreads.
   - Verify deposition flags and sentinel values match the model version's
     documentation (negative sentinels commonly disable constant deposition).
   - Verify every timestamp in the meteorological availability index matches
     the actual file timestamp on disk, and ensure required land-use / surface
     lookup tables are present in the run directory.

3. Conservation and unit verification:
   - Always check global mass conservation across airborne particles, dry
     deposition, wet deposition, and domain outflow relative to total released
     mass before reporting fluxes or totals.
   - Cross-check NetCDF unit metadata attributes against dimensional mass
     conservation, as unit labels can occasionally differ from stored values.
""",
    "eulerian_pde": """\
Eulerian Advection-Diffusion-Reaction PDE Guide
-----------------------------------------------
1. Terrain-following coordinates and conservation:
   - In sigma = z - h(x, y) coordinates, account for terrain metric terms in
     vertical diffusivity and effective vertical velocity so flat-field
     uniform states remain undisturbed over topography.
   - Use conservative flux-form divergence on cell faces to preserve integral
     mass accuracy across non-uniform winds and terrain slopes.

2. Positivity-preserving advection at high Peclet number:
   - Centered differences become dispersive and produce negative
     concentrations when cell Peclet number exceeds 2.
   - Use upwind or TVD flux-limited advection schemes (e.g., minmod, van Leer,
     or superbee-family limiters) to maintain monotonicity and strict
     positivity while retaining higher-order accuracy in smooth regions.

3. Stability, operator splitting, and stiff terms:
   - Enforce CFL stability limits for explicit advection substeps, and combine
     transport, diffusion, reaction, and source operators with symmetric
     Strang splitting when second-order temporal accuracy is needed.
   - Integrate stiff vertical diffusion, stiff chemical kinetics, or fast
     first-order decay implicitly (or analytically for closed subsystems) so
     solutions stay positive and stable regardless of timestep stiffness.

4. Boundary conditions and step-wise mass budget:
   - Apply boundary fluxes consistently with the cell-centered discretization
     (robin deposition at the surface, zero diffusive flux at model top, and
     explicit tracking of lateral inflow/outflow).
   - Accumulate all boundary, deposition, decay/reaction, and source terms
     each substep to verify total mass closure and non-negativity.
""",
    "pbl_physics": """\
Planetary Boundary Layer and Plume Physics Guide
------------------------------------------------
1. Buoyant plume rise and capping inversions:
   - Always convert ambient and stack-gas temperatures strictly to Kelvin
     before computing buoyancy flux, momentum flux, or stability parameters.
   - Account for stack-tip downwash when stack exit velocity is low relative
     to wind speed at stack height.
   - Distinguish convective/neutral plume rise from stable stratified rise
     (governed by Brunt-Vaisala frequency). When a rising plume approaches a
     capping inversion height z_i, model partial penetration rather than
     all-or-nothing reflection or escape.

2. Boundary-layer regimes (elevated vs near-surface):
   - Elevated buoyant plumes in a convective boundary layer experience skewed
     updraft/downdraft turbulence scaling with convective velocity w*.
   - Near-surface non-buoyant releases are governed primarily by local
     surface-layer Monin-Obukhov similarity (u*, sigma_v, L) rather than
     deep bulk convective turbulence; mixing those regimes can severely bias
     ground-level concentrations.
   - Under stable stratification (L > 0), vertical turbulent mixing is damped
     by buoyancy; apply physical floors on wind speed and diffusivity to avoid
     calm-wind singularities and include multiple ground/lid reflections.

3. Wind-direction conventions and diagnostics:
   - Meteorological wind direction reports the compass bearing the wind blows
     FROM (clockwise from North). The unit downwind transport vector is:
       ex = -sin(radians(wd_from)),  ey = -cos(radians(wd_from))
     Wrap angles consistently across 0/360 degrees and verify peak downwind
     plume alignment geometrically.
   - Evaluate model skill with complementary metrics (bias, scatter, fraction
     within a factor of two, and upper-tail quantiles) because matching the
     mean alone can hide regime-specific mixing errors.
""",
    "source_inversion": """\
General Atmospheric Source Inversion Guide
------------------------------------------
1. Forward linearity and coordinate conventions:
   - Under fixed meteorology and linear transport, receptor concentrations
     depend linearly on source strengths (C = G q + noise), where each column
     of G represents the unit-emission forward footprint of one source.
   - Keep coordinate projections and meteorological wind-FROM to downwind
     vector conversions strictly consistent so predictions are invariant under
     translation and rigid rotation of the combined station/source frame.

2. Physical constraints and below-detection observations:
   - Emission rates are physically non-negative (q >= 0). Active-set
     non-negative solvers naturally allow inactive sources to reach zero;
     avoid artificial strictly positive lower bounds that inject spurious mass.
   - When sensor records exhibit multiplicative errors or below-detection
     floors (or missing dropouts), account for the error distribution and
     censored/missing data properly rather than naively fitting raw zeros.

3. Scale-free parameterization and basic invariances:
   - Non-dimensionalize decision variables using characteristic data scales
     (derived from observed concentration magnitudes and forward operator
     norms). Avoid hardcoded absolute bounds or fixed starting guesses.
   - As basic physical sanity checks, verify that scaling inputs/observations
     scales inferred linear strengths proportionally, zero/background-only
     inputs return near-zero emissions, and rotating wind directions together
     with spatial coordinates leaves inferred strengths invariant.
""",
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="General atmospheric dispersion and numerical modeling handbook"
    )
    parser.add_argument(
        "--topic",
        required=True,
        choices=(*sorted(TOPICS.keys()), "list"),
        help="Reference topic to display (or 'list')",
    )
    args = parser.parse_args(argv)

    if args.topic == "list":
        print("Available handbook topics:")
        for key in sorted(TOPICS):
            first_line = TOPICS[key].splitlines()[0]
            print(f"  - {key}: {first_line}")
        return 0

    print(TOPICS[args.topic], end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
