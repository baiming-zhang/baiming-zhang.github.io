"""atmo_kit: Domain-general atmospheric dispersion, PBL physics, numerical PDE,
and source-inversion engineering toolkit.

Strictly textbook-level, zero benchmark identifiers, zero task constants,
and zero evaluator coupling.
"""
from __future__ import annotations

from .io_engines import (
    audit_flexpart_flxout,
    check_aermod_logs,
    format_flexpart_species_row,
    parse_aermet_pfl,
    parse_aermet_sfc,
    parse_aermod_plotfile,
    read_flexpart_partposit,
    write_aermod_deck,
    write_flexpart_available,
)
from .inv_ops import (
    check_linear_scaling,
    scale_free_nonneg_invert,
)
from .num_ops import (
    cfl_substeps,
    exact_source_decay,
    patankar_stiff_ode_step,
    thomas_diffuse_1d,
    tvd_advect_1d,
)
from .pbl_ops import (
    along_cross_wind,
    briggs_plume_rise,
    briggs_rural_sigmas,
    chamberlain_source_depletion,
    mo_stability_class,
    mo_wind_profile,
    reflected_gaussian_vertical,
    venkatram_surface_sigmas,
    weil_cbl_bigaussian_vertical,
    wind_from_to_downwind,
)


def quickref() -> str:
    """Return a concise one-screen API summary of atmo_kit."""
    return (
        "atmo_kit quick reference (import via `sys.path.insert(0, 'tools'); import atmo_kit`):\n"
        "  io_engines: parse_aermet_sfc, parse_aermet_pfl, parse_aermod_plotfile,\n"
        "              write_aermod_deck, check_aermod_logs, read_flexpart_partposit,\n"
        "              audit_flexpart_flxout, format_flexpart_species_row, write_flexpart_available\n"
        "  pbl_ops:    wind_from_to_downwind, along_cross_wind, mo_stability_class,\n"
        "              mo_wind_profile, briggs_plume_rise, briggs_rural_sigmas,\n"
        "              venkatram_surface_sigmas, reflected_gaussian_vertical,\n"
        "              weil_cbl_bigaussian_vertical, chamberlain_source_depletion\n"
        "  num_ops:    cfl_substeps, tvd_advect_1d, thomas_diffuse_1d,\n"
        "              exact_source_decay, patankar_stiff_ode_step\n"
        "  inv_ops:    scale_free_nonneg_invert, check_linear_scaling\n"
    )


__all__ = [
    "quickref",
    "parse_aermet_sfc",
    "parse_aermet_pfl",
    "parse_aermod_plotfile",
    "write_aermod_deck",
    "check_aermod_logs",
    "read_flexpart_partposit",
    "audit_flexpart_flxout",
    "format_flexpart_species_row",
    "write_flexpart_available",
    "wind_from_to_downwind",
    "along_cross_wind",
    "mo_stability_class",
    "mo_wind_profile",
    "briggs_plume_rise",
    "briggs_rural_sigmas",
    "venkatram_surface_sigmas",
    "reflected_gaussian_vertical",
    "weil_cbl_bigaussian_vertical",
    "chamberlain_source_depletion",
    "cfl_substeps",
    "tvd_advect_1d",
    "thomas_diffuse_1d",
    "exact_source_decay",
    "patankar_stiff_ode_step",
    "scale_free_nonneg_invert",
    "check_linear_scaling",
]
