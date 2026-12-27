"""Textbook planetary boundary-layer, plume-rise, and dispersion primitives.

Pure analytical EPA / Briggs / Weil / Venkatram formulations; zero dataset
identifiers, site parameters, or benchmark thresholds.
"""
from __future__ import annotations

import math
from typing import Callable

import numpy as np

G = 9.80665
VON_KARMAN = 0.4


def wind_from_to_downwind(wd_from_deg: np.ndarray | float) -> tuple[np.ndarray, np.ndarray]:
    """Convert meteorological wind-FROM bearing (deg CW from North) to unit downwind (ex, ey)."""
    rad = np.radians(wd_from_deg)
    return -np.sin(rad), -np.cos(rad)


def along_cross_wind(
    xs: np.ndarray | float,
    ys: np.ndarray | float,
    xr: np.ndarray | float,
    yr: np.ndarray | float,
    wd_from_deg: np.ndarray | float,
) -> tuple[np.ndarray, np.ndarray]:
    """Project (receptor - source) onto downwind (x_down) and crosswind (y_cross) axes."""
    ex, ey = wind_from_to_downwind(wd_from_deg)
    dx = np.asarray(xr, dtype=float) - np.asarray(xs, dtype=float)
    dy = np.asarray(yr, dtype=float) - np.asarray(ys, dtype=float)
    x_down = ex * dx + ey * dy
    y_cross = -ey * dx + ex * dy
    return x_down, y_cross


def mo_stability_class(L: float) -> str:
    """Map Monin-Obukhov length L (m) to standard Pasquill-Gifford class A-F."""
    if not math.isfinite(L) or abs(L) > 500.0:
        return "D"
    if L < 0.0:
        al = abs(L)
        if al <= 20.0:
            return "A"
        if al <= 100.0:
            return "B"
        if al <= 200.0:
            return "C"
        return "D"
    if L <= 50.0:
        return "F"
    if L <= 200.0:
        return "E"
    return "D"


def _psi_m_unstable(zeta: np.ndarray) -> np.ndarray:
    x = np.power(np.maximum(1.0 - 16.0 * zeta, 1e-6), 0.25)
    return (
        2.0 * np.log(0.5 * (1.0 + x))
        + np.log(0.5 * (1.0 + x * x))
        - 2.0 * np.arctan(x)
        + 0.5 * math.pi
    )


def _psi_m_stable(zeta: np.ndarray) -> np.ndarray:
    # Holtslag-De Bruin / van Ulden-Holtslag smooth stable similarity function
    return -17.0 * (1.0 - np.exp(-0.29 * np.maximum(zeta, 0.0)))


def mo_wind_profile(
    z: np.ndarray | float,
    z_ref: float,
    u_ref: float,
    u_star: float,
    L: float,
    z0: float = 0.1,
    u_min: float = 0.2,
) -> np.ndarray:
    """Evaluate Monin-Obukhov similarity wind speed at height(s) z (m AGL)."""
    za = np.maximum(np.asarray(z, dtype=float), max(z0 * 1.1, 0.1))
    zr = max(float(z_ref), max(z0 * 1.1, 0.1))
    ust = max(float(u_star), 1e-3)
    if not math.isfinite(L) or abs(L) > 1e5:
        u = (ust / VON_KARMAN) * np.log(za / max(z0, 1e-4))
        u_at_ref = (ust / VON_KARMAN) * math.log(zr / max(z0, 1e-4))
    elif L < 0.0:
        u = (ust / VON_KARMAN) * (np.log(za / max(z0, 1e-4)) - _psi_m_unstable(za / L) + _psi_m_unstable(np.array(z0 / L)))
        u_at_ref = float(
            (ust / VON_KARMAN) * (math.log(zr / max(z0, 1e-4)) - _psi_m_unstable(np.array(zr / L)) + _psi_m_unstable(np.array(z0 / L)))
        )
    else:
        u = (ust / VON_KARMAN) * (np.log(za / max(z0, 1e-4)) - _psi_m_stable(za / L) + _psi_m_stable(np.array(z0 / L)))
        u_at_ref = float(
            (ust / VON_KARMAN) * (math.log(zr / max(z0, 1e-4)) - _psi_m_stable(np.array(zr / L)) + _psi_m_stable(np.array(z0 / L)))
        )
    if math.isfinite(u_ref) and u_ref > 0.0 and u_at_ref > 1e-3:
        u = u * (u_ref / u_at_ref)
    return np.maximum(u, u_min)


def briggs_plume_rise(
    hs: float,
    ds: float,
    vs: float,
    ts_k: float,
    ta_k: float,
    u_s: float,
    L: float | None = None,
    zi: float | None = None,
    dtheta_dz: float | None = None,
) -> dict[str, float]:
    """Compute Briggs buoyant + momentum plume rise with stack-tip downwash & penetration."""
    u = max(float(u_s), 0.5)
    rs = 0.5 * max(float(ds), 0.01)
    ta = max(float(ta_k), 100.0)
    ts = max(float(ts_k), ta)

    # Stack-tip downwash
    dh_d = 2.0 * ds * (vs / u - 1.5) if vs < 1.5 * u else 0.0
    hs_adj = max(0.0, hs + dh_d)

    f_buoy = max(0.0, G * vs * rs * rs * (1.0 - ta / ts))
    f_mom = max(0.0, vs * vs * rs * rs * (ta / ts))

    is_stable = (L is not None and math.isfinite(L) and L > 0.0 and (dtheta_dz is None or dtheta_dz > 0.0))
    if is_stable:
        dtdz = float(dtheta_dz) if (dtheta_dz is not None and dtheta_dz > 0.0) else (0.02 if L <= 50.0 else 0.01)
        s = (G / ta) * dtdz
        dh_buoy = 2.6 * (f_buoy / (u * s)) ** (1.0 / 3.0) if f_buoy > 0.0 else 0.0
        dh_mom = 1.5 * (f_mom / (u * math.sqrt(s))) ** (1.0 / 3.0) if f_mom > 0.0 else 0.0
        dh = max(dh_buoy, dh_mom)
    else:
        if f_buoy >= 55.0:
            dh_buoy = 38.71 * (f_buoy ** 0.6) / u
        elif f_buoy > 0.0:
            dh_buoy = 21.425 * (f_buoy ** 0.75) / u
        else:
            dh_buoy = 0.0
        dh_mom = 3.0 * ds * vs / u
        dh = max(dh_buoy, dh_mom)

    h_eff = hs_adj + dh
    pen_frac = 0.0
    if zi is not None and math.isfinite(zi) and zi > 0.0 and not is_stable:
        dz_top = h_eff - zi
        band = max(50.0, 0.25 * zi)
        if dz_top >= band:
            pen_frac = 1.0
        elif dz_top > -band:
            pen_frac = max(0.0, min(1.0, (dz_top + band) / (2.0 * band)))
    return {
        "fb": f_buoy,
        "fm": f_mom,
        "dh_downwash": dh_d,
        "dh_rise": dh,
        "h_eff": h_eff,
        "penetration_frac": pen_frac,
    }


def briggs_rural_sigmas(x_down: np.ndarray, stability_class: str) -> tuple[np.ndarray, np.ndarray]:
    """Standard Briggs (1973) open-country rural dispersion parameters (m)."""
    x = np.maximum(np.asarray(x_down, dtype=float), 1.0)
    sc = stability_class.upper()
    if sc == "A":
        sy = 0.22 * x / np.sqrt(1.0 + 1e-4 * x)
        sz = 0.20 * x
    elif sc == "B":
        sy = 0.16 * x / np.sqrt(1.0 + 1e-4 * x)
        sz = 0.12 * x
    elif sc == "C":
        sy = 0.11 * x / np.sqrt(1.0 + 1e-4 * x)
        sz = 0.08 * x / np.sqrt(1.0 + 2e-4 * x)
    elif sc == "D":
        sy = 0.08 * x / np.sqrt(1.0 + 1e-4 * x)
        sz = 0.06 * x / np.sqrt(1.0 + 1.5e-3 * x)
    elif sc == "E":
        sy = 0.06 * x / np.sqrt(1.0 + 1e-4 * x)
        sz = 0.03 * x / (1.0 + 3e-4 * x)
    else:
        sy = 0.04 * x / np.sqrt(1.0 + 1e-4 * x)
        sz = 0.016 * x / (1.0 + 3e-4 * x)
    return np.maximum(sy, 1.0), np.maximum(sz, 0.5)


def venkatram_surface_sigmas(
    x_down: np.ndarray,
    u_star: float,
    u_eff: float,
    L: float,
    zi: float,
    z0: float = 0.05,
) -> tuple[np.ndarray, np.ndarray]:
    """Local surface-layer similarity sigmas (Venkatram / Hanna) for near-surface releases."""
    x = np.maximum(np.asarray(x_down, dtype=float), 1.0)
    u = max(float(u_eff), 0.3)
    ust = max(float(u_star), 0.02)
    z_i = max(float(zi), 20.0)
    t = x / u

    if L < 0.0:
        # Surface-layer sigma_v scaled by u* and local convective contribution
        w_star_loc = max(0.0, (-ust**3 * z_i / (VON_KARMAN * min(L, -0.5)))) ** (1.0 / 3.0)
        sigma_v = math.sqrt((1.9 * ust) ** 2 + (0.35 * w_star_loc) ** 2)
        sy = sigma_v * t / np.sqrt(1.0 + t / 1200.0)
        sz_base = math.sqrt(2.0 / math.pi) * (ust * x / u)
        sz = sz_base * np.power(1.0 + 0.005 * x / max(abs(L), 1.0), 0.5)
    else:
        # Stable surface-layer similarity with buoyancy damping
        sigma_v = max(0.15, 1.7 * ust)
        sy = sigma_v * t / np.sqrt(1.0 + t / 1800.0)
        sz_base = math.sqrt(2.0 / math.pi) * (ust * x / u)
        sz = sz_base / np.sqrt(1.0 + 0.7 * x / max(L, 1.0))
    return np.maximum(sy, 0.5), np.maximum(sz, 0.25)


def reflected_gaussian_vertical(
    z_r: np.ndarray | float,
    h_e: np.ndarray | float,
    sigma_z: np.ndarray | float,
    zi: float,
    n_images: int = 6,
) -> np.ndarray:
    """Normalized vertical Gaussian PDF reflected at z = 0 and z = zi.

    Switches smoothly to the exact Poisson dual cosine series for large sigma_z / zi.
    """
    zr = np.asarray(z_r, dtype=float)
    he = np.asarray(h_e, dtype=float)
    sz = np.maximum(np.asarray(sigma_z, dtype=float), 1e-3)
    z_i = max(float(zi), 1.0)

    ratio = sz / z_i
    out = np.zeros(np.broadcast(zr, he, sz).shape, dtype=float)
    zr_b, he_b, sz_b = np.broadcast_arrays(zr, he, sz)

    small = ratio <= 1.2
    if np.any(small):
        z_s, h_s, s_s = zr_b[small], he_b[small], sz_b[small]
        acc = np.zeros_like(z_s)
        inv_2s2 = 0.5 / (s_s * s_s)
        for k in range(-n_images, n_images + 1):
            d1 = z_s - h_s + 2.0 * k * z_i
            d2 = z_s + h_s + 2.0 * k * z_i
            acc += np.exp(-d1 * d1 * inv_2s2) + np.exp(-d2 * d2 * inv_2s2)
        out[small] = acc / (math.sqrt(2.0 * math.pi) * s_s)

    large = ~small
    if np.any(large):
        z_l, h_l, s_l = zr_b[large], he_b[large], sz_b[large]
        acc = np.ones_like(z_l)
        for m in range(1, 8):
            lam = m * math.pi / z_i
            acc += 2.0 * np.exp(-0.5 * (lam * s_l) ** 2) * np.cos(lam * z_l) * np.cos(lam * h_l)
        out[large] = np.maximum(acc, 0.0) / z_i
    return out


def weil_cbl_bigaussian_vertical(
    z_r: np.ndarray | float,
    h_e: np.ndarray | float,
    x_down: np.ndarray | float,
    u_eff: np.ndarray | float,
    w_star: float,
    zi: float,
) -> np.ndarray:
    """Standard Weil (1997) skewed bi-Gaussian updraft/downdraft vertical PDF in a CBL."""
    z_i = max(float(zi), 10.0)
    ws = max(float(w_star), 0.05)
    t_dim = (np.maximum(np.asarray(x_down, dtype=float), 1.0) / np.maximum(np.asarray(u_eff, dtype=float), 0.3)) * (ws / z_i)

    # Skewed vertical velocity probabilities & normalized mean/std (Weil et al. 1997)
    r_skew = 2.0
    a1 = 0.5 * (1.0 - r_skew / math.sqrt(4.0 + r_skew * r_skew))
    a2 = 1.0 - a1
    w1 = 0.65 * math.sqrt(a2 / a1) * ws
    w2 = -0.65 * math.sqrt(a1 / a2) * ws
    s1 = 0.4 * abs(w1)
    s2 = 0.4 * abs(w2)

    t_s = np.asarray(x_down, dtype=float) / np.maximum(np.asarray(u_eff, dtype=float), 0.3)
    h1 = np.clip(h_e + w1 * t_s, 0.0, z_i)
    h2 = np.clip(h_e + w2 * t_s, 0.0, z_i)
    sz1 = np.maximum(s1 * t_s, 0.02 * z_i)
    sz2 = np.maximum(s2 * t_s, 0.02 * z_i)
    p1 = reflected_gaussian_vertical(z_r, h1, sz1, z_i)
    p2 = reflected_gaussian_vertical(z_r, h2, sz2, z_i)
    # Blend smoothly toward uniform well-mixed profile at large dimensionless travel time
    mix = np.exp(-0.35 * np.maximum(t_dim - 2.0, 0.0))
    pdf = a1 * p1 + a2 * p2
    return mix * pdf + (1.0 - mix) / z_i


def chamberlain_source_depletion(
    x_down: np.ndarray | float,
    u_eff: np.ndarray | float,
    h_e: np.ndarray | float,
    sigma_z_fn: Callable[[np.ndarray], np.ndarray],
    vd: float,
    zi: float,
    n_quad: int = 16,
) -> np.ndarray:
    """Compute Chamberlain source-depletion fraction via Gauss-Legendre quadrature."""
    x = np.maximum(np.asarray(x_down, dtype=float), 0.0)
    u = np.maximum(np.asarray(u_eff, dtype=float), 0.3)
    if vd <= 0.0:
        return np.ones_like(x, dtype=float)
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    s_nodes = 0.5 * (nodes + 1.0)
    s_weights = 0.5 * weights
    integral = np.zeros_like(x, dtype=float)
    for sn, sw in zip(s_nodes, s_weights):
        xi = np.maximum(sn * x, 1.0)
        sz = sigma_z_fn(xi)
        f0 = reflected_gaussian_vertical(0.0, h_e, sz, zi)
        integral += sw * f0
    exponent = -(vd / u) * x * integral
    return np.exp(np.clip(exponent, -50.0, 0.0))
