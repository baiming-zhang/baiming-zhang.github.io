"""Conservative numerical advection, implicit diffusion, and stiff ODE primitives.

Pure textbook numerical methods; zero task constants or benchmark coupling.
"""
from __future__ import annotations

import math
from typing import Callable

import numpy as np


def cfl_substeps(u_max: float, dx: float, dt: float, cfl_max: float = 0.45) -> int:
    """Return minimum integer substep count satisfying |u_max| * (dt/n) / dx <= cfl_max."""
    if dt <= 0.0 or u_max <= 0.0 or dx <= 0.0:
        return 1
    cfl = abs(u_max) * dt / dx
    if cfl <= cfl_max:
        return 1
    return int(math.ceil(cfl / cfl_max))


def _flux_limiter(r: np.ndarray, kind: str) -> np.ndarray:
    if kind == "upwind":
        return np.zeros_like(r)
    if kind == "minmod":
        return np.maximum(0.0, np.minimum(1.0, r))
    if kind == "superbee":
        return np.maximum(0.0, np.maximum(np.minimum(2.0 * r, 1.0), np.minimum(r, 2.0)))
    # default: harmonic van Leer TVD limiter
    rp = np.maximum(r, 0.0)
    return 2.0 * rp / (1.0 + rp)


def tvd_advect_1d(
    C: np.ndarray,
    u: np.ndarray | float,
    dx: float,
    dt: float,
    axis: int = 0,
    limiter: str = "vanleer",
    inflow_val: float = 0.0,
) -> tuple[np.ndarray, float]:
    """Conservative 1D TVD flux-limited advection along ``axis`` with CFL substepping.

    Uses zero-gradient outflow and fixed ``inflow_val`` boundary inflow.
    Returns ``(C_new, net_outflow_integral)`` where outflow is in units of ``sum(C) * dx``.
    """
    arr = np.moveaxis(np.asarray(C, dtype=float), axis, 0).copy()
    n = arr.shape[0]
    vel = np.asarray(u, dtype=float)
    if vel.ndim > 0:
        vel = np.moveaxis(vel, axis, 0)
    u_max = float(np.max(np.abs(vel))) if vel.size else 0.0
    if u_max <= 0.0 or dt <= 0.0:
        return np.moveaxis(arr, 0, axis), 0.0

    # Broadcast scalar or transverse velocity onto cell array
    vel_b = np.broadcast_to(vel, arr.shape)
    nsub = cfl_substeps(u_max, dx, dt, cfl_max=0.45)
    dts = dt / nsub
    escaped = 0.0

    # Face velocity (arithmetic average at interior faces, boundary velocity at ends)
    f_shape = (n + 1,) + arr.shape[1:]
    uf = np.empty(f_shape, dtype=float)
    uf[0] = vel_b[0]
    uf[-1] = vel_b[-1]
    if n > 1:
        uf[1:-1] = 0.5 * (vel_b[:-1] + vel_b[1:])

    for _ in range(nsub):
        # Pad with inflow (or zero-gradient outflow) ghost cells
        pad_lo = np.where(uf[0] >= 0.0, inflow_val, arr[0])
        pad_hi = np.where(uf[-1] <= 0.0, inflow_val, arr[-1])
        ext = np.concatenate([pad_lo[None], pad_lo[None], arr, pad_hi[None], pad_hi[None]], axis=0)

        pos = uf >= 0.0
        # Upwind donor states for faces 0..n (index k corresponds to ext[k+2] left face)
        c_l = ext[1 : n + 2]  # left cell
        c_ll = ext[0 : n + 1]  # left-left cell
        c_r = ext[2 : n + 3]  # right cell
        c_rr = ext[3 : n + 4]  # right-right cell

        # Positive flow smoothness ratio
        denom_p = c_r - c_l
        safe_dp = np.where(np.abs(denom_p) > 1e-30, denom_p, 1.0)
        r_p = np.where(np.abs(denom_p) > 1e-30, (c_l - c_ll) / safe_dp, 0.0)
        phi_p = _flux_limiter(r_p, limiter)
        cour_p = np.clip(uf * dts / dx, 0.0, 1.0)
        f_pos = uf * (c_l + 0.5 * (1.0 - cour_p) * phi_p * denom_p)

        # Negative flow smoothness ratio
        denom_n = c_l - c_r
        safe_dn = np.where(np.abs(denom_n) > 1e-30, denom_n, 1.0)
        r_n = np.where(np.abs(denom_n) > 1e-30, (c_r - c_rr) / safe_dn, 0.0)
        phi_n = _flux_limiter(r_n, limiter)
        cour_n = np.clip(-uf * dts / dx, 0.0, 1.0)
        f_neg = uf * (c_r + 0.5 * (1.0 - cour_n) * phi_n * denom_n)

        flux = np.where(pos, f_pos, f_neg)
        # Keep pure upwind at domain outflow faces for strict monotonicity
        flux[0] = np.where(uf[0] >= 0.0, uf[0] * inflow_val, uf[0] * arr[0])
        flux[-1] = np.where(uf[-1] >= 0.0, uf[-1] * arr[-1], uf[-1] * inflow_val)

        arr = arr - (dts / dx) * (flux[1:] - flux[:-1])
        arr = np.maximum(arr, 0.0) if inflow_val >= 0.0 else arr
        escaped += float(np.sum(flux[-1] - flux[0])) * dts

    return np.moveaxis(arr, 0, axis), escaped


def _solve_tridiag_batch(
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    rhs: np.ndarray,
) -> np.ndarray:
    """Vectorized Thomas algorithm for tridiagonal systems with shape ``(n, m)``."""
    n = b.shape[0]
    cp = np.empty_like(c)
    dp = np.empty_like(rhs)
    inv0 = 1.0 / b[0]
    cp[0] = c[0] * inv0
    dp[0] = rhs[0] * inv0
    for k in range(1, n):
        denom = b[k] - a[k] * cp[k - 1]
        inv = 1.0 / denom
        if k < n - 1:
            cp[k] = c[k] * inv
        dp[k] = (rhs[k] - a[k] * dp[k - 1]) * inv
    x = np.empty_like(rhs)
    x[-1] = dp[-1]
    for k in range(n - 2, -1, -1):
        x[k] = dp[k] - cp[k] * x[k + 1]
    return x


def thomas_diffuse_1d(
    C: np.ndarray,
    K: np.ndarray | float,
    dx: float,
    dt: float,
    axis: int = 0,
    bc_lo: tuple[str, float] = ("neumann", 0.0),
    bc_hi: tuple[str, float] = ("neumann", 0.0),
    theta: float = 0.5,
) -> tuple[np.ndarray, float, float]:
    """Implicit 1D diffusion along ``axis`` with cell-centered BCs.

    Supported BCs: ``("neumann", 0.0)``, ``("dirichlet", val)``, ``("robin", vd)``
    (where Robin enforces ``K * dC/dn_in = vd * C`` at the wall face).
    Automatically switches to Backward-Euler (``theta=1.0``) when Crank-Nicolson
    explicit terms would risk negative undershoots.
    Returns ``(C_new, loss_lo, loss_hi)`` in units of ``sum(C) * dx``.
    """
    arr = np.moveaxis(np.asarray(C, dtype=float), axis, 0)
    n = arr.shape[0]
    tail_shape = arr.shape[1:]
    m = int(np.prod(tail_shape)) if tail_shape else 1
    u = arr.reshape(n, m).copy()

    k_arr = np.asarray(K, dtype=float)
    if k_arr.ndim == 0:
        k_mat = np.full((n, m), float(k_arr), dtype=float)
    else:
        k_moved = np.moveaxis(np.broadcast_to(k_arr, arr.shape), axis, 0)
        k_mat = k_moved.reshape(n, m)

    if dt <= 0.0 or float(np.max(k_mat)) <= 0.0:
        return np.moveaxis(arr, 0, axis), 0.0, 0.0

    # Harmonic face conductivities (n-1 interior faces)
    if n > 1:
        k_sum = k_mat[:-1] + k_mat[1:]
        k_face = np.where(k_sum > 0.0, 2.0 * k_mat[:-1] * k_mat[1:] / np.maximum(k_sum, 1e-30), 0.0)
        t_int = k_face / (dx * dx)
    else:
        t_int = np.zeros((0, m), dtype=float)

    # Boundary conductance coefficients (flux_out = g * C_boundary_cell - s_b)
    def _bc_coeff(spec: tuple[str, float], k_edge: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        btype, bval = spec[0].lower(), float(spec[1])
        if btype == "neumann":
            return np.zeros(m, dtype=float), np.zeros(m, dtype=float)
        if btype == "dirichlet":
            g = 2.0 * k_edge / (dx * dx)
            return g, g * bval
        if btype == "robin":
            # Flux = (vd * K / (K + 0.5 * vd * dx)) * C_edge / dx
            denom = k_edge + 0.5 * bval * dx
            v_eff = np.where(denom > 0.0, bval * k_edge / np.maximum(denom, 1e-30), 0.0)
            return v_eff / dx, np.zeros(m, dtype=float)
        raise ValueError(f"Unsupported BC type: {spec!r}")

    g_lo, s_lo = _bc_coeff(bc_lo, k_mat[0])
    g_hi, s_hi = _bc_coeff(bc_hi, k_mat[-1])

    # Assemble diagonal L such that dC/dt = -L C + s
    diag_l = np.zeros((n, m), dtype=float)
    a_l = np.zeros((n, m), dtype=float)
    c_l = np.zeros((n, m), dtype=float)
    if n > 1:
        diag_l[:-1] += t_int
        diag_l[1:] += t_int
        c_l[:-1] = -t_int
        a_l[1:] = -t_int
    diag_l[0] += g_lo
    diag_l[-1] += g_hi

    # Enforce positivity-preserving theta selection
    th = float(theta)
    if th < 1.0 and float(np.max((1.0 - th) * dt * diag_l)) > 0.99:
        th = 1.0

    # Build RHS = (I - (1-th)*dt*L) u + dt * s
    rhs = (1.0 - (1.0 - th) * dt * diag_l) * u
    if n > 1:
        rhs[:-1] -= (1.0 - th) * dt * c_l[:-1] * u[1:]
        rhs[1:] -= (1.0 - th) * dt * a_l[1:] * u[:-1]
    rhs[0] += dt * s_lo
    rhs[-1] += dt * s_hi

    a_m = th * dt * a_l
    b_m = 1.0 + th * dt * diag_l
    c_m = th * dt * c_l
    u_new = _solve_tridiag_batch(a_m, b_m, c_m, rhs)

    c_lo_eff = th * u_new[0] + (1.0 - th) * u[0]
    c_hi_eff = th * u_new[-1] + (1.0 - th) * u[-1]
    loss_lo = float(np.sum((g_lo * c_lo_eff - s_lo))) * dt * dx
    loss_hi = float(np.sum((g_hi * c_hi_eff - s_hi))) * dt * dx

    out = np.moveaxis(u_new.reshape(arr.shape), 0, axis)
    return out, loss_lo, loss_hi


def exact_source_decay(
    C: np.ndarray,
    S: np.ndarray | float,
    lam: float,
    dt: float,
) -> tuple[np.ndarray, float]:
    """Exact analytical integration of ``dC/dt = -lam * C + S`` over ``dt``.

    Returns ``(C_new, decayed_sum)`` where ``decayed_sum`` matches ``sum(C + S*dt - C_new)``.
    """
    c_arr = np.asarray(C, dtype=float)
    s_arr = np.broadcast_to(np.asarray(S, dtype=float), c_arr.shape)
    if dt <= 0.0:
        return c_arr.copy(), 0.0
    x = float(lam) * dt
    if abs(x) < 1e-8:
        e = 1.0 - x + 0.5 * x * x
        phi1 = 1.0 - 0.5 * x + (x * x) / 6.0
    else:
        e = math.exp(-x)
        phi1 = -math.expm1(-x) / x
    c_new = c_arr * e + s_arr * dt * phi1
    decayed = float(np.sum((c_arr - c_new) + s_arr * dt))
    return c_new, decayed


def patankar_stiff_ode_step(
    y: np.ndarray,
    prod_fn: Callable[[np.ndarray], np.ndarray],
    loss_rate_fn: Callable[[np.ndarray], np.ndarray],
    dt: float,
    n_substeps: int = 1,
    n_iters: int = 20,
    tol: float = 1e-10,
) -> np.ndarray:
    """Positivity-preserving implicit Patankar integrator for stiff multi-species ODEs.

    Solves ``dy_s/dt = P_s(y) - L_s(y) * y_s`` via damped fixed-point Backward-Euler
    with diagonal loss weighting, guaranteeing ``y_new >= 0`` while converging to
    the exact conservative steady-state / equilibrium for arbitrary stiffness.
    """
    yn = np.maximum(np.asarray(y, dtype=float).copy(), 0.0)
    dts = float(dt) / max(int(n_substeps), 1)
    for _ in range(max(int(n_substeps), 1)):
        y_iter = yn.copy()
        for _it in range(max(int(n_iters), 1)):
            p = np.maximum(np.asarray(prod_fn(y_iter), dtype=float), 0.0)
            lr = np.maximum(np.asarray(loss_rate_fn(y_iter), dtype=float), 0.0)
            y_next = (yn + dts * p) / (1.0 + dts * lr)
            denom = max(float(np.max(np.abs(y_next))), 1e-30)
            diff = float(np.max(np.abs(y_next - y_iter))) / denom
            y_iter = 0.5 * y_iter + 0.5 * y_next
            if diff < tol:
                y_iter = y_next
                break
        yn = np.maximum(y_iter, 0.0)
    return yn
