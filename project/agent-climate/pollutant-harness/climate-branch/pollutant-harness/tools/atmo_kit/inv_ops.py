"""Scale-free non-negative source inversion and invariance testing primitives.

Pure textbook optimization utilities; zero case names or benchmark constants.
"""
from __future__ import annotations

import math
from typing import Any, Callable

import numpy as np
from scipy.optimize import minimize, nnls
from scipy.special import log_ndtr


def scale_free_nonneg_invert(
    G: np.ndarray,
    y: np.ndarray,
    floor: float | None = None,
    log_noise: bool = False,
    reg: float = 0.0,
) -> dict[str, Any]:
    """Solve ``y ~ G q`` subject to ``q >= 0`` in a strictly scale-invariant way.

    Automatically filters non-finite (e.g., NaN dropout) observation rows and
    normalizes optimization variables by a data-derived characteristic scale so
    scaling ``y`` by any positive constant ``c`` scales ``q`` by ``c``.
    """
    g_mat = np.asarray(G, dtype=float)
    y_vec = np.asarray(y, dtype=float).reshape(-1)
    if g_mat.ndim != 2 or g_mat.shape[0] != y_vec.size:
        raise ValueError(f"Shape mismatch: G={g_mat.shape}, y={y_vec.shape}")

    valid = np.isfinite(y_vec) & np.all(np.isfinite(g_mat), axis=1)
    gv = g_mat[valid]
    yv = y_vec[valid]
    n_obs, n_src = gv.shape
    if n_obs == 0 or n_src == 0:
        return {"q": np.zeros(n_src, dtype=float), "n_valid": int(n_obs), "method": "empty"}

    # Handle zero / below-floor observations cleanly
    y_pos = yv[yv > (floor if (floor is not None and floor > 0.0) else 0.0)]
    if y_pos.size == 0 or float(np.max(yv)) <= 0.0:
        return {"q": np.zeros(n_src, dtype=float), "n_valid": int(n_obs), "method": "zero_signal"}

    # Characteristic data-derived column scaling (strictly invariant to scaling y by c > 0)
    y_scale = float(np.median(y_pos))
    col_norms = np.linalg.norm(gv, axis=0) / math.sqrt(max(n_obs, 1))
    g_scale = np.where(col_norms > 1e-30, col_norms, 1.0)
    q_scale = y_scale / g_scale

    if not log_noise:
        g_norm = gv * (q_scale[None, :] / y_scale)
        y_norm = yv / y_scale
        if reg > 0.0:
            aug_g = np.vstack([g_norm, math.sqrt(reg) * np.eye(n_src)])
            aug_y = np.concatenate([y_norm, np.zeros(n_src)])
            theta, _ = nnls(aug_g, aug_y)
        else:
            theta, _ = nnls(g_norm, y_norm)
        q_hat = theta * q_scale
        return {
            "q": q_hat,
            "n_valid": int(n_obs),
            "method": "scale_free_nnls",
            "q_scale": q_scale,
        }

    # Log-space non-negative maximum likelihood (handles optional left-censoring floor)
    g_norm = gv * (q_scale[None, :] / y_scale)
    y_norm = yv / y_scale
    fl_norm = (float(floor) / y_scale) if (floor is not None and floor > 0.0) else 0.0
    unc = y_norm > fl_norm if fl_norm > 0.0 else (y_norm > 0.0)
    cen = ~unc
    log_y = np.log(np.maximum(y_norm[unc], 1e-30))
    log_fl = math.log(max(fl_norm, 1e-30)) if np.any(cen) else -100.0
    eps = 1e-12

    # Warm start from dimensionless NNLS
    theta0, _ = nnls(g_norm, np.maximum(y_norm, 0.0))

    def _nll(params: np.ndarray) -> float:
        theta = np.maximum(params[:n_src], 0.0)
        sigma = max(math.exp(float(params[n_src])), 0.02)
        pred = g_norm @ theta + eps
        loss = 0.0
        if np.any(unc):
            resid = (log_y - np.log(pred[unc])) / sigma
            loss += float(np.sum(math.log(sigma) + 0.5 * resid * resid))
        if np.any(cen):
            z = (log_fl - np.log(pred[cen])) / sigma
            loss += float(-np.sum(log_ndtr(z)))
        if reg > 0.0:
            loss += 0.5 * reg * float(np.sum(theta * theta))
        return loss

    bounds = [(0.0, None)] * n_src + [(math.log(0.02), math.log(3.0))]
    x0 = np.concatenate([theta0, [math.log(0.15)]])
    res = minimize(_nll, x0=x0, method="L-BFGS-B", bounds=bounds)
    theta_hat = np.maximum(res.x[:n_src], 0.0)
    q_hat = theta_hat * q_scale
    return {
        "q": q_hat,
        "sigma_log": float(math.exp(res.x[n_src])),
        "n_valid": int(n_obs),
        "n_censored": int(np.sum(cen)),
        "success": bool(res.success),
        "method": "scale_free_log_mle",
    }


def check_linear_scaling(
    solve_fn: Callable[[float], np.ndarray],
    scale_factor: float = 2.0,
) -> dict[str, float]:
    """Generic user-parameterized linearity check comparing ``solve_fn(scale)`` vs ``scale * solve_fn(1.0)``."""
    base = np.asarray(solve_fn(1.0), dtype=float)
    pert = np.asarray(solve_fn(float(scale_factor)), dtype=float)
    denom = float(np.linalg.norm(base * scale_factor))
    rel_err = float(np.linalg.norm(pert - base * scale_factor) / max(denom, 1e-30))
    return {"scale_factor": float(scale_factor), "rel_linearity_err": rel_err}
