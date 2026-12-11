"""Penalty and augmented-Lagrangian energies for the packing problem.

State vector layout.  The container centre is fixed at the origin, which is a
pure gauge choice (translation of all shapes and of the container):

    x = [px_0..px_{N-1}, py_0..py_{N-1}, theta_0..theta_{N-1}, R]

Constraint residuals, all required to be <= 0:

    c_pair[i, j] = margin - sd_ij          (pair clearance)
    c_cont[i]    = rho_i - R               (containment in the circle)

The augmented Lagrangian is

    F(x) = R + (mu / 2) * sum_k [ max(0, lam_k + c_k)^2 - lam_k^2 ],

with multipliers lam_k >= 0.  With lam = 0 it is the plain quadratic penalty.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from .geometry import PairTable, containment, pair_clearance

N_SHAPES = 15


def unpack(x: np.ndarray, n: int = N_SHAPES) -> tuple[np.ndarray, np.ndarray, float]:
    """Split a state vector into centres `(N, 2)`, angles `(N,)` and radius."""
    P = np.column_stack([x[:n], x[n : 2 * n]])
    TH = x[2 * n : 3 * n]
    return P, TH, float(x[3 * n])


def pack(P: np.ndarray, TH: np.ndarray, R: float) -> np.ndarray:
    """Assemble a state vector from centres, angles and radius."""
    return np.concatenate([P[:, 0], P[:, 1], TH, [R]])


class Residuals(NamedTuple):
    """Constraint residuals and the pieces needed for one gradient."""

    c_pair: np.ndarray  # (M,) margin - sd
    c_cont: np.ndarray  # (N,) rho - R
    ux: np.ndarray
    uy: np.ndarray
    dti: np.ndarray
    dtj: np.ndarray
    gx: np.ndarray
    gy: np.ndarray
    gt: np.ndarray


def residuals(
    x: np.ndarray, pairs: PairTable, margin: float | np.ndarray, n: int = N_SHAPES
) -> Residuals:
    """Evaluate all constraint residuals and their derivative data."""
    P, TH, R = unpack(x, n)
    g = pair_clearance(P, TH, pairs, grad=True)
    con = containment(P, TH, np.zeros(2), grad=True)
    return Residuals(
        margin - g.sd,
        con.rho - R,
        g.ux,
        g.uy,
        g.dti,
        g.dtj,
        con.gx,
        con.gy,
        con.gt,
    )


def augmented_lagrangian_numpy(
    x: np.ndarray,
    pairs: PairTable,
    mu: float,
    lam_pair: np.ndarray,
    lam_cont: np.ndarray,
    margin: float | np.ndarray,
    n: int = N_SHAPES,
) -> tuple[float, np.ndarray]:
    """Augmented-Lagrangian objective and gradient (multipliers >= 0)."""
    r = residuals(x, pairs, margin, n)
    yp = np.maximum(0.0, lam_pair + r.c_pair)
    yc = np.maximum(0.0, lam_cont + r.c_cont)
    I, J = pairs.i, pairs.j
    value = float(
        x[3 * n]
        + 0.5 * mu * (np.dot(yp, yp) - np.dot(lam_pair, lam_pair))
        + 0.5 * mu * (np.dot(yc, yc) - np.dot(lam_cont, lam_cont))
    )
    g = np.zeros_like(x)
    # d c_pair / d p_i = +u, d c_pair / d p_j = -u.
    g[:n] = mu * (np.bincount(I, weights=yp * r.ux, minlength=n) - np.bincount(J, weights=yp * r.ux, minlength=n))
    g[n : 2 * n] = mu * (
        np.bincount(I, weights=yp * r.uy, minlength=n) - np.bincount(J, weights=yp * r.uy, minlength=n)
    )
    # d c_pair / d theta_k = -d sd / d theta_k.
    g[2 * n : 3 * n] = -mu * (
        np.bincount(I, weights=yp * r.dti, minlength=n) + np.bincount(J, weights=yp * r.dtj, minlength=n)
    )
    g[:n] += mu * yc * r.gx
    g[n : 2 * n] += mu * yc * r.gy
    g[2 * n : 3 * n] += mu * yc * r.gt
    g[3 * n] = 1.0 - mu * float(yc.sum())
    return value, g


def max_violation(x: np.ndarray, pairs: PairTable, margin: float | np.ndarray, n: int = N_SHAPES) -> float:
    """Largest constraint residual (positive means infeasible)."""
    r = residuals(x, pairs, margin, n)
    return float(max(r.c_pair.max(initial=-np.inf), r.c_cont.max(initial=-np.inf)))
