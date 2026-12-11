"""Local optimisation: penalty relaxation and augmented-Lagrangian polishing.

Both stages minimise the augmented Lagrangian of :mod:`semipack.model` with
L-BFGS.  The relaxation stage uses zero multipliers and a rising penalty
weight, which lets overlapping shapes pass through each other while the
container radius shrinks; the polishing stage updates the multipliers until
every constraint holds at the requested margin.

When the compiled kernel is available both stages run in C
(:mod:`semipack.fast`); the SciPy implementations below are the reference.
"""

from __future__ import annotations

from functools import partial
from typing import NamedTuple

import numpy as np
from scipy.optimize import minimize

from . import fast
from .fast import augmented_lagrangian
from .geometry import PairTable, containment, min_enclosing_circle, pair_clearance
from .model import N_SHAPES, pack, residuals, unpack

RELAX_SCHEDULE: tuple[float, ...] = (1.0, 10.0, 100.0, 1000.0)


class RelaxResult(NamedTuple):
    """Outcome of a local optimisation."""

    x: np.ndarray  # state vector, container centre at the origin
    radius: float  # exact minimum-enclosing-circle radius of the state
    center: tuple[float, float]
    min_clearance: float  # smallest pair clearance (negative means overlap)
    violation: float  # largest constraint residual at the requested margin
    evaluations: int
    polished: bool


def _lbfgs_scipy(fun, x0: np.ndarray, maxiter: int, gtol: float = 1e-9):
    res = minimize(
        fun,
        x0,
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": maxiter, "maxfun": 3 * maxiter + 100, "ftol": 0.0, "gtol": gtol, "maxcor": 20},
    )
    return res.x, int(res.nfev)


def recenter(x: np.ndarray, n: int = N_SHAPES) -> np.ndarray:
    """Translate the state so that the exact MEC centre is the origin."""
    P, TH, _ = unpack(x, n)
    cx, cy, _ = min_enclosing_circle(P, TH)
    P = P - np.array([cx, cy])
    rho = containment(P, TH, np.zeros(2))
    return pack(P, TH, float(rho.max()))


def evaluate(x: np.ndarray, pairs: PairTable, margin: float, n: int = N_SHAPES) -> RelaxResult:
    """Exact radius, clearance and constraint violation of a state."""
    P, TH, _ = unpack(x, n)
    cx, cy, radius = min_enclosing_circle(P, TH)
    sd = pair_clearance(P, TH, pairs)
    r = residuals(x, pairs, margin, n)
    violation = float(max(r.c_pair.max(), r.c_cont.max()))
    return RelaxResult(x, float(radius), (float(cx), float(cy)), float(sd.min()), violation, 0, False)


def soft_relax_scipy(
    x0: np.ndarray,
    pairs: PairTable,
    margin: float,
    schedule: tuple[float, ...] = RELAX_SCHEDULE,
    maxiter: int = 100,
    n: int = N_SHAPES,
) -> tuple[np.ndarray, int]:
    """Quadratic-penalty relaxation with SciPy's L-BFGS-B."""
    zeros_p = np.zeros(pairs.count)
    zeros_c = np.zeros(n)
    x = x0
    total = 0
    for mu in schedule:
        fun = partial(
            augmented_lagrangian, pairs=pairs, mu=mu, lam_pair=zeros_p, lam_cont=zeros_c, margin=margin, n=n
        )
        x, nfev = _lbfgs_scipy(fun, x, maxiter)
        total += nfev
    return x, total


def al_polish_scipy(
    x0: np.ndarray,
    pairs: PairTable,
    margin: float,
    mu: float = 1e4,
    outer: int = 8,
    maxiter: int = 200,
    tol: float = 1e-9,
    n: int = N_SHAPES,
) -> tuple[np.ndarray, int]:
    """Augmented-Lagrangian polishing with SciPy's L-BFGS-B."""
    lam_pair = np.zeros(pairs.count)
    lam_cont = np.zeros(n)
    x = x0
    total = 0
    for _ in range(outer):
        fun = partial(
            augmented_lagrangian, pairs=pairs, mu=mu, lam_pair=lam_pair, lam_cont=lam_cont, margin=margin, n=n
        )
        x, nfev = _lbfgs_scipy(fun, x, maxiter, gtol=1e-11)
        total += nfev
        r = residuals(x, pairs, margin, n)
        lam_pair = np.maximum(0.0, lam_pair + r.c_pair)
        lam_cont = np.maximum(0.0, lam_cont + r.c_cont)
        if max(float(r.c_pair.max()), float(r.c_cont.max())) <= tol:
            break
    return x, total


def soft_relax(
    x0: np.ndarray,
    pairs: PairTable,
    margin: float,
    schedule: tuple[float, ...] = RELAX_SCHEDULE,
    maxiter: int = 100,
    n: int = N_SHAPES,
    backend: str = "auto",
) -> tuple[np.ndarray, int]:
    """Quadratic-penalty relaxation with a rising penalty weight."""
    if backend != "scipy" and n == N_SHAPES and fast.load_kernel() is not None:
        return fast.soft_relax_c(x0, schedule, maxiter, margin)
    return soft_relax_scipy(x0, pairs, margin, schedule, maxiter, n)


def al_polish(
    x0: np.ndarray,
    pairs: PairTable,
    margin: float,
    mu: float = 1e4,
    outer: int = 8,
    maxiter: int = 200,
    tol: float = 1e-9,
    n: int = N_SHAPES,
    backend: str = "auto",
) -> tuple[np.ndarray, int]:
    """Augmented-Lagrangian polishing to feasibility at the requested margin."""
    if backend != "scipy" and n == N_SHAPES and fast.load_kernel() is not None:
        return fast.al_polish_c(x0, mu, outer, maxiter, margin, tol)
    return al_polish_scipy(x0, pairs, margin, mu, outer, maxiter, tol, n)


def local_minimum(
    x0: np.ndarray,
    pairs: PairTable,
    margin: float = 2e-6,
    polish: bool = True,
    n: int = N_SHAPES,
    backend: str = "auto",
) -> RelaxResult:
    """Relax a state to a nearby local minimum and optionally polish it."""
    x, nfev = soft_relax(x0, pairs, margin, n=n, backend=backend)
    polished = False
    if polish:
        x, extra = al_polish(x, pairs, margin, n=n, backend=backend)
        nfev += extra
        x = recenter(x, n)
        polished = True
    out = evaluate(x, pairs, margin, n)
    return out._replace(evaluations=nfev, polished=polished)
