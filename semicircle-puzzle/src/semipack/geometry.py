"""Exact geometry for unit semicircles, without polygon approximation.

Conventions match the pinned scorer: a placement is `(x, y, theta)` where
`(x, y)` is the centre of the full unit disk and `theta` (radians) points
toward the curved half.  The closed semicircle is

    S = {p + v : |v| <= 1, v . n >= 0},   n = (cos theta, sin theta).

All lengths are in units of the semicircle radius (1.0).

Pair clearance
--------------
For compact convex sets A and B the signed clearance is

    sd(A, B) = max_{|u|=1} [ min_{a in A} a.u - max_{b in B} b.u ]
             = max_{|u|=1} [ -h_A(-u) - h_B(u) ],

which equals the Euclidean distance when A and B are disjoint, zero when they
touch, and minus the translative penetration depth when their interiors
intersect.  The support function of a unit semicircle is

    h_S(u) = p.u + f(u.n),   f(a) = 1 for a >= 0,  sqrt(1 - a^2) for a < 0.

Writing u = (cos psi, sin psi) and a_k = psi - theta_k, the bracket becomes

    phi(psi) = (p_j - p_i).u - g_i(psi) - g_j(psi),
    g_i = 1 if cos a_i >= 0 else |sin a_i|,
    g_j = 1 if cos a_j <= 0 else |sin a_j|.

It is a piecewise sinusoid in psi.  Its breakpoints are
theta_i +- pi/2, theta_i + pi, theta_j +- pi/2 and theta_j; on each of the six
arcs it has the form |W| cos(psi - gamma) - kappa, so the exact maximum is
obtained by clamping gamma to the arc.  The maximiser psi* is the contact
normal, and the gradient of sd follows from the envelope theorem.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

HALF_PI = math.pi / 2
PI = math.pi
TWO_PI = 2 * math.pi
KINK_TOL = 1e-12  # |sin(psi* - theta_k)| below which psi* is a flat-side kink


class PairTable(NamedTuple):
    """Upper-triangular pair indices (i < j) of n shapes."""

    i: np.ndarray
    j: np.ndarray

    @classmethod
    def upper(cls, n: int) -> PairTable:
        i, j = np.triu_indices(n, 1)
        return cls(i.astype(np.intp), j.astype(np.intp))

    @property
    def count(self) -> int:
        """Number of pairs (len() on a NamedTuple is the field count)."""
        return int(self.i.size)


class PairGradient(NamedTuple):
    """Signed clearance of every pair with one subgradient."""

    sd: np.ndarray  # (M,) signed clearance, >= 0 means no interior overlap
    ux: np.ndarray  # (M,) contact normal x, unit vector pointing from i to j
    uy: np.ndarray  # (M,) contact normal y
    dti: np.ndarray  # (M,) d sd / d theta_i
    dtj: np.ndarray  # (M,) d sd / d theta_j


class Containment(NamedTuple):
    """Farthest distance of every semicircle from a container centre."""

    rho: np.ndarray  # (N,) max_{z in S} |z - c|
    gx: np.ndarray  # (N,) d rho / d p_x
    gy: np.ndarray  # (N,) d rho / d p_y
    gt: np.ndarray  # (N,) d rho / d theta


def pair_clearance(
    P: np.ndarray, TH: np.ndarray, pairs: PairTable, grad: bool = False
) -> np.ndarray | PairGradient:
    """Exact signed clearance for every pair in `pairs`.

    Parameters
    ----------
    P, TH:
        Centres `(N, 2)` and orientations `(N,)`.
    pairs:
        Pair index table.
    grad:
        If True also return the contact normal and angular derivatives.
    """
    I, J = pairs.i, pairs.j
    ti = TH[I]
    tj = TH[J]
    dx = P[J, 0] - P[I, 0]
    dy = P[J, 1] - P[I, 1]
    m = len(I)

    # Breakpoints of the piecewise sinusoid, sorted on the circle.
    b = np.empty((m, 6))
    b[:, 0] = ti + HALF_PI
    b[:, 1] = ti - HALF_PI
    b[:, 2] = ti + PI
    b[:, 3] = tj + HALF_PI
    b[:, 4] = tj - HALF_PI
    b[:, 5] = tj
    b %= TWO_PI
    b.sort(axis=1)
    hi = np.empty_like(b)
    hi[:, :-1] = b[:, 1:]
    hi[:, -1] = b[:, 0] + TWO_PI
    mid = 0.5 * (b + hi)
    half = 0.5 * (hi - b)

    # Which branch of g_i, g_j is active on each arc.
    ci = np.cos(mid - ti[:, None])
    si = np.sin(mid - ti[:, None])
    cj = np.cos(mid - tj[:, None])
    sj = np.sin(mid - tj[:, None])
    front_i = ci >= 0.0
    back_j = cj <= 0.0
    sig_i = np.where(front_i, 0.0, np.sign(si))
    sig_j = np.where(back_j, 0.0, np.sign(sj))
    kap = front_i.astype(np.float64) + back_j

    # phi(psi) = Re[e^{i psi} W] - kappa on each arc, W = |W| e^{-i gamma}.
    rot = -np.sin(TH) - 1j * np.cos(TH)  # exp(-i (theta + pi/2))
    w = (dx - 1j * dy)[:, None] - sig_i * rot[I, None] - sig_j * rot[J, None]
    mag = np.abs(w)
    gam = -np.angle(w)
    dg = (gam - mid + PI) % TWO_PI - PI
    dgc = np.clip(dg, -half, half)
    val = mag * np.cos(dgc - dg) - kap

    rows = np.arange(m)
    if m:
        kbest = np.argmax(val, axis=1)
        sd = val[rows, kbest]
    else:
        kbest = np.zeros(0, dtype=np.intp)
        sd = np.zeros(0)
    if not grad:
        return sd

    psi = mid[rows, kbest] + dgc[rows, kbest]
    ux = np.cos(psi)
    uy = np.sin(psi)
    ai = psi - ti
    aj = psi - tj
    cai = np.cos(ai)
    sai = np.sin(ai)
    caj = np.cos(aj)
    saj = np.sin(aj)

    # Angular derivatives.  Write G_k = d g_k / d psi at psi*.  At an interior
    # maximum d phi / d psi = 0, so the lever arm A = (p_j - p_i) . t(psi*)
    # equals G_i + G_j and d sd / d theta_k = G_k.  A flat side is supported at
    # the kink psi* = theta_j (or theta_i + pi), which is a corner maximum of
    # phi in psi: the maximiser then moves with the shape, d psi* / d theta_k = 1,
    # and the total derivative is A - G_other.  Parallel flat sides are kinked
    # in both angles; the midpoint of the true subdifferential is returned.
    kink_i = (cai < 0.0) & (np.abs(sai) < KINK_TOL)
    kink_j = (caj > 0.0) & (np.abs(saj) < KINK_TOL)
    gi = np.where(cai < 0.0, np.sign(sai) * cai, 0.0)
    gj = np.where(caj > 0.0, np.sign(saj) * caj, 0.0)
    lever = -dx * uy + dy * ux
    dti = np.where(kink_i, lever - gj, gi)
    dtj = np.where(kink_j, lever - gi, gj)
    both = kink_i & kink_j
    if both.any():
        # Rotating either shape about its own centre moves the shared flat
        # segment by the same lever interval: the overlap of the two flat sides
        # measured along t_j from p_i.
        mid_slope = 0.5 * (np.maximum(-1.0, lever - 1.0) + np.minimum(1.0, lever + 1.0))
        dti = np.where(both, mid_slope, dti)
        dtj = np.where(both, mid_slope, dtj)
    return PairGradient(sd, ux, uy, dti, dtj)


def contact_features(
    P: np.ndarray, TH: np.ndarray, pairs: PairTable, tol: float = 1e-6
) -> list[dict[str, object]]:
    """Classify the support features of every near-touching pair.

    Returns one record per pair with clearance <= tol.  `feature_i` and
    `feature_j` are `"arc"` when the support point of that shape lies on its
    curved boundary and `"flat"` when it lies on the diameter; the flat-flat
    case also reports the length of the shared flat overlap.
    """
    g = pair_clearance(P, TH, pairs, grad=True)
    assert isinstance(g, PairGradient)
    I, J = pairs.i, pairs.j
    out: list[dict[str, object]] = []
    for k in np.flatnonzero(g.sd <= tol):
        i, j = int(I[k]), int(J[k])
        psi = math.atan2(float(g.uy[k]), float(g.ux[k]))
        ai = psi - float(TH[i])
        aj = psi - float(TH[j])
        fi = "arc" if math.cos(ai) >= 0.0 else "flat"
        fj = "arc" if math.cos(aj) <= 0.0 else "flat"
        rec: dict[str, object] = {
            "i": i,
            "j": j,
            "clearance": float(g.sd[k]),
            "feature_i": fi,
            "feature_j": fj,
            "normal": [float(g.ux[k]), float(g.uy[k])],
        }
        if fi == "flat" and fj == "flat":
            rec["flat_overlap"] = _flat_overlap_length(P[i], TH[i], P[j], TH[j])
        out.append(rec)
    return out


def _flat_overlap_length(pi: np.ndarray, thi: float, pj: np.ndarray, tj: float) -> float:
    """Length of the common segment of two collinear flat sides (0 if none)."""
    ti = np.array([-math.sin(thi), math.cos(thi)])
    nj = np.array([math.cos(tj), math.sin(tj)])
    if abs(float(ti @ nj)) > 1e-9:
        return 0.0
    ni = np.array([math.cos(thi), math.sin(thi)])
    offset = float((pj - pi) @ ti)
    # Parallel normals and the same supporting line are both required.
    if abs(float((pj - pi) @ ni)) > 1e-9:
        return 0.0
    # Flat sides are p_i + s t and p_j + s' t, s, s' in [-1, 1], t = +- t_i.
    return max(0.0, min(1.0, offset + 1.0) - max(-1.0, offset - 1.0))


def containment(
    P: np.ndarray, TH: np.ndarray, c: np.ndarray, grad: bool = False
) -> np.ndarray | Containment:
    """Farthest distance of each semicircle from the container centre `c`.

    The farthest point of a half disk from c is the arc point in the direction
    p - c when that direction lies in the curved half, otherwise the farther of
    the two diameter endpoints.
    """
    d = P - c
    dist = np.hypot(d[:, 0], d[:, 1])
    nx = np.cos(TH)
    ny = np.sin(TH)
    a = d[:, 0] * nx + d[:, 1] * ny
    b = -d[:, 0] * ny + d[:, 1] * nx
    front = a >= 0.0
    rho = np.where(front, dist + 1.0, np.sqrt(dist * dist + 1.0 + 2.0 * np.abs(b)))
    if not grad:
        return rho
    moved = dist > 0.0
    safe = np.where(moved, dist, 1.0)
    sb = np.sign(b)
    gx = np.where(front, d[:, 0] / safe, (d[:, 0] - sb * ny) / rho)
    gy = np.where(front, d[:, 1] / safe, (d[:, 1] + sb * nx) / rho)
    gx = np.where(moved, gx, 0.0)
    gy = np.where(moved, gy, 0.0)
    gt = np.where(front, 0.0, -a * sb / rho)
    return Containment(rho, gx, gy, gt)


def farthest_points(P: np.ndarray, TH: np.ndarray, c: np.ndarray) -> np.ndarray:
    """The point of each semicircle farthest from `c`, shape `(N, 2)`."""
    d = P - c
    dist = np.hypot(d[:, 0], d[:, 1])
    nx = np.cos(TH)
    ny = np.sin(TH)
    a = d[:, 0] * nx + d[:, 1] * ny
    b = -d[:, 0] * ny + d[:, 1] * nx
    front = a >= 0.0
    safe = np.where(dist > 0.0, dist, 1.0)
    scale = np.where(dist > 0.0, (dist + 1.0) / safe, 0.0)
    arc_pt = c + d * scale[:, None]
    sb = np.sign(b)
    end_pt = P + np.column_stack([-sb * ny, sb * nx])
    return np.where(front[:, None], arc_pt, end_pt)


def endpoints(P: np.ndarray, TH: np.ndarray) -> np.ndarray:
    """The two diameter endpoints of every semicircle, shape `(2N, 2)`."""
    nx = np.cos(TH)
    ny = np.sin(TH)
    e1 = P + np.column_stack([-ny, nx])
    e2 = P - np.column_stack([-ny, nx])
    return np.vstack([e1, e2])


# ---------------------------------------------------------------------------
# Minimum enclosing circle
# ---------------------------------------------------------------------------


def _circle_through(p: tuple[float, float], q: tuple[float, float]) -> tuple[float, float, float]:
    return ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2, math.hypot(p[0] - q[0], p[1] - q[1]) / 2)


def _circle_through3(
    p: tuple[float, float], q: tuple[float, float], r: tuple[float, float]
) -> tuple[float, float, float]:
    d = 2 * (p[0] * (q[1] - r[1]) + q[0] * (r[1] - p[1]) + r[0] * (p[1] - q[1]))
    if abs(d) < 1e-14:
        return max(
            (_circle_through(p, q), _circle_through(p, r), _circle_through(q, r)),
            key=lambda c: c[2],
        )
    p2 = p[0] * p[0] + p[1] * p[1]
    q2 = q[0] * q[0] + q[1] * q[1]
    r2 = r[0] * r[0] + r[1] * r[1]
    ux = (p2 * (q[1] - r[1]) + q2 * (r[1] - p[1]) + r2 * (p[1] - q[1])) / d
    uy = (p2 * (r[0] - q[0]) + q2 * (p[0] - r[0]) + r2 * (q[0] - p[0])) / d
    return (ux, uy, math.hypot(p[0] - ux, p[1] - uy))


def _mec_points(points: np.ndarray, eps: float = 1e-12) -> tuple[float, float, float]:
    """Smallest circle containing a small point set (Welzl's incremental form)."""
    pts = [(float(x), float(y)) for x, y in points]
    n = len(pts)
    if n == 0:
        return (0.0, 0.0, 0.0)
    cx = cy = cr = 0.0
    for i in range(n):
        p = pts[i]
        if math.hypot(p[0] - cx, p[1] - cy) <= cr + eps:
            continue
        cx, cy, cr = p[0], p[1], 0.0
        for j in range(i):
            q = pts[j]
            if math.hypot(q[0] - cx, q[1] - cy) <= cr + eps:
                continue
            cx, cy, cr = _circle_through(p, q)
            for k in range(j):
                r = pts[k]
                if math.hypot(r[0] - cx, r[1] - cy) <= cr + eps:
                    continue
                cx, cy, cr = _circle_through3(p, q, r)
    return (cx, cy, cr)


def min_enclosing_circle(
    P: np.ndarray, TH: np.ndarray, tol: float = 1e-13, max_iter: int = 50
) -> tuple[float, float, float]:
    """Exact minimum enclosing circle of the union of the semicircles.

    Starts from the diameter endpoints and alternates between the exact MEC of
    the current support points and the analytic farthest point of every shape,
    keeping only support points so the point set stays tiny.  Returns
    `(cx, cy, radius)`.
    """
    pts = endpoints(P, TH)
    c = _mec_points(pts)
    for _ in range(max_iter):
        far = farthest_points(P, TH, np.array(c[:2]))
        dist = np.hypot(far[:, 0] - c[0], far[:, 1] - c[1])
        if float(dist.max()) <= c[2] + tol:
            break
        keep = np.hypot(pts[:, 0] - c[0], pts[:, 1] - c[1]) >= c[2] - 1e-12
        pts = np.vstack([pts[keep], far[dist > c[2] + tol]])
        c_new = _mec_points(pts)
        if c_new[2] <= c[2] + 1e-15:
            break
        c = c_new
    return c
