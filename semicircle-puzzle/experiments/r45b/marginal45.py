"""Volume and first moment of the R40 slack model after allowing common translation."""

from itertools import combinations

import numpy as np


def cone(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    """Return the absolute determinant if c is strictly between a and b."""
    rows = np.array([a, b])
    value = abs(np.linalg.det(rows))
    if value < 1e-14 or min(np.linalg.solve(rows.T, c)) <= 0:
        return 0.0
    return value


class Polygon:
    """Translation domain F t <= h and weighted free wall slopes H."""

    def __init__(self, fixed: np.ndarray, free: np.ndarray, dimension: int = 30):
        self.fixed = np.asarray(fixed)
        self.free = np.asarray(free)
        self.dimension = dimension
        self.c = c = -self.free.sum(axis=0)
        self.direction = c / (c @ c)
        self.vertex = np.zeros(len(free))
        for i, j in combinations(range(len(free)), 2):
            volume = cone(free[i], free[j], c)
            self.vertex[[i, j]] += volume
        self.area = float(self.vertex.sum() / 2)
        self.edge = []
        for i, f in enumerate(fixed):
            normal = f / np.linalg.norm(f)
            v = normal[::-1] * (-1, 1)
            if v @ c < 0:
                v = -v
            dot = fixed @ v
            hi, lo = dot > 1e-12, dot < -1e-12
            slope = float(v @ c)
            if slope < 1e-9 or not hi.any():
                raise ValueError("The fixed walls must bound the objective in a generic direction.")
            weight = np.array([cone(normal, row, c) for row in free])
            self.edge.append((f / (f @ f), v, dot, hi, lo, slope, weight, normal @ self.direction))

    def integrate(self, h: np.ndarray, budget: np.ndarray):
        """Use displacements from the best fixed-wall vertex, so max(c·t) is zero.

        Inputs are the remaining fixed-wall slacks and the best free budget.
        Return the relative volume of the one-free and two-free strata and
        the mean weighted free-wall correction before zero-sum projection.
        """
        p, c, free = self.dimension, self.c, self.free
        moved = np.zeros((len(h), 2))
        pinned = np.zeros((len(h), len(free)))
        one = np.zeros(len(h))
        two = np.zeros(len(h))
        budget = np.asarray(budget)
        if np.any(budget <= 0):
            raise ValueError("A positive slack budget is required.")
        for i, (proj, v, dot, hi, lo, slope, weight, area) in enumerate(self.edge):
            # Parametrize the ith supporting line as x + a v with c·v positive.
            x = h[:, i, None] * proj
            remainder = h - x @ self.fixed.T
            upper = (remainder[:, hi] / dot[hi]).min(axis=1)
            lower = np.full_like(upper, -np.inf)
            if lo.any():
                lower = (remainder[:, lo] / dot[lo]).max(axis=1)
            offset = x @ c
            u = np.clip(1 + (offset + slope * upper) / budget, 0, 1)
            l = np.minimum(u, np.maximum(0, 1 + (offset + slope * lower) / budget))
            # Integrals of p S^(p-1) and p S^p over a, normalized by budget^p.
            z = (u**p - l**p) / slope
            zs = p / (p + 1) * (u ** (p + 1) - l ** (p + 1)) * budget / slope
            zt = x * z[:, None] + ((zs - z * (budget + offset)) / slope)[:, None] * v
            one += z * weight.sum()
            two += z * area * self.area
            moved += zt * (weight.sum() + area * self.area)
            # Integrate by parts once more for the first moment of the interior.
            moved -= (area * self.area / p * zs)[:, None] * self.direction
            pinned += (zs / p)[:, None] * (weight + area * self.vertex)
        delta = (moved @ free.T - pinned) / (1 + one + two)[:, None]
        return one, two, delta
