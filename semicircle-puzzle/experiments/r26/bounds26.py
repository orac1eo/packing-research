"""Project translation-invariant integer displacements with checked LP bounds."""

import json
from fractions import Fraction

import numpy as np
from box import LEADER
from prepare import ROOT, grid
from proof import F, instance


def system(frame: int, target: str = LEADER, replay: bool = False):
    cert = json.loads((ROOT / f"r26a_{frame}/cuts.json").read_bytes())
    data = instance(grid(frame), cert, Fraction(target), replay)
    rows = [list(map(int, line.split())) for line in data.splitlines()]
    k = cert["width"]
    a = []
    b = []
    for n, cap, *blocks in rows[15:]:
        row = np.zeros(45, dtype=np.int64)
        for j in range(n):
            i, x, y, t = blocks[4 * j : 4 * j + 4]
            row[3 * i : 3 * i + 3] = x, y, t
        cap += k * sum(abs(int(row[d::3].sum())) for d in (0, 1))
        row[3:5] = 0
        assert row[26] == 0
        a.append(row)
        b.append(cap)
    bounds = np.tile([2 * k, 2 * k, k], 15)
    bounds[[3, 4, 26]] = 0
    return np.array(a), np.array(b), bounds


def encode(a, b, k):
    lines = list(k.reshape(-1, 3).tolist())
    for vector, cap in zip(a, b, strict=True):
        parts = []
        for i, v in enumerate(vector.reshape(-1, 3)):
            if any(v):
                parts.extend([i, *v])
        lines.append([len(parts) // 4, cap, *parts])
    return "".join(" ".join(map(str, row)) + "\n" for row in lines)


def dual_rows(a, b, k):
    """Bound each body's linear poses conditional on the rotation of body 1."""
    from scipy.optimize import linprog

    caps = k.copy()
    caps[5] = 0
    # Leave the anchor angle symbolic. Only round multipliers, never a bound.
    scale = 10**6
    rows = []
    for body in (8, 9, 2, 11, 5, 4, 12, 7, 0, 6, 10, 14, 13, 3):
        j = 3 * body
        for projection in ([1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, -1, 0]):
            if body == 8 and projection[2]:
                continue
            for sign in (-1, 1):
                v = np.zeros(45, dtype=np.int64)
                v[j : j + 3] = np.multiply(projection, sign)
                fit = linprog(-v, a / F, b / F, bounds=list(zip(-caps, caps, strict=True)))
                if not fit.success:
                    continue
                lam = np.rint(np.maximum(-fit.ineqlin.marginals, 0) * scale).astype(object)
                lam = np.array([int(x) for x in lam], dtype=object)
                residual = lam @ a
                rhs = lam @ b
                row = v * F
                row[5] = round(Fraction(residual[5], scale))
                rhs += abs(residual - row.astype(object) * scale) @ k
                cap = int(rhs // scale)
                if cap < abs(row) @ k:
                    rows.append((row, cap))
    return np.vstack([a, *[r for r, _ in rows]]), np.r_[b, [c for _, c in rows]].astype(np.int64)
