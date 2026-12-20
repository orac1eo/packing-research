"""Refit the round 13 radial charges, concentrating rings in the interior."""

import argparse
import time
from pathlib import Path

import numpy as np
from cuts import special
from fit import costs, grid
from scipy.optimize import linprog


def fit(radius: float, count: int, output: Path) -> None:
    start = time.process_time()
    r = np.round((np.arange(count) + 0.5) * 2.26 / count, 6)
    assert not np.any(r == 1)
    x, a = grid(radius, 110, 24)
    u, t = special(radius, r)
    # Include all cutting-line contacts at maximum distance.
    rr = r[r < radius - 1]
    d, v = grid(radius, 200, 76)
    u = np.r_[u, d, np.full(len(rr), radius - 1)]
    t = np.r_[t, v, np.arccos(rr / (radius - 1))]
    bank = costs(u, t, r)
    for step in range(60):
        base = costs(x, a, r)
        lp = linprog(np.ones(len(r)), -base, -np.ones(len(base)), method="highs-ds")
        w = lp.x
        # Refine around all current supporting poses on a contracting mesh.
        active = lp.ineqlin.residual < 1e-6
        step_size = 0.005 * 0.72 ** (step // 2)
        ox, oa = np.meshgrid(np.arange(-2, 3), np.arange(-2, 3))
        v = np.clip(a[active, None] + oa.ravel() * (4 * step_size), 0, np.pi)
        cap = np.sin(np.maximum(v, np.pi / 2))
        limit = np.sqrt(radius**2 - 1 + cap**2) - cap
        d = np.clip(x[active, None] + ox.ravel() * step_size, 1e-8, limit)
        d, v = d.ravel(), v.ravel()
        values = np.r_[bank @ w, costs(d, v, r) @ w]
        ratio = lp.fun / min(values)
        print(step, len(x), lp.fun, ratio, time.process_time() - start, flush=True)
        if lp.fun >= 15 or (step >= 12 and ratio < 14.996) or step == 59:
            break
        p, q = np.r_[u, d], np.r_[t, v]
        key = np.argsort(values)
        tag = (p * 100).astype(int) + 500 * (q * 3).astype(int)
        keep = key[np.unique(tag[key], return_index=True)[1]]
        keep = keep[values[keep] < 0.9999999]
        if not len(keep):
            break
        x, a = np.r_[x[active], p[keep]], np.r_[a[active], q[keep]]
    units = np.rint(w / sum(w) * 10**10).astype(np.int64)
    pairs = np.stack([np.rint(r * 1e6).astype(int), units], axis=1)
    np.savetxt(output, pairs[units > 0], fmt="%d", header=str(round(radius * 1e6)), comments="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("radius", type=float)
    parser.add_argument("count", type=int)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fit(args.radius, args.count, args.output)
