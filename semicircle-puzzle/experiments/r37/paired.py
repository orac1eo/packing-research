"""Rank two completions of exactly the same printed core in a common gauge."""

import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from alternate import CORE, RUNS, A, B, blocks, canonical, lattice, read_state
from corner import PAIRS_OF_WALLS
from extend import BANK as OLD
from extend import Extension
from grid36 import BANK, LEADER, threshold
from r5_area import write_report
from r12_search import INITIAL, dual_bounds
from r13c_stress import analytic_response, constraints, flexes
from search import OFFSETS

from semipack.io import sha256_file

OUT = RUNS / "r37a_pair"
SOURCE = OUT / "cores.npy"
FIXED = [30, 31, 33, 38, 39]
TWOPI = 2 * np.pi


def rotations(angle):
    c, s = np.cos(angle * 1e-6), np.sin(angle * 1e-6)
    return np.stack([c, s, -s, c], axis=-1).reshape(-1, 2, 2)


def printed(rows, bank):
    """Store actual integer coordinates rather than offsets from a rounded origin."""
    ang = bank[:, 0]
    z = rows[CORE, :2] - rows[1, :2]
    xy = np.rint(z @ rotations(ang) * 1e6) + OFFSETS[bank[:, 2:6].astype(int)]
    turn = (rows[9, 2] - rows[1, 2] + ang * 1e-6 + np.pi) % TWOPI - np.pi
    return np.column_stack([ang, xy.reshape(-1, 8), np.rint(turn * 1e6) + bank[:, 6]]).astype(
        np.int32
    )


def penalties(p, a):
    x, y = p[[0, 3]]
    v = np.array([-np.sin(x[2]), np.cos(x[2])]) @ (y[:2] - x[:2])
    phi = ((y[2] - x[2]) % TWOPI - np.pi) * 1e6
    options = {}
    for sign in (-1, 1):
        values = []
        for d in range(sign * 3141593 - 3, sign * 3141593 + 4):
            angle = d - sign * np.pi * 1e6
            error = threshold(phi, v) - threshold(angle, v) - (angle - phi) * a[0, 11]
            values.append((d, error))
        options[sign] = sorted(values, key=lambda t: t[1])
    return options


class Paired(Extension):
    def __init__(self, branch, spread=470, mean=0.0076):
        self.model = lattice(canonical(read_state((A, B)[branch]), branch == 0))
        self.original = self.model.state.placements
        self.a, self.b, self.w, walls, fixed = blocks(self.model)
        self.fixed_pairs = fixed
        self.dual = dual_bounds(self.model)
        _, scale = constraints(self.model, np.zeros(45))
        deriv = analytic_response(self.model, scale, self.w, flexes(self.a))
        self.modes = np.array(deriv["mode_by_variable"])[:-1, :2]
        self.fit_scale = (0.010 / np.array([spread, 0.70 * spread]))[:, None] * self.modes.T
        fit = self.w[:, None] * self.a[:, :45]
        fit[walls + fixed] = 0
        self.fit = np.vstack((fit, self.fit_scale))
        self.N = self.a[walls, 45:47]
        self.inverse = np.linalg.inv(self.N[PAIRS_OF_WALLS])
        self.weights = self.w[walls]
        self.mean = mean
        self.last = None
        self.reductions = 0
        self.pad = np.full(30, 0.002)
        self.pad[fixed] = 0.00035
        self.penalties = penalties(self.original, self.a)
        assert self.model.edges[0].tolist() == [0, 3] and walls == FIXED

    def fixed(self, anchor):
        base, x, D = super().fixed(np.array([anchor[0], 0, 12, 12, 12, 12, 0]))
        delta = anchor[1:9].reshape(4, 2) - (base[CORE, :2] - base[1, :2])
        base[CORE, :2] += delta
        x.reshape(15, 3)[CORE, :2] += delta @ rotations(anchor[0])[0].T
        x[29] += anchor[9] - base[9, 2]
        base[9, 2] = anchor[9]
        return base, x, D

    def price(self, cores):
        p = self.original
        turn = rotations(cores[:, 0].astype(float))
        delta = (
            cores[:, 1:9].reshape(-1, 4, 2) @ turn.transpose(0, 2, 1)
            - (p[CORE, :2] - p[1, :2]) * 1e6
        )
        x = np.zeros((len(cores), 15, 3))
        x[:, CORE, :2] = delta
        raw = ((p[:, 2] + cores[:, 0, None] * 1e-6 + np.pi) % TWOPI - np.pi) * 1e6
        x[:, 9, 2] = cores[:, 9] - raw[:, 9]
        x[:, 8, 2] = np.rint(raw[:, 8]) - raw[:, 8]
        rhs = self.b - x.reshape(len(x), 45) @ self.a[:, :45].T
        pair = rhs[:, self.fixed_pairs]
        _, wall_cost = self.translations(rhs[:, FIXED] + (LEADER - self.model.state.radius) * 1e6)
        price = pair @ self.w[self.fixed_pairs] + wall_cost
        diff = raw[:, 3] - raw[:, 0]
        cost = np.where(diff > 0, self.penalties[1][0][1], self.penalties[-1][0][1])
        return np.where(pair.min(axis=1) < -0.00035, 10, price + cost * self.w[0])


def main():
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        OUT / "manifest.json",
        {
            "method": "Paired integer cores",
            "budget_cpu_s": 120,
            "started": now_utc(),
            "hypothesis": "Repricing both shell completions changes the core ranking.",
            "inputs": {
                str(p): sha256_file(p)
                for p in (A, B, INITIAL, OLD, BANK, Path("experiments/r37/paired.py"))
            },
        },
    )
    models = [Paired(0), Paired(1)]
    left = printed(models[0].original, np.load(BANK))
    right = printed(canonical(read_state(INITIAL), False).placements, np.load(OLD))
    unique = np.unique(np.vstack([left, right]), axis=0)
    price = np.vstack(
        [np.column_stack([g.price(z) for g in models]) for z in np.array_split(unique, 40)]
    )
    score = np.min(price, axis=1)
    ids = np.argsort(score, kind="stable")
    best = unique[ids[:120000]]
    np.save(SOURCE, best)
    report = {
        "union": len(unique),
        "shared": len(left) + len(right) - len(unique),
        "preferred_a": int(sum(price[ids[:120000], 0] < price[ids[:120000], 1])),
        "ranks": [
            int(np.flatnonzero((unique[ids] == a).all(axis=1))[0])
            for a in (right[36445], left[9353], left[1844])
        ],
        "score_quantiles": np.quantile(score, [0, 0.01, 0.1, 0.2, 0.5]).tolist(),
        "sha256": sha256_file(SOURCE),
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    write_report(OUT / "result.json", report)
    print(report)


if __name__ == "__main__":
    main()
