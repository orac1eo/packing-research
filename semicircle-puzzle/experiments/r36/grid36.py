"""Extend the alternate core with a branch-specific opposed-diameter model."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from alternate import OUT, A, blocks, canonical, dual_bounds, lattice, read_state
from corner import PAIRS_OF_WALLS
from extend import PACKED, Extension
from geometric import check_angles
from pilot28 import order
from r5_area import write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r13c_stress import analytic_response, constraints, flexes

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file

LEADER = 2.9485269238856113
BEST = 2.948526931599013
BASE = Path("solutions/round15_official.json")
BANK = OUT / "pool.npy"


def threshold(phi: float, v: float) -> float:
    """Penetration giving unit integrated area in micro-units for either sign of v."""
    width = 2 - abs(v)
    if abs(phi) * width**2 <= 2:
        return 1 / width - phi * v / 2
    return np.sqrt(2 * abs(phi)) - abs(phi) * width / 2 - phi * v / 2


class Alternate(Extension):
    def __init__(self, spread, mean, padding):
        self.model = lattice(canonical(read_state(A), True))
        self.original = self.model.state.placements
        self.a, self.b, self.w, walls, fixed = blocks(self.model)
        self.dual = dual_bounds(self.model)
        _, scale = constraints(self.model, np.zeros(45))
        deriv = analytic_response(self.model, scale, self.w, flexes(self.a))
        self.modes = np.array(deriv["mode_by_variable"])[:-1, :2]
        self.fit_scale = (0.010 / np.array([spread, 0.7 * spread]))[:, None] * self.modes.T
        fit = self.w[:, None] * self.a[:, :45]
        fit[walls + fixed] = 0
        self.fit = np.vstack((fit, self.fit_scale))
        self.N = self.a[walls, 45:47]
        self.inverse = np.linalg.inv(self.N[PAIRS_OF_WALLS])
        self.weights = self.w[walls]
        self.mean = mean
        self.last = None
        self.reductions = 0
        self.pad = np.full(30, padding)
        self.pad[fixed] = 0.001
        self.pad[0] = 0.001
        assert self.model.edges[0].tolist() == [0, 3]
        assert walls == [30, 31, 33, 38, 39]
        p, q = self.original[[0, 3]]
        v = np.array([-np.sin(p[2]), np.cos(p[2])]) @ (q[:2] - p[:2])
        phi = ((q[2] - p[2]) % (2 * np.pi) - np.pi) * 1e6
        self.penalties = {}
        for sign in [-1, 1]:

            def cost(d, sign=sign):
                angle = d - sign * np.pi * 1e6
                return threshold(phi, v) - threshold(angle, v) - (angle - phi) * self.a[0, 11]

            options = [(d, cost(d)) for d in range(sign * 3141593 - 3, sign * 3141593 + 4)]
            self.penalties[sign] = sorted(options, key=lambda x: x[1])


def run(seed: int, out: Path):
    control = seed == 3600
    target = 2.94852706 if control else BEST + 1e-10
    cfg = {
        "seed": seed,
        "budget_s": 55 if control else 240,
        "target": target,
        "bank_sha256": sha256_file(BANK),
        "settings": [380, 0.0074, 0.005],
        "radius": 0.077,
        "part": max(0, seed - 3601),
        "workers": 6,
        "tilts": 2,
        "block": 36000,
        "limit": 120000,
    }
    if seed >= 3611:
        target = 2.948526962
        cfg.update(
            budget_s=180,
            target=target,
            settings=[250, 0.008, 0.0018],
            radius=0.080,
            part=seed - 3611,
            workers=4,
            block=16000,
            tilts=3,
        )
    begin(
        out,
        BASE,
        cfg,
        "Alternate graph extension",
        "The alternate graph admits a better printed grid.",
        [
            Path(__file__),
            A,
            PACKED,
            Path("experiments/r36/alternate.py"),
            Path("experiments/r28/extend.py"),
        ],
    )
    start, cpu = time.perf_counter(), time.process_time()
    pool = np.load(BANK)
    g = Alternate(*cfg["settings"])
    counts = Counter()
    best = BEST
    alternate_best = np.inf
    closest = None
    with (out / "grid.jsonl").open("w") as log:
        for idx in order(pool, cfg["part"], cfg["workers"], cfg["block"]):
            if time.perf_counter() - start > cfg["budget_s"] - 2:
                break
            counts["frames"] += 1
            for branch, n, h, trials in g.candidates(
                pool[idx], target, cfg["radius"], cfg["limit"], cfg["tilts"], 950
            ):
                counts.update(nodes=n, leaves=h, capped=int(n >= cfg["limit"] or h >= 512))
                for p in trials:
                    if np.max(abs(p[:, 2])) > np.pi:
                        continue
                    q, areas, change = check_angles(p, g.model.pairs)
                    r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                    counts.update(area_pass=int(q is not None), below_leader=int(r < LEADER))
                    info = {
                        "index": int(idx),
                        "branch": branch,
                        "angle8": change,
                        "mec": r,
                        "max_area": max(areas),
                        "bad": np.flatnonzero(areas > 1e-6).tolist(),
                    }
                    if r < target and (closest is None or max(areas) < closest["max_area"]):
                        closest = info
                    if q is not None and (r < alternate_best or r < best + 1e-9):
                        alternate_best = min(alternate_best, r)
                        best = checkpoint(out, q, best, counts, log, info)
            if counts["frames"] % 1000 == 1:
                write_report(
                    out / "progress.json", {"counts": counts, "best": best, "nearest": closest}
                )
            if control and counts["checked"]:
                break
    search = {
        "counts": counts,
        "nearest": closest,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "penalties": g.penalties,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - start,
    }
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(seed, counts, best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[*range(3600, 3607), *range(3611, 3615)])
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.seed, args.output)
