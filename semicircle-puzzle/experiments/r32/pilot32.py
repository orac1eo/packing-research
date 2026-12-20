"""Extend integer grids in neighborhoods of the four square-lattice rotations."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from angles import PACKED, Window, separated
from conflicts import BASE, BEST, TARGET, read, write_report
from free26 import LIFT, THREAD_ENV, begin, checkpoint, verify
from geometric import check_angles
from tilts import chords
from turns import inputs, turn

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file, write_candidate
from semipack.official import score_file

LIMIT = 200000
SOURCE = Path("experiments/r32/pilot32.py")
RADIUS = (0.099, 0.112, 0.125)


class Phase(Window):
    """Reprice both diameter contacts on their discrete relative angles."""

    def __init__(self, p):
        super().__init__(p, 0.000065, "packed")
        self.other = chords(p, 8, 9)

    def extend(self, angle, tilt, target, radius):
        factor = self.rotation(angle)
        if factor is None:
            return np.empty((0, 15, 3)), 0
        raw, rotation, _, U, Q, T, J, wall, norm = factor
        base = np.rint(raw)
        base[3, 2] += tilt
        delta = ((base - raw) @ rotation.T).ravel()
        rhs = self.g.b - self.g.A @ delta
        rhs[30:] += (target - self.g.radius) * 1e6
        # The lift ties the two angle increments within each pair.
        # Each sampled relative angle thus has constant secant correction.
        for i, (a, b) in ((0, self.flat), (21, self.other)):
            rhs[i] = min(b - a @ delta)
        goal = Q.T @ np.r_[self.P @ (self.w * rhs - 0.009), -self.reg * delta]
        bias = rhs - J @ goal
        slack = self.g.dual @ bias[30:]
        order = np.argsort(slack / norm)
        G = np.vstack((J[:30], wall[order]))
        room = np.r_[bias[:30] + 0.004, slack[order] + 0.00035]
        hits, n = separated(T, goal, G, room, radius, LIMIT, PACKED)
        trial = base.ravel() + hits @ U.T @ LIFT.T
        return trial.reshape(-1, 15, 3) / 1e6, n


def schedule(size):
    for j in range(4097):
        for index in range(size):
            for angle in (j, -j) if j else (0,):
                for tilt in (0, 1, -1):
                    yield index, angle, tilt, RADIUS[(index + j) % len(RADIUS)]


def control(out):
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "seed": "deterministic",
            "created_utc": now_utc(),
            "budget_cpu_s": 90,
            "hypothesis": "Recover accepted poses at zero rotation",
            "inputs": {str(f): sha256_file(f) for f in [SOURCE, BASE, PACKED]},
        },
    )
    t, cpu = time.monotonic(), time.process_time()
    p = read(BASE)
    model = Phase(turn(p, 0))
    rows = []
    for radius in RADIUS:
        trials, n = model.extend(0, 0, BEST + 1e-9, radius)
        rows.append(
            {
                "radius": radius,
                "nodes": n,
                "leaves": len(trials),
                "match": any(np.array_equal(q, p) for q in trials),
            }
        )
    write_report(
        out / "result.json",
        {"cases": rows, "cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - t},
    )
    print(rows)


def run(seed, out):
    quarter = seed - 3201
    paths = inputs()
    cfg = {
        "seed": seed,
        "quarter": quarter,
        "threads": THREAD_ENV,
        "budget_s": 135,
        "target": TARGET,
        "radii": RADIUS,
        "limit": LIMIT,
        "sources": list(map(str, paths)),
    }
    scripts = [
        Path("experiments") / f
        for f in (
            "r32/turns.py",
            "r26/free26.py",
            "r27/angles.py",
            "r25/tilts.py",
            "r24/geometric.py",
            "r25/conflicts.py",
        )
    ]
    begin(
        out,
        BASE,
        cfg,
        "Quarter turn extensions",
        "Angular phases permit new center assignments",
        [*paths, SOURCE, PACKED, *scripts],
    )
    t, cpu = time.monotonic(), time.process_time()
    models = [Phase(turn(read(path), quarter)) for path in paths]
    counts = Counter()
    nearest = saved = None
    best = BEST
    with (out / "grid.jsonl").open("w") as log:
        for index, angle, tilt, radius in schedule(len(paths)):
            if time.monotonic() - t >= 132:
                break
            model = models[index]
            trials, n = model.extend(angle, tilt, TARGET, radius)
            counts.update(
                visits=1,
                nodes=n,
                leaves=len(trials),
                limited=int(n >= LIMIT or len(trials) >= 512),
                skipped=int(n == 0),
            )
            for p in trials:
                q, area, repair = check_angles(p, model.g.pairs)
                r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                row = {
                    "source": index,
                    "angle": angle,
                    "tilt": tilt,
                    "radius": r,
                    "max_area": float(area.max()),
                    "repair": repair,
                }
                counts.update(under_leader=int(r < TARGET), area_pass=int(q is not None))
                if q is not None and abs(q[:, 2]).max() <= np.pi:
                    best = checkpoint(out, q, best, counts, log, row)
                elif r < TARGET and (nearest is None or area.max() < nearest["max_area"]):
                    nearest, saved = row, p
            if counts["visits"] % 1000 == 0:
                write_report(
                    out / "progress.json", {"counts": counts, "best": best, "nearest": nearest}
                )
        if saved is not None:
            dst = out / "rejected.json"
            nearest["sha256"] = write_candidate(
                dst, [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in saved]
            )
            verdict = score_file(dst)
            nearest.update(valid=verdict.valid, errors=verdict.errors)
            if verdict.valid:
                best = checkpoint(out, saved, best, counts, log, nearest)
    data = {
        "counts": counts,
        "nearest": nearest,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - t,
    }
    write_report(out / "search.json", data)
    write_report(out / "result.json", verify(out, data))
    print(seed, counts, best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=(0, 3201, 3202, 3203, 3204))
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.seed:
        run(args.seed, args.out)
    else:
        control(args.out)
