"""Measure every leaf in a fixed prefix before checking the remaining walls."""

import argparse
import time
from collections import Counter
from pathlib import Path

import free26
import numpy as np
from _ledger import now_utc
from free26 import (
    BEST,
    TARGET,
    ContactPatches,
    Released,
    min_enclosing_circle,
    read,
    sha256_file,
    source,
    write_report,
)


class Direct(Released):
    def __init__(self, p, reg):
        super().__init__(p, reg)
        self.angle = 0
        self.tilt = 0

    def check(self, hits):
        angle = self.angle
        c, s = np.cos(angle * 1e-6), np.sin(angle * 1e-6)
        base = self.g.p * 1e6
        base[:, :2] = base[:, :2] @ np.array([[c, s], [-s, c]])
        base[:, 2] += angle
        base = np.rint(base)
        base[3, 2] += self.tilt
        rows = (base.ravel() + hits @ self.U.T @ free26.LIFT.T).reshape(-1, 15, 3) / 1e6
        for p in rows:
            r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
            areas = ContactPatches(p, self.g.pairs, 1e-7).areas(p)
            self.records.append(
                {
                    "angle": angle,
                    "tilt": self.tilt,
                    "radius": r,
                    "area": float(areas.max()),
                    "bad": np.flatnonzero(areas > 1e-6).tolist(),
                }
            )
            if r < BEST and areas.max() <= 1e-6:
                write_report(self.out / f"survivor_{len(self.records)}.json", p.tolist())


def main(frame, out):
    out.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "frame": frame,
            "visits": 4500,
            "budget_cpu_s": 30,
            "shared": "r26c preparation",
            "hypothesis": "Wall projections can discard small enclosing circles",
            "files": {
                str(f): sha256_file(f)
                for f in (
                    Path(__file__).resolve().relative_to(Path.cwd()),
                    Path(free26.__file__).resolve().relative_to(Path.cwd()),
                    source(frame),
                )
            },
        },
    )
    model = Direct(read(source(frame)), 0.00014)
    model.out = out
    model.records = []
    inner = free26.enumerate_ball

    def observe(*args):
        h, n = inner(*args)
        if len(h):
            model.check(h)
        return h, n

    free26.enumerate_ball = observe
    counts = Counter()
    try:
        for i in range(4500):
            if time.process_time() - cpu > 29:
                break
            step = (i + 1) // 2 * (-1 if i % 2 else 1)
            model.angle = step // 3
            model.tilt = [0, -1, 1][step % 3]
            q, n, h = model.search(
                model.angle, model.tilt, TARGET, [0.082, 0.100, 0.116][(i // 6) % 3], 180000, 0.010
            )
            counts.update(visits=1, leaves=h, nodes=n, wall_pass=len(q) if q is not None else 0)
    finally:
        free26.enumerate_ball = inner
    assert counts["leaves"] == len(model.records)
    write_report(
        out / "result.json",
        {
            "counts": counts,
            "cases": model.records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    print(frame, counts, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("frame", type=int)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.frame, args.out)
