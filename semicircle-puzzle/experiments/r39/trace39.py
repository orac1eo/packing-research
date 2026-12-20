"""Replay the same orientations at progressively tighter radii."""

import time
from pathlib import Path

from _ledger import now_utc
from pilot39 import (
    BEST,
    CPP,
    DRIVER,
    LEADER,
    PILOT,
    RUNS,
    Released,
    relative_core,
    sha256_file,
    write_report,
)

CASES = [(1, 2936721), (0, 3036766), (0, -839511), (1, 2137960)]
TARGETS = [
    2.94852712,
    2.94852708,
    2.94852704,
    2.94852700,
    2.94852696,
    BEST + 1e-9,
    BEST - 1e-10,
    LEADER + 3e-10,
]


def main():
    out = RUNS / "r39d_trace"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 30,
            "method": "Matched orientation replay",
            "hypothesis": "Tightening the radius loses full completions earlier than core alternatives.",
            "targets": TARGETS,
            "cases": CASES,
            "inputs": {
                str(p): sha256_file(p)
                for p in (CPP, DRIVER, PILOT, Path("experiments/r39/trace39.py"))
            },
        },
    )
    records = []
    for branch, angle in CASES:
        g = Released(branch, 310, 0.76, 880)
        for target in TARGETS:
            positions = set()
            finished = set()
            leaves = nodes = caps = unlogged = 0
            for _, n, total, cores, poses in g.explore(angle, target, 0.082, 130000, 2, 1100):
                positions.update(map(tuple, cores[:, :8]))
                finished.update(tuple(relative_core(p)[:8]) for p in poses)
                leaves += len(poses)
                nodes += n
                caps += int(n >= 130000 or len(poses) >= 512)
                unlogged += total - len(cores)
            assert unlogged or finished <= positions
            records.append(
                {
                    "branch": branch,
                    "angle": angle,
                    "target": target,
                    "positions": len(positions),
                    "with_leaves": len(finished),
                    "leaves": leaves,
                    "nodes": nodes,
                    "capped": caps,
                    "unlogged": unlogged,
                }
            )
        print(
            angle,
            [
                (r["positions"], r["with_leaves"], r["leaves"], r["capped"])
                for r in records[-len(TARGETS) :]
            ],
        )
    write_report(
        out / "result.json",
        {
            "records": records,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    main()
