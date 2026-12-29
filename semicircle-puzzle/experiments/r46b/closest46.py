"""Check if the fixed walls already prohibit a tight center displacement cap."""

import argparse
import json
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from paired import RUNS, write_report
from pilot41 import SUPPORT, Shell, input_bank
from support46 import FIX, HERE, SCALE, declare, intersections, row_radii, support_rows


def distance(p, o, r):
    """Nearest feasible center of five disks relative to the reference center."""
    v = o - p
    wall = p + v * (r / np.linalg.norm(v, axis=1))[:, None]
    vertices = [
        intersections(p[[a, b]][None], r[[a, b]])[0] for a, b in combinations(range(len(r)), 2)
    ]
    points = np.vstack([o, wall, *vertices])
    good = (np.linalg.norm(points[:, None] - p, axis=2) <= r + 1e-8).all(axis=1)
    return float(np.linalg.norm(points[good] - o, axis=1).min())


def main(out: Path):
    source = RUNS / "r46b_double/result.json"
    declare(
        out,
        "Check the minimum center shift imposed by the five fixed walls",
        "Every sampled core lacking both types of support in the broad band requires more than 0.75 steps of center motion.",
        [HERE / "closest46.py", source, input_bank(0), input_bank(1)],
        25,
        threshold=SUPPORT,
    )
    start, cpu = time.monotonic(), time.process_time()
    tests = json.loads(source.read_bytes())["records"]
    entries = []
    for k in range(2):
        g = Shell(k)
        bank = np.load(input_bank(k))
        r = SUPPORT * SCALE - row_radii()[FIX]
        for x in tests:
            if x["branch"] != k:
                continue
            j = x["core_index"]
            p, o = support_rows(g, bank[[j]])
            d = distance(p[0, FIX], o[0], r)
            missing = x["one_fixed"][0] + x["two_fixed"][0] == 0
            entries.append({"branch": k, "row": j, "closest": d, "absent": missing})
            if missing or d > 0.75:
                print(entries[-1])
    write_report(
        out / "result.json",
        {
            "records": entries,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r46b_closest")
    main(parser.parse_args().out)
