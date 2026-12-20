"""Require agreement on shared integer assignments in both projected blocks."""

import argparse
import json
import time
from collections import Counter
from pathlib import Path

from directions import FixedSupport
from nearby import BEST, TARGET, A
from projection import LIMIT, POOL, now_utc, np, sha256_file, subproblem, write_report

FIT_RADIUS = 0.071


def project_keys(g, anchor, target, label):
    tri, centers, rows, rooms, common = subproblem(g, anchor, target, label, with_map=True)
    for z, b in zip(centers, rooms, strict=True):
        hits, n = g.branch(tri, z, rows, b, FIT_RADIUS, LIMIT)
        keys = np.rint(hits[:, : common.shape[1]] @ common.T).astype(int)
        yield set(map(tuple, keys)), (n >= LIMIT or len(hits) == 512)


def main(out):
    out.mkdir()
    t, cpu = time.perf_counter(), time.process_time()
    paths = [
        POOL,
        A / "marker.json",
        A / "control.json",
        Path("experiments/r23/join23.py"),
        Path("experiments/r23/projection.py"),
        Path("experiments/r19/slices.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "hypothesis": "Conditioning on support 5 permits an integer join on the shared variables",
            "seed": "deterministic",
            "threads": 1,
            "budget_cpu_s": 240,
            "shared": "B",
            "radius": FIT_RADIUS,
            "limit": LIMIT,
            "sources": {str(p): sha256_file(p) for p in paths},
        },
    )
    pool = np.load(POOL)
    g = FixedSupport(430, 0.008, 820, 0, 0)
    report = {}
    for name, radius in (("control", BEST), ("marker", TARGET)):
        data = json.loads((A / f"{name}.json").read_bytes())["rows"]
        target = (radius - g.model.state.radius) * 1e6 + 0.0004
        stats = Counter()
        details = []
        for row in data:
            if not row["best"] or row["best"] <= 0:
                continue
            j = row["index"]
            anchor = np.r_[pool[j], row["dx"], row["dy"]]
            groups = [project_keys(g, anchor, target, label) for label in ("AB", "BC")]
            full = g.candidates(anchor, target, FIT_RADIUS, LIMIT, 3)
            for (a, al), (c, cl), (tilt, n, raw, trials) in zip(*groups, full, strict=True):
                both = (al or bool(a)) and (cl or bool(c))
                joint = both and (al or cl or bool(a & c))
                stats.update(
                    tested=1,
                    ab=int(al or bool(a)),
                    bc=int(cl or bool(c)),
                    both=int(both),
                    joined=int(joint),
                    capped=int(al or cl),
                    full=int(raw > 0),
                    corrected=len(trials),
                    lost=int(bool(len(trials)) and not joint),
                )
                details.append(
                    [j, tilt, len(a), al, len(c), cl, len(a & c), joint, raw, len(trials)]
                )
        print(name, stats, flush=True)
        report[name] = stats
        write_report(out / f"{name}.json", details)
    report.update(wall_s=time.perf_counter() - t, cpu_s=time.process_time() - cpu)
    write_report(out / "result.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
