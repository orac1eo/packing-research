"""Angle freedom at the two contacts of body 8 in the R35 branch gauges."""

import argparse
import json
import shlex
import sys
import time
from pathlib import Path

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from audit45 import pose
from paired import RUNS, A, B, sha256_file, write_report
from pilot41 import SUPPORT, Shell
from r5_area import polygon

from semipack.geometry import PairTable, pair_clearance

HERE = Path("experiments/r47b")
SOURCE = RUNS / "r46b_supports/result.json"
PROJECTED = [RUNS / f"r43c_scan{k}/projected.npy" for k in range(2)]
OUTPUT = RUNS / "r47b_controls"
MICRO = 1e6


def begin(out, hypothesis, budget, files, **kw):
    files = [
        HERE / "angle47.py",
        A,
        B,
        HERE.parent / "r41/batch41.py",
        HERE.parent / "r24/geometric.py",
        HERE.parent / "r43/filter43.py",
        *files,
    ]
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "hypothesis": hypothesis,
            "budget_cpu_s": budget,
            "threads": 1,
            "seed": "deterministic",
            "target": SUPPORT,
            "scorer_commit": SCORER_COMMIT,
            "solver_revision": solver_digest(),
            "command": shlex.join([".venv/bin/python", *sys.argv]),
            "inputs": {str(p): sha256_file(p) for p in files},
            **kw,
        },
    )
    return time.monotonic(), time.process_time()


def finish(out, start, **kw):
    write_report(
        out / "result.json",
        {**kw, "cpu_s": time.process_time() - start[1], "wall_s": time.monotonic() - start[0]},
    )


def wrap(t):
    return (t + np.pi) % (2 * np.pi) - np.pi


def local(p):
    normal = np.array([np.cos(p[9, 2]), np.sin(p[9, 2])])
    delta = p[8, :2] - p[9, :2]
    h = delta @ normal * MICRO
    u = delta @ (normal[::-1] * [-1, 1])
    angle = wrap(p[8, 2] - p[9, 2] - np.pi) * MICRO
    return np.array([h, u, angle])


def neighbors(p):
    table = PairTable.upper(15)
    d = pair_clearance(p[:, :2], p[:, 2], table)
    ix = (table.i == 8) | (table.j == 8)
    return {
        int(i + j - 8): float(v) for i, j, v in zip(table.i[ix], table.j[ix], d[ix], strict=True)
    }


def true_areas(p, offsets):
    one, nine = polygon(p[1]), polygon(p[9])
    eight = p[8].copy()
    y = []
    for j in offsets:
        eight[2] = (np.rint(p[8, 2] * MICRO) + j) / MICRO
        assert abs(eight[2]) < np.pi
        s = polygon(eight)
        y.append([s.intersection(one).area, s.intersection(nine).area])
    return np.array(y) * MICRO


def main(out):
    controls = json.loads(SOURCE.read_bytes())["cases"]
    start = begin(
        out,
        "At least one control allows a signed body 8 angle shift exceeding three microradians.",
        60,
        [SOURCE, *[Path(q["path"]) for q in controls]],
        offsets=[-12, 12],
    )
    records = []
    for k in range(2):
        g = Shell(k)
        p = g.original
        print(k, "reference", local(p), neighbors(p), flush=True)
        print("fixed slopes", g.a[g.fixed_pairs, 26], g.a[g.fixed_pairs, 29], flush=True)
        details = []
        offsets = np.arange(-12, 13)
        for q in controls:
            if q["branch"] != k:
                continue
            z = pose(Path(q["path"]))
            nominal = round(wrap(z[1, 2] + p[8, 2]) * MICRO)
            printed = int(round(z[8, 2] * MICRO) - nominal)
            z[8, 2] = nominal / MICRO
            areas = true_areas(z, offsets)
            good = offsets[(areas <= 1).all(axis=1)]
            print(
                q["path"], local(z), printed, good, areas[:, 0].min(), areas[:, 0].max(), flush=True
            )
            details.append(
                {
                    "path": q["path"],
                    "local": local(z).tolist(),
                    "printed_shift": printed,
                    "shifts": good.tolist(),
                    "areas": areas.tolist(),
                }
            )
        records.append(
            {
                "branch": k,
                "neighbors": neighbors(p),
                "local": local(p).tolist(),
                "slopes8": g.a[g.fixed_pairs, 26].tolist(),
                "cases": details,
            }
        )
    finish(out, start, records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUTPUT)
    main(parser.parse_args().out)
