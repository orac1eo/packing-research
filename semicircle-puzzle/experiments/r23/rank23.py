"""Combine orientation banks by displaced fixed-wall cost and flat tilt."""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from corner import FIXED, Corner, np
from projection import BASE, POOL, now_utc, sha256_file, write_report
from run_slices import EXTRA, ROOT

ALT = ROOT / "r18a_alternate/pool.npy"
TARGET = 2.9485269238856113
OUT = ROOT / "r23c_bank"
CORE = [2, 8, 11, 9]
ROWS = [3, 4, 5, 7, 21, 23]


def prices(g, pool):
    p = g.model.state.placements
    t = g.original[1, 2] - pool[:, 0] * 1e-6
    c, s = np.cos(t), np.sin(t)
    R = np.stack((c, -s, s, c), axis=1).reshape(-1, 2, 2)
    origin = g.original
    rounded = np.rint((origin[CORE, :2] - origin[1, :2]) * 1e6 @ R)
    codes = pool[:, 2:6].astype(int)
    offsets = np.stack((codes // 5, codes % 5), axis=2) - 2
    pos = (rounded + offsets) @ R.transpose(0, 2, 1)
    x = np.zeros((len(pool), 15, 3))
    x[:, CORE, :2] = pos - (p[CORE, :2] - p[1, :2]) * 1e6
    angles = ((p[:, 2] - t[:, None] + np.pi) % (2 * np.pi) - np.pi) * 1e6
    x[:, :, 2] = np.rint(angles) - angles
    old = ((origin[9, 2] - t + np.pi) % (2 * np.pi) - np.pi) * 1e6
    x[:, 9, 2] = np.rint(old) + pool[:, 6] - angles[:, 9]
    fixed = 30 + FIXED
    delta = x.reshape(-1, 45)
    h = g.b[fixed] - delta @ g.a[fixed, :45].T + (TARGET - g.model.state.radius) * 1e6
    _, wall = g.translations(h)
    pairs = g.b[ROWS] - delta @ g.a[ROWS, :45].T
    tilt = np.where(angles[:, 3] > angles[:, 0], g.penalties[1][0][1], g.penalties[-1][0][1])
    return wall + pairs @ g.w[ROWS] + tilt * g.w[0]


def main(out):
    out.mkdir()
    files = [
        BASE,
        POOL,
        ALT,
        EXTRA,
        Path("experiments/r23/rank23.py"),
        Path("experiments/r23/corner.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "seed": "deterministic",
            "threads": 1,
            "created_utc": now_utc(),
            "budget_cpu_s": 240,
            "shared": "bank preparation",
            "target": TARGET,
            "sources": {str(p): sha256_file(p) for p in files},
        },
    )
    t, cpu = time.perf_counter(), time.process_time()
    g = Corner(515, 0.0078, 950)
    pool = np.vstack([np.load(p) for p in (POOL, ALT, EXTRA)])
    costs = np.concatenate([prices(g, pool[i : i + 10000]) for i in range(0, len(pool), 10000)])
    order = np.argsort(costs, kind="stable")
    assert np.isfinite(costs).all()
    np.save(out / "pool.npy", pool[order])
    report = {
        "control": int(np.flatnonzero(order == 37611)[0]),
        "input": len(pool),
        "top_100k_sources": np.histogram(order[:100000], [0, 200000, 255478, len(pool)])[
            0
        ].tolist(),
        "pool_sha256": sha256_file(out / "pool.npy"),
        "wall_s": time.perf_counter() - t,
        "cpu_s": time.process_time() - cpu,
    }
    write_report(out / "result.json", report)
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
