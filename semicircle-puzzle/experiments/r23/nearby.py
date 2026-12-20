"""Visit a strip of alternative supports in the frames from the radius diagnostic."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from corner import Corner, np
from projection import POOL, now_utc, sha256_file, write_report
from rank23 import ROOT, TARGET

A = ROOT / "r23a_radius/ranking"
BEST = 2.948526931599013
WIDTH = 175


def strip(base: np.ndarray, radius: float) -> tuple[np.ndarray, np.ndarray]:
    """Return offsets for which 5 lies just inside a disk through 2 and 11."""
    p, q, r = base[[2, 5, 11], :2]
    mid = (p + r) / 2
    v = (r - p) / 2
    normal = np.array([-v[1], v[0]])
    rho = (radius - 1) * 1e6
    height = np.sqrt(rho**2 / (v @ v) - 1)
    center = mid - np.copysign(height, mid @ normal) * normal
    rel = q - center
    i = int(abs(rel[0]) > abs(rel[1]))
    j = 1 - i
    t = np.arange(-WIDTH, WIDTH + 1)
    y = np.copysign(np.sqrt(rho**2 - (rel[i] + t) ** 2), rel[j]) - rel[j]
    offset = np.zeros((len(t), 2))
    offset[:, i] = t
    offset[:, j] = np.floor(y) if rel[j] > 0 else np.ceil(y)
    left = rho - np.linalg.norm(rel + offset, axis=1)
    return offset, left


def main(out):
    out.mkdir()
    files = [A / "marker.json", A / "control.json", POOL, Path("experiments/r23/nearby.py")]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 240,
            "shared": "bank preparation",
            "threads": 1,
            "sources": {str(p): sha256_file(p) for p in files},
            "width": WIDTH,
            "radius": BEST,
            "target": TARGET,
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    marker, control = [json.loads(f.read_bytes())["rows"] for f in files[:2]]
    bank = np.load(POOL)
    solver = Corner(670, 0.0077, 1120)
    fixed = []
    ids = []
    strips = []
    for row in sorted(marker + control, key=lambda r: -(r["best"] or -np.inf)):
        j = row["index"]
        anchor = bank[j]
        fixed.append(np.r_[anchor, row["dx"], row["dy"]])
        if j in ids:
            continue
        ids.append(j)
        base = solver.fixed(anchor)[0]
        offsets, slack = strip(base, BEST)
        keep = (slack > 0.00001) & (slack < 0.15)
        for pos, cost in zip(offsets[keep], slack[keep], strict=True):
            strips.append(
                (anchor[1] + 0.00018 * np.linalg.norm(pos) + 0.08 * cost, np.r_[anchor, pos])
            )
    fixed.extend(v for _, v in sorted(strips, key=lambda p: p[0]))
    fixed = np.array(fixed)
    fixed = fixed[np.sort(np.unique(fixed, axis=0, return_index=True)[1])]
    np.save(out / "fixed.npy", fixed)
    np.save(out / "free.npy", bank[ids])
    report = {
        "frames": len(ids),
        "supports": len(fixed),
        "fixed_sha256": sha256_file(out / "fixed.npy"),
        "free_sha256": sha256_file(out / "free.npy"),
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    write_report(out / "result.json", report)
    print(report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
