"""Use both diameter contacts and all 15 independent angles in the integer system."""

from __future__ import annotations

import gzip
import json
import time
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np
from check41 import validate
from generate42 import LEADER, OUT, REJECTED, RUNS, F, K, begin, poses, save, walls
from prove41 import Tree
from repair31 import LIMIT, certify, long_patch, patch
from semicircle_packing.geometry import Semicircle, semicircle_polygon
from tilt34 import check, envelope

CUTS = OUT / "cuts.json"
DEST = RUNS / "r42b_local"
SLOPE_CODE = Path("experiments/r34a/tilt34.py")


def slopes(grid, contact):
    i, j, (x, y, c, d), *_ = contact
    choices = {c, *[z * F // 20 for z in range(-20, 21)]}
    rows = []
    for h in sorted(choices):
        g = [x, y, h, c + d - h]
        lo, hi = -8 * F, 24 * F
        minimum = None
        while hi - lo > 20000:
            mid = (lo + hi) // 2
            v = check(grid[i], grid[j], g, mid)
            if v is None:
                lo = mid
            else:
                hi, minimum = mid, v
        if minimum is not None:
            rows.append([i, j, g, hi, minimum, "triangle"])
    return envelope(rows)


def system(cert, extra, verify=False, bound=LEADER):
    grid = poses(REJECTED)
    if verify:
        assert K == cert["width"] == 7
        shapes = [semicircle_polygon(Semicircle(*(v / 10**6 for v in row))) for row in grid]
        for i, j, g, rhs, least, marks, *_ in cert["contacts"]:
            lens = shapes[i].intersection(shapes[j])
            a, b = [
                long_patch(grid[t], 0, marks, 0, 0) if marks else patch(grid[t], lens)
                for t in (i, j)
            ]
            assert certify(grid[i], grid[j], a, b, g, rhs, K, True) == least > LIMIT
        for i, j, g, rhs, least, _ in extra:
            assert check(grid[i], grid[j], g, rhs) == least > LIMIT
    data = list(walls(grid, K, cert["normals"], Fraction(bound)))
    for i, j, (x, y, c, d), rhs, *_ in [*cert["contacts"], *extra]:
        data.append([2, rhs, i, x, y, c, j, -x, -y, d])
    a, b = [], []
    for n, cap, *blocks in data:
        assert len(blocks) == 4 * n
        row = np.zeros((15, 3), dtype=np.int64)
        for i, x, y, t in zip(*[iter(blocks)] * 4, strict=True):
            row[i] += (x, y, t)
        row[1, :2] = 0
        a.append(row.ravel())
        b.append(cap)
    k = np.full(45, K)
    k[3:5] = 0
    return np.array(a), np.array(b), k


def prove(out, a, b, k, deadline, label):
    tree = Tree(a, b, deadline)
    r = {"label": label, "widths": k.tolist()}
    try:
        tree.visit(-k, k)
    except TimeoutError:
        r.update(status="timeout")
    except ValueError as exc:
        r.update(status="admitted", witness=exc.args[0])
    else:
        data = gzip.compress(tree.tape, compresslevel=3, mtime=0)
        (out / (label + ".bin.gz")).write_bytes(data)
        r.update(status="excluded", sha256=sha256(data).hexdigest())
        assert validate(gzip.decompress(data), a.tolist(), b.tolist(), k.tolist()) == tree.nodes
    r.update(nodes=tree.nodes)
    return r


def main():
    start, cpu = time.perf_counter(), time.process_time()
    begin(
        DEST,
        120,
        "Checked dual trees and signed slopes for 0–3 and 8–9",
        "All angles and centers free, the rejected grid has no relative seven-step repair.",
        CUTS,
        SLOPE_CODE,
    )
    cert = json.loads(CUTS.read_bytes())
    extra = []
    for c in cert["contacts"]:
        if c[:2] in ([0, 3], [8, 9]):
            extra.extend(slopes(poses(REJECTED), c))
            print(c[:2], len(extra), time.process_time() - cpu, flush=True)
    save(DEST / "extra.json", extra)
    a, b, k = system(cert, extra)
    results = []
    for width, limit in [(7, 80), (4, 110), (2, 118)]:
        r = prove(DEST, a, b, k.clip(max=width), cpu + limit, f"relative{width}")
        r.update(cpu_total=time.process_time() - cpu)
        print(r, flush=True)
        results.append(r)
        if r["status"] == "excluded":
            break
    save(
        DEST / "result.json",
        {
            "cases": results,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
