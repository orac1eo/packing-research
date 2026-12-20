"""Release body zero in the round 31 five-grid integer exclusions."""

import json
import platform
import sys
import time
from pathlib import Path

import numpy as np
import repair31 as old

FREE = (0, *old.FREE)
K = 32
INPUTS = [old.INPUTS[i] for i in (2, 0, 1, 3, 4)]
BASE = old.RUNS / "r31b_tight"


def prior(path: Path) -> Path:
    return BASE / f"{path.parent.name}_{K}.json"


def triangle(pose: tuple) -> list:
    pts = old.chain(pose[2])
    return [pts[i] for i in (0, 2048, 4095)]


def tilt(grid: list, gradient: list, slope: int) -> list:
    """Vary the angular slope while preserving the rigid rotation identity."""
    a, b, c, e = gradient
    g = [a, b, slope, c + e - slope]
    p, q = grid[3], grid[0]
    first, second = triangle(p), triangle(q)
    lo, hi = -10 * old.F, 12 * old.F
    best = None
    while hi - lo > old.F // 1000:
        mid = (hi + lo) // 2
        val = old.certify(p, q, first, second, g, mid, K, True)
        if val is None:
            lo = mid
        else:
            hi, best = mid, val
    if best is None:
        raise ValueError("No tilt certificate")
    return [3, 0, g, hi, best, "triangle"]


def extend(path: Path) -> dict:
    proof = json.loads(prior(path).read_text())
    grid = old.poses(path)
    rows = np.asarray(grid) / old.U
    # Dropping the two old contacts with zero is essential. Their
    # translation and rotation error bounds assumed it was fixed.
    contacts = [r for r in proof["contacts"] if 0 not in r[:2]]
    gradient = next(r[2] for r in proof["contacts"] if r[:2] == [3, 0])
    edges = np.array([[0, 6], [0, 7]])
    for (_, j), jac in zip(edges, old.polygon_gradients(rows, edges), strict=True):
        j = int(j)
        scale = np.linalg.norm(jac[0, :2])
        g = [round(v * old.F / scale) for v in (*jac[0], jac[j, 2])]
        one, two = [old.semicircle_polygon(old.Semicircle(*rows[t])) for t in (0, j)]
        lens = one.intersection(two)
        first, second = [old.patch(grid[t], lens) for t in (0, j)]
        if j == 6:
            pts = list(lens.exterior.coords)
            marks = [min(pts), max(pts)]
            first, second = [old.long_patch(grid[t], 0, marks, 0, 0) for t in (0, j)]
        for pad in (0.002, 0.006, 0.012, 0.03, 0.08, 0.3, 1, 4, 16, 64, 256):
            rhs = round(old.F * ((1 - old.U * lens.area) / scale + pad))
            val = old.certify(grid[0], grid[j], first, second, g, rhs, K, j in FREE)
            if val is not None:
                contacts.append([0, j, g, rhs, val, pad])
                break
        else:
            raise ValueError(j)
    for slope in [gradient[2], *[n * old.F // 10 for n in (-7, -4, -2, 2, 4)]]:
        contacts.append(tilt(grid, gradient, slope))
    return proof | {"contacts": contacts}


def run(out: Path) -> None:
    start, cpu = time.monotonic(), time.process_time()
    out.mkdir()
    sources = list(map(Path, json.loads((BASE / "manifest.json").read_text())["sources"]))
    sources.append(Path("experiments/r33a/release.py"))
    old.save(
        out / "manifest.json",
        {
            "created_utc": old.now_utc(),
            "seed": "deterministic",
            "threads": 1,
            "budget_cpu_s": 360,
            "platform": platform.platform(),
            "scorer_commit": old.SCORER_COMMIT,
            "width": K,
            "free": FREE,
            "hypothesis": "Releasing body zero still leaves all four rejections infeasible",
            "method": "Integer propagation with multiple certified tilt cuts and wall triples",
            "leader": old.LEADER,
            "control": old.CONTROL,
            "inputs": {str(p): old.digest(p) for p in INPUTS + list(map(prior, INPUTS))},
            "sources": {str(p): old.digest(p) for p in sources},
        },
    )
    records = []
    try:
        for path in INPUTS:
            pc, wc = time.process_time(), time.monotonic()
            proof = extend(path)
            old.save(out / prior(path).name, proof)
            test = old.search(proof, K, FREE)
            record = {
                "path": str(path),
                "proof": prior(path).name,
                "test": test,
                "cpu_s": time.process_time() - pc,
                "wall_s": time.monotonic() - wc,
            }
            records.append(record)
            print(record, flush=True)
            old.chain.cache_clear()
    finally:
        old.save(
            out / "result.json",
            {
                "runs": records,
                "cpu_s": time.process_time() - cpu,
                "wall_s": time.monotonic() - start,
            },
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
