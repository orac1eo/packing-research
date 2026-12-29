"""Measure the norm needed at each depth of the two QR traversals."""

import json
import time

import numpy as np
from _ledger import now_utc
from audit45 import encode, pose, task_for
from batch41 import prepare
from bench46 import PRIOR
from order46 import HERE, Dual
from paired import RUNS, sha256_file, write_report
from pilot41 import Shell

OUT = RUNS / "r46c_prefix"
LENGTH = 31


def trace(g: Shell, p: np.ndarray, score: float) -> tuple[np.ndarray, np.ndarray]:
    task = task_for(g, p)
    args, meta = prepare(g, task, score + 1e-9, 0)
    z, _ = encode(meta, p)
    r, goal = args[:2]
    residual = r[0] @ z - goal[0]
    return np.sqrt(np.cumsum(residual[::-1] ** 2)), np.abs(r[0].diagonal()[::-1])


def profile(k: int, cases: list[dict]) -> list[dict]:
    result = []
    for model in (Shell, Dual):
        g = model(k, 410, 1650)
        for case in cases:
            if case["branch"] != k:
                continue
            path = HERE.parents[1] / case["path"]
            lengths, spacing = trace(g, pose(path), case["score"])
            result.append(
                {
                    "path": case["path"],
                    "branch": k,
                    "model": model.__name__,
                    "prefix": lengths.tolist(),
                    "spacing": spacing.tolist(),
                }
            )
    return result


def main():
    start, cpu = time.monotonic(), time.process_time()
    OUT.mkdir()
    cases = json.loads(PRIOR.read_bytes())["records"]
    files = [
        HERE / "prefix46.py",
        HERE / "order46.py",
        PRIOR,
        HERE.parent / "r41/batch41.py",
        HERE.parent / "r45b/audit45.py",
        *[HERE.parents[1] / r["path"] for r in cases],
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "method": "Partial Euclidean norms in both QR orders",
            "hypothesis": "Smaller partial radii can retain controls even when the final ball is wide.",
            "budget_cpu_s": 60,
            "spread": 410,
            "trust": 1650,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    records = profile(0, cases) + profile(1, cases)
    lengths = np.array([r["prefix"] for r in records])
    depth = np.arange(1, LENGTH + 1)
    profiles = []
    for offset in (4, 8, 12, 16):
        # Compare in absolute displacement units, independent of each control norm.
        curve = 0.085 * np.sqrt(np.minimum(1, (depth + offset) / LENGTH))
        good = (lengths <= curve).all(axis=1)
        profiles.append(
            {
                "offset": offset,
                "caps": curve.tolist(),
                "retained": int(good.sum()),
                "both": sum(
                    all(ok for ok, r in zip(good, records, strict=True) if r["path"] == c["path"])
                    for c in cases
                ),
            },
        )
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "profiles": profiles,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    print([(r["offset"], r["retained"], r["both"]) for r in profiles])


if __name__ == "__main__":
    main()
