"""Certify a finite envelope for both signs of the 0–3 angular difference."""

import json
import sys
import time
from pathlib import Path

import repair31 as proof
from box import REJECTIONS

K = 7
FRAMES = (0, 172, 229, 345)
SLOPES = [n * proof.F // 20 for n in range(-19, 14)]


def files(frame: int) -> tuple[Path, Path]:
    source = REJECTIONS / f"rejected_{frame}_0_0.json" if frame else proof.FILE
    return source, proof.RUNS / f"r26a_{frame}/cuts.json"


def triangle(pose: tuple) -> list:
    pts = proof.chain(pose[2])
    return [pts[i] for i in (0, 2048, 4095)]


def check(p: tuple, q: tuple, g: list, rhs: int) -> int | None:
    return proof.certify(p, q, triangle(p), triangle(q), g, rhs, K, True)


def cut(p: tuple, q: tuple, g: list) -> list:
    low, high = -8 * proof.F, 16 * proof.F
    minimum = None
    while high - low > 10000:
        mid = (low + high) // 2
        val = check(p, q, g, mid)
        if val is None:
            low = mid
        else:
            high, minimum = mid, val
    if minimum is None or check(p, q, g, high) != minimum or minimum <= proof.LIMIT:
        raise ValueError("Missing area certificate")
    return [0, 3, g, high, minimum, "triangle"]


def envelope(rows: list) -> list:
    """Minimize RHS minus c times relative tilt, breaking ties by input order."""
    chosen = set()
    for h in range(-2 * K, 2 * K + 1):
        chosen.add(min(range(len(rows)), key=lambda i: rows[i][3] - rows[i][2][2] * h))
    return [rows[i] for i in sorted(chosen)]


def generate(frame: int) -> list:
    source, prior = files(frame)
    poses = proof.poses(source)
    first = json.loads(prior.read_text())["contacts"][0]
    if first[:2] != [0, 3]:
        raise ValueError("Unexpected pair")
    a, b, c, e = first[2]
    return [cut(poses[0], poses[3], [a, b, s, c + e - s]) for s in sorted(set(SLOPES + [c]))]


def run(out: Path) -> None:
    cpu, start = time.process_time(), time.monotonic()
    out.mkdir()
    sources = [
        Path("experiments") / p
        for p in (
            "r34a/tilt34.py",
            "r31b/repair31.py",
            "r29/body13.py",
            "r25/box.py",
            "r17c/geometry.py",
            "r17c/proof.py",
            "r12_certificate.py",
        )
    ]
    proof.save(
        out / "manifest.json",
        {
            "created_utc": proof.now_utc(),
            "seed": "deterministic",
            "threads": 1,
            "budget_cpu_s": 120,
            "width": K,
            "frames": FRAMES,
            "scorer_commit": proof.SCORER_COMMIT,
            "hypothesis": "Several slopes strictly strengthen the 0–3 cut at nonzero tilt",
            "method": "Certified triangle clipping at each signed relative tilt with both poses free",
            "slopes_plus_original": SLOPES,
            "scale": proof.F,
            "sources": {str(p): proof.digest(p) for p in sources},
            "inputs": {str(p): proof.digest(p) for f in FRAMES for p in files(f)},
        },
    )
    cases, scan = {}, {}
    try:
        for frame in FRAMES:
            rows = generate(frame)
            scan[str(frame)] = rows
            cases[str(frame)] = envelope(rows)
            print(frame, len(rows), len(cases[str(frame)]), time.process_time() - cpu, flush=True)
    finally:
        proof.save(
            out / "result.json",
            {
                "cases": cases,
                "scan": scan,
                "cpu_s": time.process_time() - cpu,
                "wall_s": time.monotonic() - start,
            },
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]))
