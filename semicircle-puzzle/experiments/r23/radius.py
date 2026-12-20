"""Compare integer support circumradii with two scores and nearby control values."""

from __future__ import annotations

import ctypes
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
from datetime import UTC, datetime
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path("experiments/r23")
SOURCE = Path("solutions/round15_official.json")
POOL = Path("experiments/runs/r15a_bank/pool.npy")
INPUT = Path("experiments/runs/r9b_angles/joint.json")
CPP = HERE / "radius.cpp"
CONTROL = "2.948526931599013"
MARKER = "2.9485269238856113"
SHIFT = [450, 110]
LIMIT = 480
PROBES = [CONTROL, MARKER] + [
    str(Decimal(MARKER) + k * Decimal("0.000000000313")) for k in range(-5, 6) if k
]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path: Path, obj: dict) -> None:
    path.write_text(json.dumps(obj, indent=2) + "\n")


def kernel(directory: str):
    lib = Path(directory) / "radius.so"
    subprocess.run(["c++", "-O3", "-std=c++17", "-fPIC", "-shared", CPP, "-o", lib], check=True)
    scan = ctypes.CDLL(str(lib.resolve())).scan
    i = ctypes.c_int
    a = np.ctypeslib.ndpointer
    scan.argtypes = [
        a(np.float64, flags="C_CONTIGUOUS"),
        i,
        ctypes.c_double,
        i,
        a(np.int32, flags="C_CONTIGUOUS"),
        i,
    ]
    scan.restype = i
    return scan


def frames(g, bank: np.ndarray) -> np.ndarray:
    """Batch equivalent of Reference.fixed for just 2, 5 and 11."""
    from search import OFFSETS

    t = g.original[1, 2] - bank[:, 0] * 1e-6
    c, s = np.cos(t), np.sin(t)
    turn = np.stack([c, -s, s, c], axis=1).reshape(-1, 2, 2)
    p = g.model.state.placements
    xy = g.original[[2, 5, 11], :2] - g.original[1, :2]
    xy[1] = p[5, :2] - p[1, :2]
    rows = np.rint(xy @ turn * 1e6)
    rows[:, [0, 2]] += OFFSETS[bank[:, [2, 4]].astype(int)]
    rows += np.rint(p[1:2, :2] @ turn * 1e6)
    return np.ascontiguousarray(rows)


def triangle(pts: np.ndarray) -> tuple[Decimal, np.ndarray]:
    """Compute the support radius using integer squared norms and a decimal square root."""
    (x, y), (b, c), (d, e) = pts.astype(np.int64).tolist()
    u, v, s, t = b - x, c - y, d - x, e - y
    a2, b2 = u * u + v * v, s * s + t * t
    det = 2 * (u * t - s * v)
    if det == 0 or not 0 < u * s + v * t < min(a2, b2):
        raise ValueError("Triangle is not acute")
    h, k = a2 * t - b2 * v, b2 * u - a2 * s
    center = np.array([x + h / det, y + k / det])
    return 1 + Decimal(h * h + k * k).sqrt() / (abs(det) * 10**6), center


def fixed_margin(base: np.ndarray, center: np.ndarray, radius: float) -> float:
    """Smallest containment slack of bodies 1, 8 and 9 in microunits."""
    p = base[[1, 8, 9]]
    theta = p[:, 2] * 1e-6
    dx, dy = (p[:, :2] - center).T
    u = dx * np.cos(theta) + dy * np.sin(theta)
    v = dy * np.cos(theta) - dx * np.sin(theta)
    far = np.where(u >= 0, np.hypot(dx, dy) + 1e6, np.hypot(u, abs(v) + 1e6))
    return float(radius * 1e6 - far.max())


def diagnostic(scan, g, bank: np.ndarray, data: np.ndarray, target: str) -> tuple[dict, list]:
    hits = np.empty((50000, 3), np.int32)
    n = scan(data, len(data), float(target), LIMIT, hits, len(hits))
    if n < 0:
        raise RuntimeError(f"Radius scan failed with error {n}")
    rows = []
    for idx, x, y in hits[:n].tolist():
        pts = data[idx].copy()
        pts[1] += [x, y]
        radius, center = triangle(pts)
        err = float(radius - Decimal(target))
        if abs(err) > 1e-12:
            continue
        base = g.fixed(bank[idx])[0]
        if not np.array_equal(base[[2, 5, 11], :2], data[idx]):
            raise ValueError("Anchor reconstruction mismatch")
        margin = fixed_margin(base, center, float(radius))
        rows.append({"index": idx, "dx": x, "dy": y, "error": err, "margin_micro": margin})
    rows.sort(key=lambda r: abs(r["error"]))
    kept = [r for r in rows if r["margin_micro"] >= 0]
    stats = {"target": target, "prefilter": n}
    for name, subset in [("all", rows), ("fixed", kept)]:
        stats[name] = {
            "within_1e-12": len(subset),
            "within_1e-13": sum(abs(r["error"]) <= 1e-13 for r in subset),
            "within_1e-14": sum(abs(r["error"]) <= 1e-14 for r in subset),
            "nearest": subset[0] if subset else None,
        }
    return stats, kept


def cpu() -> float:
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + children.ru_utime + children.ru_stime


def main(out: Path) -> None:
    wall, start = time.perf_counter(), cpu()
    out.mkdir()
    threads = {
        k: os.environ.get(k)
        for k in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS"]
    }
    if set(threads.values()) != {"1"}:
        raise RuntimeError("Set the four documented thread variables to one")
    cfg = {
        "seed": "deterministic",
        "threads": threads,
        "budget_cpu_s": 360,
        "shift": SHIFT,
        "tangent_axis_limit": LIMIT,
        "probes": PROBES,
        "pool_sha256": digest(POOL),
        "initial_sha256": digest(INPUT),
        "expected": "Recover the control and few fixed-wall hits",
    }
    save(
        out / "manifest.json",
        {
            "run_id": out.name,
            "created_utc": datetime.now(UTC).isoformat(),
            "hypothesis": "Three-center support may distinguish promising angular frames",
            "method": "Compare target circle intersections with the integer lattice",
            "revision": "d8b5d61",
            "platform": platform.machine(),
            "source": str(SOURCE),
            "source_sha256": digest(SOURCE),
            "config": cfg,
            "config_sha256": hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest(),
            "scripts": {
                str(p): digest(p)
                for p in [CPP, HERE / "radius.py", Path("experiments/r15/search.py")]
            },
        },
    )
    from search import Reference

    g = Reference(SHIFT)
    bank = np.load(POOL)
    data = frames(g, bank)
    result = {"frames": len(data), "probes": [], "lines_per_probe": len(data) * (2 * LIMIT + 1)}
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        scan = kernel(tmp)
        for target in PROBES:
            if cpu() - start > 320:
                break
            stat, rows = diagnostic(scan, g, bank, data, target)
            result["probes"].append(stat)
            if target in (CONTROL, MARKER):
                name = "control" if target == CONTROL else "marker"
                save(out / (name + ".json"), {"target": target, "rows": rows})
                if name == "control":
                    control = next(r for r in rows if r["index"] == 37611)
                    assert (control["dx"], control["dy"]) == (20, 1)
                    result["positive_control"] = control
                else:
                    shortlist = [np.r_[bank[r["index"]], r["dx"], r["dy"]] for r in rows]
                    np.save(out / "shortlist.npy", np.asarray(shortlist).reshape(-1, 9))
            result.update(wall_s=time.perf_counter() - wall, cpu_s=cpu() - start)
            save(out / "result.json", result)
            print(target, stat["fixed"], flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
