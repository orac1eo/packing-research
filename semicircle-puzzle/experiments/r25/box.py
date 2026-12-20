"""Check local ideal-polygon exclusions at the round 24 rejections."""

from __future__ import annotations

import argparse
import json
import math
import platform
import subprocess
import tempfile
import time
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

import numpy as np
from _ledger import SCORER_COMMIT, now_utc
from geometry import S, U, chain, check_pair
from proof import ROOT, F, digest, instance, save, timing
from r13c_stress import polygon_gradients
from r15_support import FILE, SHA
from r16_box import WALL, M, triples
from semicircle_packing.geometry import Semicircle, semicircle_polygon

from semipack.geometry import min_enclosing_circle

OUT = Path("experiments/runs/r25a_box")
REJECTIONS = Path("experiments/runs/r24d_rejections")
EDGES = Path("experiments/r13c_stress.json")
FRAMES = (172, 229, 345)
LEADER = "2.9485269238856113"
CONTROL = "2.948526931600"


def poses(path: Path) -> list[tuple[int, ...]]:
    grid = []
    for row in json.loads(path.read_bytes(), parse_float=Q):
        p = [row[key] * U for key in ("x", "y", "theta")]
        if any(v != int(v) for v in p):
            raise ValueError("Off-grid input")
        grid.append(tuple(map(int, p)))
    if len(grid) != 15:
        raise ValueError("Wrong pose count")
    return grid


def family(frame: int) -> tuple[list, int]:
    base = poses(REJECTIONS / f"rejected_{frame}_0_0.json")
    files = list(REJECTIONS.glob(f"rejected_{frame}_*.json"))
    if len(files) != 6:
        raise ValueError("Incomplete family")
    delta = np.array([poses(p) for p in files]) - np.array(base)
    if delta[:, :, :2].any() or np.abs(delta).max() > 1:
        raise ValueError("Unexpected family variation")
    return base, int(np.abs(delta).max())


def local_normals(rows: np.ndarray) -> list:
    cx, cy, _ = min_enclosing_circle(rows[:, :2], rows[:, 2])
    normals = []
    for z, i in enumerate(WALL):
        x, y, t = rows[i]
        side = (1, -1)[z] if z < 2 else 0
        a, b = x - cx - side * math.sin(t), y - cy + side * math.cos(t)
        scale = (M - 4) / math.hypot(a, b)
        normals.append([round(a * scale), round(b * scale)])
    return normals


def generate(grid: list, k: int) -> dict:
    rows = np.array(grid) / U
    edges = np.array(json.loads(EDGES.read_bytes())["pairs"])
    polygons = [semicircle_polygon(Semicircle(*row)) for row in rows]
    contacts = []
    for pair, jac in zip(edges, polygon_gradients(rows, edges), strict=True):
        i, j = map(int, pair)
        lens = polygons[i].intersection(polygons[j])
        points = list(lens.exterior.coords)
        marks = [min(points), max(points)]
        scale = np.linalg.norm(jac[i, :2])
        g = [round(x * F / scale) for x in (*jac[i], jac[j, 2])]
        if 8 in pair:
            g[2 if i == 8 else 3] = 0
        b = (1 - lens.area * U) / scale
        for pad in (0.001, 0.005, 0.015, 0.04, 0.10, 0.2, 0.4, 0.8):
            rhs = round(F * (b + pad))
            try:
                least = check_pair(grid[i], grid[j], k, g, rhs, marks, F)
            except ValueError:
                continue
            contacts.append([i, j, g, rhs, marks, least])
            break
        else:
            raise ValueError(f"No certified cut on {i}, {j}")
    return {"width": k, "normals": local_normals(rows), "contacts": contacts}


def audit_rows(data: str, k: int) -> list[int]:
    """Bound every projection, partial sum and slack in both C++ programs."""
    rows = [list(map(int, line.split())) for line in data.splitlines()]
    if rows[:15] != [[k, k, 0 if i == 8 else k] for i in range(15)] or k not in (2, 3):
        raise ValueError("Domain mismatch")
    caps = []
    terms = 0
    for n, cap, *blocks in rows[15:]:
        ids = blocks[::4]
        if not (1 <= n <= 3 and len(blocks) == 4 * n and len(set(ids)) == n):
            raise ValueError("Invalid row")
        if max(map(abs, (cap, *blocks))) > 10**15 or min(ids) < 0 or max(ids) >= 15:
            raise ValueError("Unsafe integer data")
        if 8 in ids and blocks[ids.index(8) * 4 + 3]:
            raise ValueError("Projected angle is constrained")
        terms += n
        caps.append(cap)
    if terms > 256:
        raise ValueError("Too many terms")
    return caps


def checked(grid: list, proof: dict, bound: str, k: int, replay: bool) -> str:
    normals = proof["normals"]
    if len(normals) != len(WALL) or proof["width"] != k or len(proof["contacts"]) != 30:
        raise ValueError("Invalid dimensions")
    for i, j, g, cap, _, least in proof["contacts"]:
        if not 0 <= i < j < 15 or least <= 2 * S * S // U:
            raise ValueError("Invalid overlap certificate")
        if any(type(v) is not int for v in (i, j, *g, cap, least)):
            raise ValueError("Nonintegral contact")
    for n in normals:
        if len(n) != 2 or any(type(v) is not int for v in n):
            raise ValueError("Nonintegral normal")
    for ids, weights in triples(normals):
        for axis in range(2):
            if sum(normals[i][axis] * w for i, w in zip(ids, weights, strict=True)) != 0:
                raise ValueError("Unbalanced wall")
    data = instance(grid, proof, Q(bound), replay)
    caps = audit_rows(data, k)
    if bound == CONTROL and min(caps) < 0:
        raise ValueError("Zero displacement lost")
    return data


def manifest() -> dict:
    inputs = [FILE, *sorted(REJECTIONS.glob("rejected_*.json"))]
    sources = [
        Path("experiments/r25/box.py"),
        *sorted(ROOT.glob("*.py")),
        *sorted(ROOT.glob("*.cpp")),
        EDGES,
        *(
            Path("experiments") / name
            for name in ("r13c_stress.py", "r16_box.py", "r12_certificate.py")
        ),
    ]
    return {
        "created_utc": now_utc(),
        "seed": "deterministic",
        "threads": 1,
        "revision": "0bd214cf788c96c87f7e445921de486625c1288e",
        "scorer_commit": SCORER_COMMIT,
        "platform": platform.platform(),
        "hypothesis": "No grid in each width-three box reaches the leader in the ideal model.",
        "method": "Round 17 rational overlap checks, local wall triples and integer search.",
        "frames": FRAMES,
        "leader": LEADER,
        "control": CONTROL,
        "width": 3,
        "fallback": "Width 2 on witness or 40 second search timeout",
        "budget_cpu_s": 480,
        "inputs": {str(p): digest(p) for p in inputs},
        "sources": {str(p): digest(p) for p in sources},
    }


def run(out: Path, replay: bool) -> None:
    start, cpu = time.monotonic(), timing()
    config = manifest()
    if replay:
        saved = json.loads((out / "manifest.json").read_bytes())
        if saved["inputs"] != config["inputs"]:
            raise ValueError("Changed input grids")
    else:
        out.mkdir()
        save(out / "manifest.json", config)
    if digest(FILE) != SHA:
        raise ValueError("Changed control")
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "verify"
        cpp = ROOT / ("recheck.cpp" if replay else "branch.cpp")
        subprocess.run(["c++", "-O3", "-std=c++17", cpp, "-o", exe], check=True)
        for frame in (*FRAMES, "control"):
            control = frame == "control"
            grid, spread = (poses(FILE), 0) if control else family(frame)
            bound = CONTROL if control else LEADER
            for k in (3, 2):
                path = out / f"proof_{frame}_{k}.json"
                if replay and (out / f"proof_{frame}_2.json").exists() and k == 3:
                    continue
                before = timing()
                if replay:
                    proof = json.loads(path.read_bytes())
                else:
                    proof = generate(grid, k)
                    save(path, proof)
                data = checked(grid, proof, bound, k, replay)
                chain.cache_clear()
                result = {
                    "frame": frame,
                    "width": k,
                    "spread": spread,
                    "bound": bound,
                    "minimum_area_lower": min(c[-1] for c in proof["contacts"]) / (2 * S * S),
                    "rows_sha256": sha256(data.encode()).hexdigest(),
                }
                try:
                    stdout = subprocess.check_output(
                        [exe], input=data, text=True, timeout=120 if replay else 40
                    )
                    nodes, witness = map(int, stdout.splitlines()[0].split())
                    result.update(nodes=nodes, witness=bool(witness))
                except subprocess.TimeoutExpired:
                    result.update(timeout=True)
                result.update(cpu_s=timing() - before)
                print(result, flush=True)
                results.append(result)
                if result.get("witness") == control:
                    break
            else:
                raise ValueError("Unexpected search outcome")
    report = {"runs": results, "cpu_s": timing() - cpu, "wall_s": time.monotonic() - start}
    if replay:
        for row in results:
            old = json.loads((out / "result.json").read_bytes())["runs"]
            keys = ["frame", "width", "rows_sha256", "witness"]
            if not row["witness"]:
                keys.append("nodes")
            if not any(all(r.get(key) == row[key] for key in keys) for r in old):
                raise ValueError("Replay mismatch")
    else:
        save(out / "result.json", report)
    print(report["cpu_s"], report["wall_s"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--generate", type=Path)
    args = parser.parse_args()
    run(args.generate or OUT, args.generate is None)
