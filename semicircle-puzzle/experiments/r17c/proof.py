"""Generate and replay integer constraints for the enlarged neighborhood."""

from __future__ import annotations

import argparse
import json
import os
import platform
import resource
import subprocess
import tempfile
import time
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, floor
from pathlib import Path

from _ledger import SCORER_COMMIT, now_utc
from geometry import U, check_pair
from r16_box import BOUND, FILE, SHA, WALL, M, triples, wall_cut
from semicircle_packing.geometry import Semicircle, semicircle_polygon
from setup import gradients

ROOT = Path("experiments/r17c")
OUT = Path("experiments/runs/r17c_support")
F = 10**9


def digest(p: Path) -> str:
    return sha256(p.read_bytes()).hexdigest()


def bounds(k: int) -> list:
    return [(k, k, 0 if i == 8 else k) for i in range(15)]


def source():
    if digest(FILE) != SHA:
        raise ValueError("Wrong input")
    poses = []
    for row in json.loads(FILE.read_bytes(), parse_float=Q):
        p = [row[a] * U for a in ("x", "y", "theta")]
        if any(v != int(v) for v in p):
            raise ValueError("Off grid")
        poses.append(tuple(map(int, p)))
    return poses


def propose(poses):
    polys = [semicircle_polygon(Semicircle(*(v / U for v in p))) for p in poses]
    for i, j, b, g in gradients():
        a, d, c, e = map(round, F * g)
        if i == 8:
            c = 0
        if j == 8:
            e = 0
        pts = list(polys[i].intersection(polys[j]).exterior.coords)
        marks = [min(pts), max(pts)]
        yield i, j, [a, d, c, e], round(b * F), marks


def contacts(poses, k: int):
    for i, j, g, b, marks in propose(poses):
        error = ""
        for extra in [0.001, 0.005, 0.015, 0.04, 0.10, 0.2, 0.4, 0.8]:
            rhs = b + round(F * extra)
            try:
                minimum = check_pair(poses[i], poses[j], k, g, rhs, marks, F)
            except ValueError as exc:
                error = str(exc)
                continue
            yield [i, j, g, rhs, marks, minimum]
            break
        else:
            raise ValueError(f"No cut {i} {j} {error}")


def walls(poses, k: int, normals: list, bound: Q):
    data = []
    for z, idx in enumerate(WALL):
        n = normals[z]
        if n[0] ** 2 + n[1] ** 2 > M * M:
            raise ValueError("Unscaled normal")
        x, y, t = poses[idx]
        side = (1, -1)[z] if z < 2 else 0
        values = [wall_cut(x, y, t + h, n, side) for h in range(-k, k + 1)]
        slope = (values[-1] - values[0]) // (2 * k)
        lower = min(v - h * slope for h, v in enumerate(values, -k))
        data.append((lower, (*n, slope)))
    for ids, w in triples(normals):
        rhs = floor(bound * M * U * sum(w))
        coeff = {}
        for z, v in zip(ids, w, strict=True):
            l, c = data[z]
            rhs -= l * v
            block = coeff.setdefault(WALL[z], [0] * 3)
            for a in range(3):
                block[a] += v * c[a]
        div = M * sum(w)
        row = []
        for i, c in coeff.items():
            row.append(i)
            for x in c:
                y = round(Q(x * F, div))
                row.append(y)
        yield [len(coeff), ceil(Q(rhs * F, div)) + len(coeff) * 3 * k, *row]


def instance(poses, proof, bound: Q, recheck: bool = False) -> str:
    k = proof["width"]
    if not 2 <= k <= 7:
        raise ValueError("Unsupported width")
    data = bounds(k)
    for i, j, g, rhs, marks, minimum in proof["contacts"]:
        if recheck and minimum != check_pair(poses[i], poses[j], k, g, rhs, marks, F):
            raise ValueError("Overlap certificate changed")
        a, d, c, e = g
        if (i == 8 and c) or (j == 8 and e):
            raise ValueError("Dropped angle still used")
        data.append((2, rhs, i, a, d, c, j, -a, -d, e))
    data.extend(walls(poses, k, proof["normals"], bound))
    return "".join(" ".join(map(str, row)) + "\n" for row in data)


def solve(data: str) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "branch"
        subprocess.run(["c++", "-O3", "-std=c++17", ROOT / "branch.cpp", "-o", exe], check=True)
        result = subprocess.run([exe], input=data, text=True, capture_output=True, check=True)
    lines = result.stdout.splitlines()
    count, ok = map(int, lines[0].split())
    return {
        "nodes": count,
        "witness": lines[1:] if ok else None,
        "sha256": sha256(data.encode()).hexdigest(),
    }


def timing():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + children.ru_utime + children.ru_stime


def save(path, data):
    with path.open("x") as fh:
        json.dump(data, fh, indent=2)
        fh.write("\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--generate", type=int)
    parser.add_argument("--directory", type=Path, default=OUT / "main")
    args = parser.parse_args()
    directory = args.directory
    poses = source()
    start, cpu = time.monotonic(), timing()
    if args.generate:
        directory.mkdir(exist_ok=True)
        save(
            directory / "manifest.json",
            {
                "created_utc": now_utc(),
                "seed": "deterministic",
                "scorer_commit": SCORER_COMMIT,
                "input_sha256": SHA,
                "bound": str(BOUND),
                "width": args.generate,
                "model": "Idealized 4096-gons and true containment",
                "budget_cpu_s": 600,
                "cores": 1,
                "platform": platform.platform(),
                "cpu": os.cpu_count(),
                "source": {
                    str(p): digest(p) for p in sorted([*ROOT.glob("*.py"), ROOT / "branch.cpp"])
                },
            },
        )
        normals = json.loads(Path("experiments/runs/r16a_box/proof.json").read_text())["normals"]
        proof = {
            "width": args.generate,
            "normals": normals,
            "contacts": list(contacts(poses, args.generate)),
        }
        save(directory / "proof.json", proof)
    else:
        proof = json.loads((directory / "proof.json").read_text())
    data = instance(poses, proof, BOUND, not args.generate)
    result = solve(data)
    print(result, flush=True)
    if args.generate:
        save(
            directory / "result.json",
            result | {"cpu_s": timing() - cpu, "wall_s": time.monotonic() - start},
        )
    else:
        recorded = json.loads((directory / "result.json").read_text())
        if result["witness"] is not None or any(result[key] != recorded[key] for key in result):
            raise ValueError("Exclusion failed")


if __name__ == "__main__":
    main()
