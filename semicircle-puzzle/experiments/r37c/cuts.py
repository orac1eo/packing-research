"""Build certified local overlap cuts on the alternate contact graph."""

import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from box import LEADER, digest, local_normals, poses
from geometry import U, check_pair
from proof import F, save, timing
from r7_contacts import contacts
from r13c_stress import polygon_gradients
from semicircle_packing.geometry import Semicircle, semicircle_polygon
from tilt34 import SLOPES, cut, envelope

FAILED = Path("experiments/runs/r36b_replay/trial.json")
CONTROL_FILE = Path("solutions/round15_official.json")
K = 7
OUT = Path("experiments/runs/r37c_cuts")


def generate(grid: list) -> dict:
    rows = np.array(grid) / U
    edges = np.column_stack(contacts(rows, 1e-4))
    assert edges.shape == (30, 2) and list(edges[0]) == [0, 3]
    polygons = [semicircle_polygon(Semicircle(*row)) for row in rows]
    result = {"width": K, "normals": local_normals(rows), "contacts": []}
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
        for pad in (0.00045, 0.001, 0.005, 0.015, 0.04, 0.1, 0.2, 0.4, 0.8, 1.5):
            rhs = round(F * (b + pad))
            try:
                least = check_pair(grid[i], grid[j], K, g, rhs, marks, F)
            except ValueError:
                continue
            result["contacts"].append([i, j, g, rhs, marks, least])
            print(i, j, pad, b, flush=True)
            break
        else:
            raise ValueError(f"No certified cut on {i}, {j}")
    a, b, c, e = result["contacts"][0][2]
    result["extra"] = envelope(
        [cut(grid[0], grid[3], [a, b, s, c + e - s]) for s in sorted(set(SLOPES + [c]))]
    )
    return result


def main():
    OUT.mkdir()
    start, cpu = time.monotonic(), timing()
    save(
        OUT / "manifest.json",
        {
            "method": "Alternate graph contact cuts and signed-angle envelopes",
            "hypothesis": "All active pairs at frame 9353 admit width-seven support cuts.",
            "budget_cpu_s": 80,
            "started": now_utc(),
            "seed": "deterministic",
            "leader": LEADER,
            "input": digest(FAILED),
            "source": digest(Path(__file__)),
        },
    )
    stats = {}
    try:
        cert = generate(poses(FAILED))
        save(OUT / "certificate.json", cert)
        stats["pairs"] = len(cert["contacts"])
        stats["slopes"] = len(cert["extra"])
    finally:
        stats.update(wall_s=time.monotonic() - start, cpu_s=timing() - cpu)
        save(OUT / "result.json", stats)


if __name__ == "__main__":
    main()
