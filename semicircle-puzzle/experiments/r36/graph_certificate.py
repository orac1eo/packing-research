"""Certify the near-neighbor graph using rational point pairs and support bounds."""

import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from r12_certificate import SCALE, TERMS, norm_upper, normal, support
from verify36 import ROOT, check

CUT = Q(1, 10000)


def propose_points(key: str) -> dict:
    """Floating point supplies guesses only. Verify each pair before writing."""
    import numpy as np
    import shapely

    rows = json.loads((ROOT / f"{key}.json").read_bytes())
    centers = np.array([[r["x"], r["y"]] for r in rows])
    theta = np.array([r["theta"] for r in rows])
    angles = theta[:, None] + np.linspace(-np.pi / 2, np.pi / 2, 4096)
    polygons = shapely.polygons(
        centers[:, None, :] + np.stack((np.cos(angles), np.sin(angles)), axis=-1)
    )
    inner = centers + 0.5 * np.column_stack((np.cos(theta), np.sin(theta)))
    result = {}
    for i, j in combinations(range(15), 2):
        segment = shapely.shortest_line(polygons[i], polygons[j])
        if segment.length < float(CUT):
            points = shapely.get_coordinates(segment)
            result[f"{i},{j}"] = (points + 1e-6 * (inner[[i, j]] - points)).tolist()
    return result


def certify(key: str, raw: bytes) -> set[tuple[int, int]]:
    check(ROOT, key)
    rows = json.loads((ROOT / f"{key}.json").read_bytes(), parse_float=Q)
    proof = json.loads((ROOT / f"certificate_{key}.json").read_bytes())
    witnesses = json.loads(raw, parse_float=Q)
    normals = [normal(r["theta"]) for r in rows]
    edges = set()
    for (i, j), axis in zip(combinations(range(15), 2), proof["axes"], strict=True):
        points = witnesses.get(f"{i},{j}")
        if points is None:
            x, y = map(Q, axis)
            gap = (rows[j]["x"] - rows[i]["x"]) * x + (rows[j]["y"] - rows[i]["y"]) * y
            gap -= support((x, y), normals[i]) + support((-x, -y), normals[j])
            if gap <= CUT * norm_upper((x, y)):
                raise ValueError(f"Unverified nonedge {(i, j)}")
            continue
        for k, (x, y) in zip((i, j), points, strict=True):
            dx, dy = x - rows[k]["x"], y - rows[k]["y"]
            nx, ny = normals[k]
            err = (abs(dx) + abs(dy)) * Q(TERMS // 2 + 2, SCALE)
            if dx * dx + dy * dy > 1 or dx * nx + dy * ny < err:
                raise ValueError(f"Invalid inner point on {k}")
        (x, y), (u, v) = points
        if (x - u) ** 2 + (y - v) ** 2 >= CUT**2:
            raise ValueError("Inner points too far apart")
        edges.add((i, j))
    return edges


def main():
    graphs = []
    for key in "ab":
        path = Path(__file__).with_name(f"points_{key}.json")
        generate = "--generate" in sys.argv
        raw = (
            (json.dumps(propose_points(key), indent=2) + "\n").encode()
            if generate
            else path.read_bytes()
        )
        edges = certify(key, raw)
        if generate:
            path.write_bytes(raw)
        graphs.append(edges)
        degree = Counter(i for edge in edges for i in edge)
        print(key, len(edges), sum(degree[i] * degree[j] for i, j in edges))
    print("Removed", graphs[0] - graphs[1], "added", graphs[1] - graphs[0])


if __name__ == "__main__":
    main()
