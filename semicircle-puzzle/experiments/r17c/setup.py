import json
from pathlib import Path

import numpy as np
from r13c_stress import polygon_gradients
from r15_support import FILE
from semicircle_packing.geometry import Semicircle, semicircle_polygon


def gradients():
    rows = np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(FILE.read_text())])
    edges = np.array(json.loads(Path("experiments/r13c_stress.json").read_text())["pairs"])
    polygons = [semicircle_polygon(Semicircle(*p)) for p in rows]
    jac = polygon_gradients(rows, edges)
    for (i, j), g in zip(edges, jac, strict=True):
        f = polygons[i].intersection(polygons[j]).area
        scale = np.linalg.norm(g[i, :2])
        yield int(i), int(j), (1e-6 - f) * 1e6 / scale, np.array([*g[i], g[j, 2]]) / scale


if __name__ == "__main__":
    for i, j, b, a in gradients():
        print(f"{i:2} {j:2} {b:.7f}", a)
