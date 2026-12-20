"""Measure how individual curvature corrections vary across the two shell charts."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from control import ALT
from grid36 import BASE
from paired import RUNS, Paired, rotations, sha256_file, write_report
from r13c_stress import flexes
from r14a import restore

from semipack.geometry import min_enclosing_circle


def chart(g: Paired, z: np.ndarray):
    x = z.copy()
    x[:, :2] -= x[1, :2].copy()
    x[:, :2] = x[:, :2] @ rotations(x[1, 2] * 1e6)[0].T
    x[:, 2] = (x[:, 2] - x[1, 2] - g.original[:, 2] + np.pi) % (2 * np.pi) - np.pi
    x[:, :2] -= g.original[:, :2] - g.original[1, :2]
    return x.ravel() * 1e6


def response(g: Paired):
    basis = flexes(g.a)
    samples = []
    for a, b in [(400, 0), (0, 400), (300, 300), (300, -300), (-400, 0), (0, -400)]:
        t = basis[:-1].T @ g.modes @ np.array([a, b])
        m, _ = restore(g.model, basis, t * 1e-6)
        if not m:
            continue
        x = chart(g, m.state.placements)
        slack = g.b - g.a[:, :45] @ x
        slack[30:] += (m.state.radius - g.model.state.radius) * 1e6
        slack[30:] += g.a[30:, 45:47] @ ((m.state.placements[1, :2] - g.original[1, :2]) * 1e6)
        samples.append({"t": [a, b], "slack": slack.tolist()})
    return samples


def main():
    start, cpu = time.perf_counter(), time.process_time()
    out = RUNS / "r37a_corrected"
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 50,
            "method": "Paired directional response",
            "hypothesis": "Both supports have similar second-order effects on their completions.",
            "inputs": {
                str(p): sha256_file(p) for p in [BASE, ALT, Path("experiments/r37/diagnose.py")]
            },
        },
    )
    results = []
    for k, path in enumerate((ALT, BASE)):
        g = Paired(k)
        z = np.array([[r[j] for j in ("x", "y", "theta")] for r in json.loads(path.read_bytes())])
        x = chart(g, z)
        slack = g.b - g.a[:, :45] @ x
        slack[30:] += (min_enclosing_circle(z[:, :2], z[:, 2])[2] - g.model.state.radius) * 1e6
        t = x @ g.modes
        sample = response(g)
        delta = np.array([r["slack"] for r in sample])
        print(
            k,
            t,
            "lowest",
            slack[:30].min(),
            "negative corrections",
            [
                (g.model.edges[i].tolist(), round(float(delta[:, i].min()), 4))
                for i in range(30)
                if delta[:, i].min() < -0.002
            ],
            flush=True,
        )
        results.append(
            {
                "motions": t.tolist(),
                "pairs": g.model.edges.tolist(),
                "sample": sample,
                "pair_slacks": slack[:30].tolist(),
            }
        )
    write_report(
        out / "result.json",
        {
            "charts": results,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
