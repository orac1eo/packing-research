"""Evaluate the quadratic approximation at held-out tangent displacements."""

import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from curved import DATA, SCALE, Curved
from diagnose import chart
from paired import RUNS, sha256_file, write_report
from r13c_stress import flexes
from r14a import restore

OUT = RUNS / "r38a_holdout"


def evaluate(k):
    g = Curved(k)
    basis = flexes(g.a)
    records = []
    for length in [200, 500, 800]:
        for angle in np.arange(12) * np.pi / 6 + np.pi / 12:
            t = length * np.array([np.cos(angle), np.sin(angle)])
            delta = basis[:-1].T @ g.modes @ t
            ref, _ = restore(g.model, basis, delta * 1e-6)
            result = {"t": t.tolist(), "length": length}
            if ref is not None:
                z = chart(g, ref.state.placements)
                linear = g.b[:30] - g.a[:30, :45] @ z
                a, b = z @ g.modes / SCALE
                curved = linear - g.quad[:, :3] @ np.array([a * a, 2 * a * b, b * b])
                result.update(
                    linear_error=max(abs(linear)),
                    quadratic_error=max(abs(curved)),
                    min_before=min(linear),
                    min_after=min(curved),
                    linear_pass=bool(np.all(linear + g.pad >= 0)),
                    quadratic_pass=bool(np.all(curved + g.pad >= 0)),
                )
            records.append(result)
    return {"modes": g.modes.tolist(), "records": records}


def main():
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 35,
            "method": "Unrounded tangent holdout at twelve directions and three lengths",
            "hypothesis": "Quadratic pair costs prevent false rejections on restored equalities.",
            "inputs": {str(p): sha256_file(p) for p in [DATA, Path("experiments/r38/accuracy.py")]},
        },
    )
    charts = [evaluate(k) for k in (0, 1)]
    write_report(
        OUT / "result.json",
        {
            "charts": charts,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )
    for length in [200, 500, 800]:
        rows = [
            r for c in charts for r in c["records"] if r["length"] == length and "min_after" in r
        ]
        print(
            length,
            len(rows),
            sum(r["linear_pass"] for r in rows),
            sum(r["quadratic_pass"] for r in rows),
            np.median([r["linear_error"] for r in rows]),
            np.median([r["quadratic_error"] for r in rows]),
        )


if __name__ == "__main__":
    main()
