"""Full finite-domain checks with each pose kept intact."""

from __future__ import annotations

import sys
import tempfile
import time
from pathlib import Path

from bounds26 import dual_rows
from local42 import CUTS, RUNS, SLOPE_CODE, begin, save, system
from proof import timing
from replay42 import EXTRA, read
from run34 import CODE, build, solve

OUT = RUNS / "r42b_domain"
RUN34 = Path("experiments/r34/run34.py")
PROJECTIONS = Path("experiments/r26/bounds26.py")


def run(check):
    start, cpu = time.perf_counter(), timing()
    if not check:
        begin(
            OUT,
            89,
            "Pose-domain propagation and signed integer dual bounds",
            "Keeping center and angle together closes width three or more at the new graph.",
            CUTS,
            EXTRA,
            SLOPE_CODE,
            CODE,
            RUN34,
            PROJECTIONS,
        )
    a, b, k = system(read(CUTS), read(EXTRA), verify=True)
    assert a.shape == (109, 45)
    assert (a[:, 26] != 0).any()
    assert (k.reshape(15, 3)[:, 2] == 7).all()
    k.reshape(15, 3)[:, :2] *= 2
    a, b = dual_rows(a, b, k)
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(tmp)
        plan = [(2, False, 3), (3, False, 12), (4, False, 20), (2, True, 20), (5, False, 18)]
        if check:
            plan = [
                (r["width"], bool(r["span"]), max(10, 4 * r["wall_s"]))
                for r in read(OUT / "result.json")["cases"]
                if r["status"] == "excluded"
            ]
        for width, absolute, limit in plan:
            if not check:
                limit = min(limit, 84 + cpu - timing())
                if limit < 1:
                    break
            r = solve(exe, (a, b, k), width, absolute, limit)
            print(r, flush=True)
            results.append(r)
            if not check and r["status"] == "limited" and width == 3:
                break
    if check:
        expected = [r for r in read(OUT / "result.json")["cases"] if r["status"] == "excluded"]
        assert len(results) == len(expected) > 0
        for r, base in zip(results, expected, strict=True):
            assert all(r[n] == base[n] for n in ("sha256", "nodes", "status", "rows"))
    else:
        save(
            OUT / "result.json",
            {"cases": results, "wall_s": time.perf_counter() - start, "cpu_s": timing() - cpu},
        )
    print(time.perf_counter() - start, timing() - cpu, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    run("--check" in sys.argv)
