"""Ablate blocks of integrality constraints for the one-step support change."""

import argparse
import time
from pathlib import Path

from companions import (
    STAGES,
    TARGET,
    Slices,
    linear_problem,
    now_utc,
    sha256_file,
    solve,
    write_report,
)

BLOCKS = {"A": (0, 3, 6, 7), "B": (2, 4, 5, 10, 11, 12), "C": (13, 14)}


def ablations():
    for key in ("A", "B", "C", "AB", "AC", "BC"):
        yield key, [body for block in key for body in BLOCKS[block]]
    bodies = sorted(sum(BLOCKS.values(), ()))
    for omit in bodies:
        yield f"release_{omit}", [body for body in bodies if body != omit]


def main(out: Path):
    start, cpu = time.perf_counter(), time.process_time()
    out.mkdir()
    sources = [Path("experiments/r21") / name for name in ("companions.py", "blocks.py")]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_cpu_s": 95,
            "threads": 1,
            "seed": "deterministic",
            "source": "experiments/runs/r22_projection/main/manifest.json",
            "scripts": {str(p): sha256_file(p) for p in sources},
            "shift": [1, 0],
            "bodies": dict(ablations()),
            "mip_limit_s": 6,
        },
    )
    problem = linear_problem(Slices(455, 0.008, 950), float(TARGET))
    runs = {}
    for label, bodies in ablations():
        if time.process_time() - cpu > 87:
            break
        STAGES[label] = tuple(3 * b + k for b in bodies for k in range(3))
        runs[label] = solve(problem, (1, 0), label)
        print(label, runs[label], flush=True)
        write_report(
            out / "result.json",
            {
                "runs": runs,
                "wall_s": time.perf_counter() - start,
                "cpu_s": time.process_time() - cpu,
            },
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
