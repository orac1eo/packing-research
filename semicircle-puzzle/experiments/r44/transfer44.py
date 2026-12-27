"""Measure the competition tolerance gain on the new, geometrically distant starts."""

import time

import numpy as np
from _ledger import now_utc
from actions44 import HERE
from branch import State, descend
from joint44 import RUNS, load
from r6_area import write_report
from r35b.control import signature

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file

OUT = RUNS / "r44d_transfer"
SOURCES = [
    RUNS / "r44a_refit/candidate.json",
    RUNS / "r44c_refine/distinct.json",
    RUNS / "r44b_check/r44b_s4412_fan.json",
]


def main():
    OUT.mkdir()
    scripts = [HERE / "transfer44.py", HERE.parent / "r35/branch.py", HERE / "joint44.py"]
    write_report(
        OUT / "manifest.json",
        {
            "method": "Continuous polygon constraints on three newly fitted geometries",
            "hypothesis": "The tolerance gain on a different graph can close its strict radius deficit.",
            "seed": "deterministic",
            "budget_cpu_s": 144,
            "created_utc": now_utc(),
            "sources": {str(p): sha256_file(p) for p in [*SOURCES, *scripts]},
        },
    )
    wall, cpu = time.monotonic(), time.process_time()
    records = []
    for path in SOURCES:
        if time.process_time() - cpu > 125:
            break
        z = load(path)
        cx, cy, r = min_enclosing_circle(z[:, :2], z[:, 2])
        state = State(z, np.array([cx, cy]), r)
        deadline = min(cpu + 137, time.process_time() + 38)
        result, info = descend(state, deadline)
        info.update(
            source=str(path),
            before=r,
            placements=result.placements.tolist(),
            center=result.center.tolist(),
            signature=signature(result.placements, result.center, result.radius),
        )
        records.append(info)
        print(path, info["radius"], info["max_area"], info["status"], flush=True)
        write_report(OUT / "fits.json", {"fits": records})
    write_report(
        OUT / "result.json",
        {"fits": records, "cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - wall},
    )


if __name__ == "__main__":
    main()
