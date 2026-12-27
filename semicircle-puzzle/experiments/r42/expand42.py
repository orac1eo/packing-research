"""Look for other outer completions around a rejected printed core."""

import json
import time
from collections import Counter

import numpy as np
from batch41 import CAP, CPP, complete
from metric42 import HERE, Metric
from pilot41 import (
    BASE,
    BEST,
    RUNS,
    SUPPORT,
    Shell,
    begin,
    input_bank,
    try_pose,
    verify,
    write_report,
)
from recover42 import SOURCE

OUT = RUNS / "r42c_expand"


def groups(bank, ref):
    # Vary angle 9 and the relative tilt on the same four relative centers.
    for dt in (0, -1, 1, -2, 2):
        tasks = np.tile(ref, (7, 1))
        tasks[:, 9] += dt
        tasks[:, 10] = np.arange(7)
        yield tasks
    # Test multiple printed assignments near the original absolute orientation.
    ids = np.argsort(abs(bank[:, 0] - ref[0]), kind="stable")
    for row in bank[ids[1:65]]:
        tasks = np.tile(row, (7, 1))
        tasks[:, 10] = np.arange(7)
        yield tasks


def main():
    ref = np.array(json.loads((SOURCE / "result.json").read_bytes())["nearest"]["row"])
    bank = np.load(input_bank(0))
    assert np.array_equal(bank[np.argmin(abs(bank[:, 0] - ref[0])), :10], ref[:10])
    configs = [(False, 480, 0.091), (True, 240, 0.096), (True, 137, 0.112), (False, 720, 0.125)]
    cfg = {
        "seed": "deterministic",
        "budget_s": 220,
        "configs": configs,
        "limit": 3600000,
        "trust": 2250,
        "target": SUPPORT + 5e-10,
        "pad": 0.004,
        "reuse": 0,
        "branch": 0,
    }
    begin(
        OUT,
        BASE,
        cfg,
        "Expanded shell around rejected core",
        "An alternate residual or tilt survives both wall and area filters.",
        [
            HERE / "expand42.py",
            HERE / "metric42.py",
            HERE.parent / "r41/batch41.py",
            HERE.parent / "r41/pilot41.py",
            CPP,
            input_bank(0),
            SOURCE / "result.json",
        ],
    )
    wall, cpu = time.perf_counter(), time.process_time()
    models = [
        (Metric if metric else Shell)(0, spread, cfg["trust"]) for metric, spread, _ in configs
    ]
    counts = Counter()
    state = {
        "counts": counts,
        "best_official_radius": BEST,
        "source_official_radius": BEST,
        "nearest": None,
    }
    logs = []
    with (OUT / "grid.jsonl").open("w") as log:
        for i, tasks in enumerate(groups(bank, ref)):
            for j, (g, (_, _, r)) in enumerate(zip(models, configs, strict=True)):
                if time.process_time() - cpu > 208:
                    break
                g.pad[:] = cfg["pad"]
                g.pad[g.fixed_pairs] = 0.00035
                stats, trials = complete(g, tasks, {**cfg, "radius": r})
                row = {
                    "group": i,
                    "profile": j,
                    "core": tasks[0, :10].tolist(),
                    "stats": stats.tolist(),
                }
                logs.append(row)
                counts.update(
                    tasks=len(tasks),
                    nodes=int(stats[:, 0].sum()),
                    leaves=len(trials),
                    caps=int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= CAP)).sum()),
                )
                for idx, pose in trials:
                    try_pose(g, pose, tasks[idx], len(logs) - 1, state, log, OUT)
                write_report(OUT / "progress.json", state)
            if i % 4 == 0:
                print(i, time.process_time() - cpu, counts, flush=True)
            if time.process_time() - cpu > 208:
                break
    write_report(OUT / "trees.json", logs)
    state.update(search_wall_s=time.perf_counter() - wall, search_cpu_s=time.process_time() - cpu)
    write_report(OUT / "result.json", verify(OUT, state))


if __name__ == "__main__":
    main()
