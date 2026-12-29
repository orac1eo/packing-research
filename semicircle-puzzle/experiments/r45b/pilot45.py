"""Visit both translation-weighted schedules using a center-preserving radial expansion."""

import argparse
import time
from collections import Counter
from itertools import cycle
from pathlib import Path

import numpy as np
from audit45 import HERE, ROOT
from batch41 import CAP, CPP, complete
from curved import DATA
from paired import RUNS, A, B, sha256_file, write_report
from pilot41 import BASE, BEST, begin, input_bank, parameters, schedule, try_pose, verify
from projected45 import Projected
from rank45 import OUTPUT


def main(out: Path) -> None:
    ranks = [OUTPUT / "added0.npy", RUNS / "r45b_established/added1.npy"]
    paths = [input_bank(k) for k in (0, 1)]
    files = [HERE / f"{name}45.py" for name in ("audit", "pilot", "rank", "projected", "marginal")]
    files.extend(ROOT / f"r41/{name}41.py" for name in ("batch", "pilot", "priority"))
    cfg = parameters(4101)
    cfg.update(
        seed="deterministic",
        target=BEST - 1e-10,
        block=3072,
        workers=1,
        branch="both",
        spread=415,
        radius=0.077,
        pad=0.014,
        fixed_pad=0.0016,
        trust=1550,
        limit=320000,
        order="alternate batches, branch zero first",
        scale=Projected.scale,
        guard=9,
    )
    begin(
        out,
        BASE,
        cfg,
        "Additional shell volume and a projected radial residual",
        "A task with large additional translation volume can complete at an improved radius.",
        [*ranks, *paths, *files, CPP, A, B, DATA],
    )
    start, cpu = time.monotonic(), time.process_time()
    models = [Projected(k, cfg["spread"], cfg["trust"]) for k in (0, 1)]
    for g in models:
        g.pad[:] = cfg["pad"]
        g.pad[g.fixed_pairs] = cfg["fixed_pad"]
    rank = [np.load(path) for path in ranks]
    queues = [schedule(np.load(paths[k]), rank[k], cfg) for k in (0, 1)]
    counts = Counter()
    stats = [Counter(), Counter()]
    state = {
        "counts": counts,
        "branches": stats,
        "best_official_radius": BEST,
        "source_official_radius": BEST,
        "nearest": None,
    }
    visited = []
    with (out / "grid.jsonl").open("w") as log:
        for k, queue in enumerate(cycle((0, 1))):
            if time.monotonic() - start >= cfg["budget_s"] - cfg["guard"]:
                break
            batch = next(queues[queue], None)
            if batch is None:
                break
            tasks, positions = batch
            hits, poses = complete(models[queue], tasks, cfg)
            visits = rank[queue][positions]
            visited.append(np.column_stack((np.full_like(visits, queue), visits)))
            item = {
                "tasks": len(visits),
                "nodes": int(hits[:, 0].sum()),
                "leaves": len(poses),
                "caps": int(((hits[:, 0] >= cfg["limit"]) | (hits[:, 1] >= CAP)).sum()),
            }
            counts.update(item)
            stats[queue].update(item)
            for idx, p in poses:
                try_pose(models[queue], p, tasks[idx], positions[idx], state, log, out)
            if k % 12 == 0 or poses:
                write_report(out / "progress.json", state)
    np.save(out / "visited.npy", np.vstack(visited))
    state.update(
        search_wall_s=time.monotonic() - start,
        search_cpu_s=time.process_time() - cpu,
        basis_count=sum(g.reductions for g in models),
        visited_sha256=sha256_file(out / "visited.npy"),
    )
    write_report(out / "search.json", state)
    write_report(out / "result.json", verify(out, state))
    print(state, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r45b_pilot")
    main(parser.parse_args().out)
