"""Visit individual printed core and relative tilt combinations in ranked blocks."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from batch41 import CAP, CPP, complete
from curved import DATA
from geometric import check_angles
from paired import RUNS, sha256_file, write_report
from pilot40 import Shell
from priority41 import BASE, BEST, HERE, OUT, SUPPORT, input_bank
from r6_area import verify
from r7_contacts import begin, checkpoint

from semipack.geometry import min_enclosing_circle
from semipack.io import write_candidate
from semipack.official import score_file


def schedule(bank, rank, cfg):
    """Partition by contiguous angles within each priority block."""
    block = cfg["block"]
    for i in range(0, len(rank), block):
        group = rank[i : i + block]
        ids = group // 6
        order = np.lexsort((group % 6, ids, bank[ids, 0]))
        select = np.array_split(order, cfg["workers"])[cfg["part"]]
        for j in range(0, len(select), 192):
            selected = select[j : j + 192]
            tasks = bank[ids[selected]].copy()
            tasks[:, 10] = group[selected] % 6
            yield tasks, selected + i


def try_pose(g, p, task, rank, state, log, out):
    counts = state["counts"]
    if max(abs(p[:, 2])) > np.pi:
        counts["skips"] += 1
        return
    q, areas, change = check_angles(p, g.model.pairs)
    actual = p if q is None else q
    radius = min_enclosing_circle(actual[:, :2], actual[:, 2])[2]
    counts.update(
        below_leader=int(radius < SUPPORT), smaller=int(radius < BEST), area_pass=int(q is not None)
    )
    info = {
        "priority_index": int(rank),
        "row": task.tolist(),
        "radius": radius,
        "max_area": float(max(areas)),
        "angle8": change,
        "bad": g.model.edges[areas > 1e-6].tolist(),
    }
    best = state["best_official_radius"]
    if q is not None and radius < best + 1e-9:
        state["best_official_radius"] = checkpoint(out, q, best, counts, log, info)
    if (
        q is None
        and radius < BEST
        and (not state["nearest"] or max(areas) < state["nearest"]["max_area"])
    ):
        file = out / "rejected.json"
        info["sha256"] = write_candidate(
            file, [dict(zip(("x", "y", "theta"), r, strict=True)) for r in p]
        )
        verdict = score_file(file)
        info["errors"] = verdict.errors
        state["nearest"] = info
        if verdict.valid:
            state["best_official_radius"] = checkpoint(out, p, best, counts, log, info)


def run(out, cfg, extra=(), model=Shell, selector=None, *, schedule_files=None):
    k = cfg["branch"]
    bank_path, rank_path = schedule_files or (input_bank(k), OUT / f"tasks{k}.npy")
    cfg["bank_sha256"] = sha256_file(bank_path)
    cfg["schedule_sha256"] = sha256_file(rank_path)
    begin(
        out,
        BASE,
        cfg,
        cfg.get("method", "Batched conditional search"),
        cfg.get(
            "hypothesis", "Separate tilt priorities yield new complete grids below the incumbent."
        ),
        [CPP, DATA, HERE / "batch41.py", HERE / "priority41.py", HERE / "pilot41.py", *extra],
    )
    start, cpu = time.perf_counter(), time.process_time()
    bank = np.load(bank_path)
    rank = np.load(rank_path)
    if selector is not None:
        rank = selector(rank, bank, cfg)
    g = model(k, cfg["spread"], cfg["trust"])
    g.pad[:] = cfg["pad"]
    g.pad[g.fixed_pairs] = cfg.get("fixed_pad", 0.00035)
    counts = Counter()
    state = {
        "counts": counts,
        "best_official_radius": BEST,
        "source_official_radius": BEST,
        "nearest": None,
        "by_tilt": [0] * 6,
    }
    visited = []
    with (out / "grid.jsonl").open("w") as log:
        for tasks, positions in schedule(bank, rank, cfg):
            if time.perf_counter() - start > cfg["budget_s"] - 3:
                break
            stats, poses = complete(g, tasks, cfg)
            visits = rank[positions]
            visited.append(visits)
            counts.update(
                tasks=len(tasks),
                nodes=int(stats[:, 0].sum()),
                leaves=len(poses),
                outside=int(sum(tasks[:, 11] == 0)),
                caps=int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= CAP)).sum()),
            )
            state["by_tilt"] = (
                np.array(state["by_tilt"]) + np.bincount(tasks[:, 10], minlength=6)
            ).tolist()
            for idx, p in poses:
                try_pose(g, p, tasks[idx], positions[idx], state, log, out)
            if len(visited) % 12 == 1 or poses:
                write_report(out / "progress.json", state)
    np.save(out / "visited.npy", np.concatenate(visited))
    state.update(
        search_wall_s=time.perf_counter() - start,
        search_cpu_s=time.process_time() - cpu,
        basis_count=g.reductions,
        visited_sha256=sha256_file(out / "visited.npy"),
    )
    write_report(out / "search.json", state)
    write_report(out / "result.json", verify(out, state))
    print(cfg["seed"], state["best_official_radius"], counts)


def parameters(seed):
    return {
        "seed": seed,
        "branch": (seed - 4101) // 3,
        "part": (seed - 4101) % 3,
        "workers": 3,
        "block": 120000,
        "budget_s": 300,
        "target": SUPPORT + 3e-10,
        "radius": 0.065,
        "spread": 385,
        "trust": 1150,
        "limit": 130000,
        "reuse": 1700,
        "pad": 0.0035,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(4101, 4107))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(args.out or RUNS / f"r41c_s{args.seed}", parameters(args.seed))
