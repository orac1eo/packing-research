"""Search combinations of two free contact slacks in fixed-size bundles."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from batch41 import CAP, CPP, complete
from caps48 import channels
from paired import RUNS, sha256_file, write_report
from pilot41 import BASE, BEST, begin, schedule, try_pose, verify
from priority41 import OUT, input_bank
from tail45 import configure
from windows48 import FILES, config, model

HERE = Path("experiments/r49")
BUNDLE = 435
FILES49 = [
    *FILES,
    CPP,
    CPP.parent / "batch41.py",
    HERE / "pairs49.py",
    HERE.parent / "r48/caps48.py",
]


def directions(fixed_pairs):
    rows, one = channels(fixed_pairs)
    i, j = np.triu_indices(len(rows), k=1)
    return np.column_stack((rows[i], rows[j])), one[i] + one[j]


def parameters(seed):
    cfg = config(seed - 100)
    cfg.update(
        seed=seed,
        radius=0.0605,
        shift=0.0325,
        channels=BUNDLE,
        target=BEST - 1.5e-10,
        prefix_offset=5,
        block=4608,
        limit=48000,
    )
    return cfg


def shell(cfg):
    class Pairs(model(cfg)):
        def __init__(self, k, spread, trust):
            super().__init__(k, spread, trust)
            self.rows, self.delta = directions(self.fixed_pairs)
            self.delta *= cfg["shift"]

        def residual_metric(self, weight):
            if len(weight) != BUNDLE:
                raise ValueError("Expected every pair for one task")
            return super().residual_metric(weight - self.delta)

    g = Pairs(cfg["branch"], cfg["spread"], cfg["trust"])
    configure(g, cfg)
    return g


def bundle(g, task, cfg):
    expanded = np.repeat(task[None, :], BUNDLE, axis=0)
    stats, hits = complete(g, expanded, cfg)
    seen = {}
    for index, p in hits:
        key = np.rint(p.ravel() * 1e6).astype(np.int64).tobytes()
        seen.setdefault(key, (index, p))
    return stats, list(seen.values())


def run(out: Path, seed: int):
    cfg = parameters(seed)
    k = cfg["branch"]
    rank_path = OUT / f"tasks{k}.npy"
    begin(
        out,
        BASE,
        cfg,
        "Two-contact residual windows",
        "Two positive contact excesses find a grid missing from one-contact balls.",
        [*FILES49, input_bank(k), rank_path],
    )
    start, cpu = time.perf_counter(), time.process_time()
    bank, rank = np.load(input_bank(k)), np.load(rank_path)
    g = shell(cfg)
    counts = Counter()
    state = {
        "counts": counts,
        "nearest": None,
        "best_official_radius": BEST,
        "source_official_radius": BEST,
    }
    visited = []
    sums = np.zeros((BUNDLE, 2), dtype=np.int64)
    with (out / "grid.jsonl").open("w") as log:
        for tasks, indices in schedule(bank, rank, cfg):
            for task, i in zip(tasks, indices, strict=True):
                if time.perf_counter() - start > cfg["budget_s"] - 4:
                    break
                stats, poses = bundle(g, task, cfg)
                visited.append(rank[i])
                sums += stats
                counts.update(
                    tasks=1,
                    windows=BUNDLE,
                    nodes=int(stats[:, 0].sum()),
                    leaves=int(stats[:, 1].sum()),
                    unique_leaves=len(poses),
                    caps=int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= CAP)).sum()),
                )
                for _, p in poses:
                    try_pose(g, p, task, i, state, log, out)
                if len(visited) % 150 == 1 or poses:
                    write_report(out / "progress.json", state)
            else:
                continue
            break
    np.save(out / "visited.npy", np.array(visited))
    np.save(out / "channels.npy", np.column_stack((g.rows, sums)))
    state.update(
        search_wall_s=time.perf_counter() - start,
        search_cpu_s=time.process_time() - cpu,
        visited_sha256=sha256_file(out / "visited.npy"),
        channels_sha256=sha256_file(out / "channels.npy"),
    )
    write_report(out / "search.json", state)
    write_report(out / "result.json", verify(out, state))
    print(seed, counts)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=(4901, 4902))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    run(args.out or RUNS / f"r49a_s{args.seed}", args.seed)
