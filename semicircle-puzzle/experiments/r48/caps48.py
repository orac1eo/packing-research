"""Aim a separate ball at each free slack while sharing the core factorization."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from batch41 import CAP, CPP, complete
from curved import DATA
from paired import FIXED, RUNS, sha256_file, write_report
from pilot41 import BASE, BEST, begin, schedule, try_pose, verify
from priority41 import HERE as BATCH
from priority41 import OUT, input_bank
from windows48 import FILES, HERE, config, model

BATCH_CORES = 12


def channels(fixed_pairs: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Unit excess on one free row, funded evenly by the other free rows."""
    rows = np.setdiff1d(np.arange(41), [*FIXED, *fixed_pairs])
    if len(rows) != 30:
        raise ValueError("Expected 30 movable constraints")
    eye = np.eye(41)[rows]
    return rows, eye - eye.mean(axis=0)


def displaced_model(cfg):
    class Displaced(model(cfg)):
        def __init__(self, k, spread, trust):
            super().__init__(k, spread, trust)
            self.rows, self.directions = channels(self.fixed_pairs)

        def residual_metric(self, weight):
            if len(weight) % len(self.rows):
                raise ValueError("Incomplete bundle of contact windows")
            grouped = weight.reshape(-1, len(self.rows), weight.shape[1])
            moved = grouped - cfg["shift"] * self.directions
            return super().residual_metric(moved.reshape(weight.shape))

    return Displaced


def shell(cfg):
    g = displaced_model(cfg)(cfg["branch"], cfg["spread"], cfg["trust"])
    g.pad[:] = cfg["pad"]
    g.pad[g.fixed_pairs] = cfg["fixed_pad"]
    return g


def bundles(g, tasks: np.ndarray, cfg: dict):
    """Yield solutions once per original task, across all contact directions."""
    size = len(g.rows)
    expanded = np.repeat(tasks, size, axis=0)
    stats, poses = complete(g, expanded, cfg)
    seen = set()
    unique = []
    for index, p in poses:
        i = index // size
        key = (i, np.rint(p.ravel() * 1e6).astype(np.int64).tobytes())
        if key not in seen:
            unique.append((i, p))
            seen.add(key)
    return stats.reshape(len(tasks), size, 2), unique


def run(out, cfg):
    k = cfg["branch"]
    rank_path, bank_path = OUT / f"tasks{k}.npy", input_bank(k)
    cfg.update(
        bank_sha256=sha256_file(bank_path),
        schedule_sha256=sha256_file(rank_path),
        bundle_size=BATCH_CORES,
    )
    begin(
        out,
        BASE,
        cfg,
        cfg["method"],
        cfg["hypothesis"],
        [
            *FILES,
            HERE / "caps48.py",
            CPP,
            DATA,
            *[BATCH / f for f in ("batch41.py", "pilot41.py", "priority41.py")],
        ],
    )
    t0, c0 = time.monotonic(), time.process_time()
    g = shell(cfg)
    bank, rank = np.load(bank_path), np.load(rank_path)
    counts = Counter()
    state = {
        "best_official_radius": BEST,
        "source_official_radius": BEST,
        "nearest": None,
        "counts": counts,
        "channels": g.rows.tolist(),
    }
    by_channel = np.zeros((len(g.rows), 2), dtype=np.int64)
    visited = []
    with (out / "grid.jsonl").open("w") as log:
        for tasks, positions in schedule(bank, rank, cfg):
            for i in range(0, len(tasks), BATCH_CORES):
                if time.monotonic() - t0 > cfg["budget_s"] - 4:
                    break
                select = slice(i, i + BATCH_CORES)
                block = tasks[select]
                stats, unique = bundles(g, block, cfg)
                visited.append(rank[positions[select]])
                by_channel += stats.sum(axis=0)
                counts.update(
                    tasks=len(block),
                    windows=len(block) * len(g.rows),
                    nodes=int(stats[:, :, 0].sum()),
                    leaves=int(stats[:, :, 1].sum()),
                    unique_leaves=len(unique),
                    caps=int(((stats[:, :, 0] >= cfg["limit"]) | (stats[:, :, 1] >= CAP)).sum()),
                )
                for j, p in unique:
                    try_pose(g, p, block[j], positions[i + j], state, log, out)
                if len(visited) % 100 == 1 or unique:
                    write_report(out / "progress.json", state)
            else:
                continue
            break
    np.save(out / "visited.npy", np.concatenate(visited))
    state.update(
        search_wall_s=time.monotonic() - t0,
        search_cpu_s=time.process_time() - c0,
        nodes_and_leaves=by_channel.tolist(),
        basis_count=g.reductions,
        visited_sha256=sha256_file(out / "visited.npy"),
    )
    write_report(out / "search.json", state)
    write_report(out / "result.json", verify(out, state))
    print(cfg["seed"], counts, state["best_official_radius"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=(4801, 4802))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(args.out or RUNS / f"r48a_s{args.seed}", config(args.seed))
