"""Compare two ways to aim the residual ball beyond the failed contacts."""

import argparse
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from angles42 import read_grid
from batch41 import CPP, complete
from control import ALT, rel
from paired import CORE
from pilot41 import BEST, RUNS, Shell, parameters, run, sha256_file, write_report
from priority41 import HERE as PRIOR

HERE = Path("experiments/r43")
NEAR = RUNS / "r41d_s4113/rejected.json"
CONTACTS = {4301: [(9, 14)], 4302: [(4, 10), (12, 14)]}
FILES = [HERE / "bias43.py", NEAR, ALT]


def settings(seed: int) -> dict:
    cfg = parameters(4101)
    cfg.update(
        seed=seed,
        part=0,
        workers=1,
        block=24000,
        trust=1510,
        spread=425,
        radius=0.077,
        limit=270000,
        pad=0.0115,
        target=BEST - 6e-10,
        contacts=CONTACTS[seed],
        shift=0.021,
        method="Directed slack transfer on the alternate graph",
        hypothesis="Targeting both moving conflicts produces more verified improvements.",
    )
    return cfg


def shift(g: Shell, pairs: list[tuple[int, int]], distance: float) -> np.ndarray:
    """Transfer weighted slack toward the selected pairs at equal Euclidean cost."""
    active = np.ones(41, dtype=bool)
    active[g.fixed_pairs] = False
    active[[30, 31, 33, 38, 39]] = False
    change = np.zeros(41)
    for pair in pairs:
        idx = g.model.edges.tolist().index(list(pair))
        if not active[idx]:
            raise ValueError("Fixed row")
        change[idx] = 1
    change[active] -= change[active].mean()
    return change * (distance / np.linalg.norm(change))


def model(cfg: dict):
    def build(k, spread, trust):
        g = Shell(k, spread, trust)
        g.mean = g.mean + shift(g, cfg["contacts"], cfg["shift"])
        return g

    return build


def controls():
    out = RUNS / "r43a_controls"
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "method": "Direct recovery at equal contact shift length",
            "hypothesis": "Both settings retain the alternate control and the relaxed rejection.",
            "budget_cpu_s": 40,
            "started": now_utc(),
            "inputs": {str(p): sha256_file(p) for p in [*FILES, PRIOR / "batch41.py", CPP]},
        },
    )
    wall, start = time.perf_counter(), time.process_time()
    results = []
    for seed in CONTACTS:
        cfg = settings(seed)
        g = model(cfg)(0, cfg["spread"], cfg["trust"])
        for file, target in ((ALT, 2.948526951268147), (NEAR, BEST - 5e-10)):
            p = rel(read_grid(file))
            row = np.r_[p[1, 2], p[CORE, :2].ravel(), p[9, 2], 0, 1]
            tasks = np.tile(row, (7, 1))
            tasks[:, 10] = np.arange(7)
            for pad in [cfg["pad"], 0.018]:
                g.pad[:] = pad
                g.pad[g.fixed_pairs] = 0.00035
                g.last = None
                stats, trials = complete(g, tasks, {**cfg, "target": target})
                matches = []
                for t, pose in trials:
                    delta = rel(pose) - p
                    if abs(delta[8, 2]) <= 3:
                        delta[8, 2] = 0
                    if not np.any(delta):
                        matches.append(t)
                results.append(
                    {
                        "seed": seed,
                        "file": str(file),
                        "target": target,
                        "pad": pad,
                        "nodes": int(stats[:, 0].sum()),
                        "leaves": len(trials),
                        "matches": matches,
                        "caps": int(sum(stats[:, 0] >= cfg["limit"])),
                    }
                )
                print(results[-1], flush=True)
    write_report(
        out / "result.json",
        {
            "cases": results,
            "cpu_s": time.process_time() - start,
            "wall_s": time.perf_counter() - wall,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[4300, 4301, 4302])
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.seed == 4300:
        controls()
    else:
        cfg = settings(args.seed)
        run(args.out or RUNS / f"r43a_s{args.seed}", cfg, extra=FILES, model=model(cfg))
