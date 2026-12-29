"""Extend the high-residual search with a center-preserving radial expansion."""

import argparse
import json
from pathlib import Path

import numpy as np
from bench46 import OUT
from order46 import HERE, reverse_dual
from paired import RUNS
from pilot41 import BEST, SUPPORT, run
from projected45 import Projected
from tail45 import NORMALS, settings

BENCHMARK = OUT / "result.json"


class DualProjected(Projected):
    reduce_basis = staticmethod(reverse_dual)


def costs(branch: int) -> np.ndarray:
    """Return one CPU total per traversal, restricted to the same bank tasks."""
    rows = json.loads(BENCHMARK.read_bytes())["records"]
    samples = [
        [r["cpu_s"] for r in row["results"]]
        for row in rows
        if row["group"] == "bank" and row["branch"] == branch
    ]
    if len(samples) < 3:
        raise ValueError("Too few paired timings")
    return np.sum(samples, axis=0)


def filtered(rank: np.ndarray, bank: np.ndarray, cfg: dict) -> np.ndarray:
    """Skip all tasks visited by the two previous wide pilots on this branch."""
    prior = np.concatenate([np.load(p) for p in cfg["previous"]])
    return rank[~np.isin(rank, prior)]


def config(seed: int) -> dict:
    k = (seed - 4631) % 2
    tail = seed >= 4633
    cfg = settings(4531 + k)
    timings = costs(k)
    cfg.update(
        seed=seed,
        budget_s=600,
        part=0,
        workers=1,
        block=6144 if tail else 2304,
        target=BEST - 1e-10 if tail else SUPPORT + 3e-10,
        spread=390 if tail else 410,
        radius=0.075 if tail else 0.085,
        trust=1450 if tail else 1650,
        limit=380000,
        dual=bool(timings[1] < timings[0]),
        scale=Projected.scale,
        skip_previous=tail,
        previous=[str(RUNS / f"r45d_s{n + k}/visited.npy") for n in (4531, 4533)],
        method="Matched basis order and projected radial shell",
        hypothesis="A wide projected residual search with the faster order gives an improved grid.",
    )
    return cfg


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=range(4631, 4635))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    cfg = config(args.seed)
    run(
        args.out or RUNS / f"r46d_s{args.seed}",
        cfg,
        extra=[
            HERE / "pilot46.py",
            HERE / "order46.py",
            BENCHMARK,
            NORMALS,
            HERE.parent / "r45/tail45.py",
            HERE.parent / "r45b/projected45.py",
            *[Path(p) for p in cfg["previous"]],
        ],
        model=DualProjected if cfg["dual"] else Projected,
        selector=filtered if cfg["skip_previous"] else None,
    )
