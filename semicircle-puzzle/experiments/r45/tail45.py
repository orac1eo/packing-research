"""Widen the shell using measured pair reserves from the normal-distance replay."""

import argparse
import json
from pathlib import Path

import numpy as np
from calibration45 import HERE, OUT
from pilot41 import BEST, RUNS, SUPPORT, Shell, parameters, run

NORMALS = OUT / "result.json"


def reserves(k: int) -> np.ndarray:
    """Heuristic reserves, in spatial grid steps. No global error bound is claimed."""
    records = json.loads(NORMALS.read_bytes())["grids"]
    sample = np.array([r["model_minus_actual"] for r in records if r["branch"] == k])
    return np.maximum(0.005, 0.001 + np.max(abs(sample), axis=0) * 1.6)


def settings(seed: int) -> dict:
    k = (seed - 4531) % 2
    tail = seed >= 4533
    cfg = parameters(4101)
    cfg.update(
        seed=seed,
        branch=k,
        part=0,
        workers=1,
        block=4608 if tail else 1152,
        budget_s=480,
        target=BEST - 1e-10 if tail else SUPPORT + 4e-10,
        radius=0.077 if tail else 0.084,
        trust=1450 if tail else 1750,
        spread=405 if tail else 465,
        pad=reserves(k).tolist(),
        fixed_pad=0.0016,
        limit=350000,
        skip_previous=tail,
        previous=str(RUNS / f"r41d_s{4111 + k}/visited.npy"),
        method="Wide residual search with measured contact reserves",
        hypothesis="Wider shell windows recover all archived controls and a competitive new vector.",
    )
    return cfg


def unseen(rank: np.ndarray, bank: np.ndarray, cfg: dict) -> np.ndarray:
    """The first pilot revisits only priority blocks. Its companion extends coverage."""
    return rank[~np.isin(rank, np.load(cfg["previous"]))]


def configure(g: Shell, cfg: dict) -> None:
    g.pad[:] = cfg["pad"]
    g.pad[g.fixed_pairs] = cfg["fixed_pad"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(4531, 4535))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    cfg = settings(args.seed)
    run(
        args.out or RUNS / f"r45d_s{args.seed}",
        cfg,
        extra=[HERE / "tail45.py", NORMALS, Path(cfg["previous"])],
        selector=unseen if cfg["skip_previous"] else None,
    )
