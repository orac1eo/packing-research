"""Search the discrete-support schedules and the remaining ranked tilt combinations."""

import argparse
from pathlib import Path

import numpy as np
from order46 import HERE as PRIOR
from pilot41 import BEST, RUNS, SUPPORT, Shell, run
from pilot46 import BENCHMARK, DualProjected, Projected
from pilot46 import config as previous
from priority41 import OUT
from tail45 import NORMALS

HERE = Path("experiments/r47")
BANDS = RUNS / "r46b_rank"


def band_files(k: int) -> list[Path]:
    return [BANDS / f"{name}{k}.npy" for name in ("narrow", "broad")]


def visits(k: int) -> list[Path]:
    return [
        RUNS / f"r{r}d_s{s + k}/visited.npy"
        for r, s in [
            (41, 4111),
            (42, 4213),
            (44, 4431),
            (45, 4531),
            (45, 4533),
            (46, 4631),
            (46, 4633),
        ]
    ]


def band_schedule(rank: np.ndarray, bands: list[np.ndarray]) -> np.ndarray:
    """Visit zero tilts from both bands before other tilts at the same physical cores."""
    target = np.concatenate(bands)
    if np.any(target % 6):
        raise ValueError("Expected tilt zero")
    _, order = np.unique(target, return_index=True)
    first = target[np.sort(order)]
    rest = rank[(rank % 6 != 0) & np.isin(rank // 6, first // 6)]
    return np.concatenate((first, rest))


def schedules(rank: np.ndarray, bank: np.ndarray, cfg: dict) -> np.ndarray:
    k = cfg["branch"]
    bands = band_schedule(rank, [np.load(p) for p in band_files(k)])
    if cfg["discrete"]:
        return bands
    exclude = np.concatenate([bands, *[np.load(p) for p in visits(k)]])
    return rank[~np.isin(rank, exclude)]


def config(seed: int) -> dict:
    k = (seed - 4701) % 2
    discrete = seed < 4731
    cfg = previous(4631 + k)
    cfg.update(
        seed=seed,
        discrete=discrete,
        target=BEST - 2e-10 if discrete else SUPPORT + 4e-10,
        prefix_offset=8 if discrete else 3,
        block=4608 if discrete else 18000,
        radius=0.081 if discrete else 0.075,
        trust=1660 if discrete else 1540,
        spread=410 if discrete else 390,
        budget_s=600,
        pad=np.maximum(cfg["pad"], 0.008 if discrete else 0.005).tolist(),
        previous=[] if discrete else [str(p) for p in visits(k)],
        skip_previous=not discrete,
        method="Discrete support schedules" if discrete else "Unvisited tilt combinations",
        hypothesis=(
            "Narrow arc hits locate more competitive printed packings."
            if discrete
            else "Previously unvisited wide-window tasks contain a smaller packing."
        ),
    )
    return cfg


def model(cfg: dict) -> type[Shell]:
    return DualProjected if cfg["dual"] else Projected


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=(4701, 4702, 4731, 4732))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    cfg = config(args.seed)
    arm = "a" if cfg["discrete"] else "d"
    run(
        args.out or RUNS / f"r47{arm}_s{args.seed}",
        cfg,
        extra=[
            HERE / "pilot47.py",
            PRIOR / "pilot46.py",
            PRIOR / "order46.py",
            HERE.parent / "r45b/projected45.py",
            HERE.parent / "r45/tail45.py",
            BENCHMARK,
            NORMALS,
            *band_files(cfg["branch"]),
            *[Path(p) for p in cfg["previous"]],
            OUT / f"tasks{cfg['branch']}.npy",
        ],
        model=model(cfg),
        selector=schedules,
    )
