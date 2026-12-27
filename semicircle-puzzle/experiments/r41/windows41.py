"""Stress the residual window and the contact screen separately."""

import argparse
import json
from pathlib import Path

import numpy as np
from curved import DATA, SCALE
from pilot41 import BEST, HERE, RUNS, Shell, parameters, run
from volume40 import curvature


class Offset(Shell):
    """Recenter only the enumeration ball, keeping all constraints unchanged."""

    def __init__(self, branch, spread, trust):
        super().__init__(branch, spread, trust)
        data = json.loads(DATA.read_bytes())["charts"][branch]["sample"]
        x, y = np.array([p["t"] for p in data]).T / SCALE
        samples = np.array([p["slack"] for p in data])
        h = np.linalg.lstsq(np.column_stack([x * x, 2 * x * y, y * y]), samples, rcond=None)[0]
        covariance = 0.26 / 62 * np.linalg.inv(curvature(self, branch))
        moment = np.array([covariance[0, 0], 2 * covariance[0, 1], covariance[1, 1]])
        self.mean = self.mean + self.w * (moment @ h)


def settings(seed):
    cfg = parameters(4101)
    cfg.update(
        seed=seed,
        branch=(seed - 4111) % 2,
        part=0,
        workers=1,
        block=16000,
        target=BEST - 5e-10,
        budget_s=180,
        reuse=1400,
    )
    if seed < 4113:
        cfg.update(radius=0.077, trust=1550, spread=545, pad=0.005, window="recenter")
    else:
        cfg.update(radius=0.069, trust=1220, spread=370, pad=0.018, window="contact")
    return cfg


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(4111, 4115))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(
        args.out or RUNS / f"r41d_s{args.seed}",
        settings(args.seed),
        extra=[HERE / "windows41.py", Path("experiments/r40/volume40.py")],
        model=Offset if args.seed < 4113 else Shell,
    )
