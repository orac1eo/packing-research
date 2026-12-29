"""Widen a residual window while preserving the original least-squares center."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from audit45 import HERE, declare, pose, trial
from check45 import CONTROL
from paired import FIXED, RUNS, write_report
from pilot41 import Shell, parameters
from volume40 import EMBED


def within(fit: np.ndarray, axis: np.ndarray, scale: float) -> np.ndarray:
    """Project an axis into range(fit) with its last two coordinates constrained to zero."""
    q = np.linalg.qr(fit, mode="complete")[0]
    complement = q[: len(axis), fit.shape[1] :]
    projected = axis - complement @ np.linalg.lstsq(complement, axis, rcond=None)[0]
    norm = np.linalg.norm(projected)
    if norm < 1e-8 or not 0 < scale <= 1:
        raise ValueError("A nonzero projection and positive contraction are required.")
    u = projected / norm
    return np.eye(len(axis)) + (scale - 1) * np.outer(u, u)


class Projected(Shell):
    scale = 0.5

    def __init__(self, branch: int, spread: float, trust: float):
        super().__init__(branch, spread, trust)
        wall = self.w[:, None] * self.a[:, 45:47]
        wall[:30] = 0
        wall[FIXED] = 0
        axis = wall @ wall.sum(axis=0)
        self.projection = within(self.fit @ EMBED, axis, self.scale)
        self.fit[:41] = self.projection @ self.fit[:41]

    def residual_metric(self, weight: np.ndarray) -> np.ndarray:
        return weight @ self.projection.T


def main(out: Path) -> None:
    refs = json.loads(CONTROL.read_bytes())["records"]
    cfg = parameters(4101)
    files = [
        CONTROL,
        HERE / "check45.py",
        HERE / "projected45.py",
        *[Path(r["path"]) for r in refs],
    ]
    declare(
        out,
        "Contraction within the attainable residual subspace",
        "The projected radial direction recovers another control without losing any old one.",
        files,
        16,
        parameters=cfg,
        target="pinned score plus 1e-9",
        shared="16 CPU seconds from the unused portion of r45b_controls",
    )
    start, cpu = time.monotonic(), time.process_time()
    records = []
    for k in (0, 1):
        g = Projected(k, cfg["spread"], cfg["trust"])
        g.pad[:] = cfg["pad"]
        g.pad[g.fixed_pairs] = 0.00035
        for rec in refs:
            if rec["branch"] != k:
                continue
            q = trial(g, pose(Path(rec["path"])), rec["score"] + 1e-9, cfg)
            records.append(
                {
                    "path": rec["path"],
                    "branch": k,
                    "old_residual": rec["residual"],
                    "new_residual": q["residual"],
                    "old_recovered": rec["recovered"],
                    "new_recovered": q["recovered"],
                    "old_nodes": rec["nodes"],
                    "new_nodes": q["nodes"],
                    "cap": q["cap"],
                    "predicted": q["predicted"],
                }
            )
            if time.process_time() - cpu > 14:
                break
        print(k, time.process_time() - cpu, flush=True)
    write_report(
        out / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r45b_projected")
    main(parser.parse_args().out)
