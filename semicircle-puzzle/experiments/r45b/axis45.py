"""Enlarge only the displacement direction that changes the total available slack."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from audit45 import HERE, declare, pose, trial
from check45 import CONTROL
from paired import FIXED, RUNS, write_report
from pilot41 import Shell, parameters


def radial(a: np.ndarray, w: np.ndarray, scale: float = 0.5):
    """Rank-one residual map in the weighted translation direction of greatest slack change."""
    wall = (w[:, None] * a[:, 45:47]).copy()
    wall[:30] = 0
    wall[FIXED] = 0
    direction = wall @ wall.sum(axis=0)
    unit = direction / np.linalg.norm(direction)
    return np.eye(len(w)) + (scale - 1) * np.outer(unit, unit)


class Radial(Shell):
    def __init__(self, branch: int, spread: float, trust: float):
        super().__init__(branch, spread, trust)
        self.projection = radial(self.a, self.w)
        self.fit[:41] = self.projection @ self.fit[:41]

    def residual_metric(self, weight: np.ndarray) -> np.ndarray:
        return weight @ self.projection.T


def main(out: Path) -> None:
    refs = json.loads(CONTROL.read_bytes())["records"]
    cfg = parameters(4101)
    files = [
        CONTROL,
        HERE / "check45.py",
        HERE / "axis45.py",
        HERE.parent / "r44/float44.py",
        *[Path(r["path"]) for r in refs],
    ]
    declare(
        out,
        "Single weighted translation axis versus both R44 axes",
        "The radial axis restores at least one missed control with fewer nodes than R44.",
        files,
        25,
        parameters=cfg,
        target="pinned score plus 1e-9",
    )
    start, cpu = time.monotonic(), time.process_time()
    from float44 import Floating

    records = []
    for k in (0, 1):
        for cls in (Radial, Floating):
            g = cls(k, cfg["spread"], cfg["trust"])
            g.pad[:] = cfg["pad"]
            g.pad[g.fixed_pairs] = 0.00035
            for rec in refs:
                if rec["branch"] != k:
                    continue
                q = trial(g, pose(Path(rec["path"])), rec["score"] + 1e-9, cfg)
                record = {
                    "path": rec["path"],
                    "branch": k,
                    "method": cls.__name__,
                    "old_residual": rec["residual"],
                    "new_residual": q["residual"],
                    "old_recovered": rec["recovered"],
                    "new_recovered": q["recovered"],
                    "old_nodes": rec["nodes"],
                    "new_nodes": q["nodes"],
                    "cap": q["cap"],
                    "predicted": q["predicted"],
                }
                records.append(record)
                if time.process_time() - cpu > 22:
                    break
            print(k, cls.__name__, time.process_time() - cpu, flush=True)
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
    parser.add_argument("--out", type=Path, default=RUNS / "r45b_axis")
    main(parser.parse_args().out)
