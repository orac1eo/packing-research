"""Matched archive replay using the conditional free-wall centroid."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from audit45 import HERE, declare, pose, task_for, trial
from marginal45 import Polygon
from paired import FIXED, RUNS, write_report
from pilot41 import Shell, parameters
from priority41 import OUT, input_bank

CONTROL = RUNS / "r45b_controls/result.json"


class Centroid(Shell):
    def __init__(self, branch: int, spread: float, trust: float):
        super().__init__(branch, spread, trust)
        self.walls = np.setdiff1d(np.arange(30, 41), FIXED)
        self.active = np.setdiff1d(np.arange(41), FIXED + self.fixed_pairs)
        w = self.walls
        self.polygon = Polygon(self.N, self.w[w, None] * self.a[w, 45:47])
        self.latest = None

    def residual_metric(self, weight: np.ndarray) -> np.ndarray:
        h = (weight[:, FIXED] + self.mean) / self.w[FIXED]
        s = (weight[:, self.active] + self.mean).sum(axis=1)
        one, two, delta = self.polygon.integrate(h, np.maximum(s, 1e-6))
        weight[:, self.walls] -= delta
        self.latest = one, two, delta, s
        return weight


def main(out: Path):
    refs = json.loads(CONTROL.read_bytes())["records"]
    cfg = parameters(4101)
    files = [CONTROL, HERE / "check45.py", HERE / "marginal45.py"]
    files.extend(Path(r["path"]) for r in refs)
    for k in (0, 1):
        files.extend((OUT / f"tasks{k}.npy", input_bank(k)))
    declare(
        out,
        "Matched translation-volume centroid and R41 fixed vertex",
        "The analytic centroid lowers the median residual and recovers an additional grid.",
        files,
        40,
        parameters=cfg,
        target="pinned score plus 1e-9",
    )
    start, cpu = time.monotonic(), time.process_time()
    records = []
    for k in (0, 1):
        g = Centroid(k, cfg["spread"], cfg["trust"])
        g.pad[:] = cfg["pad"]
        g.pad[g.fixed_pairs] = 0.00035
        bank = np.load(input_bank(k))
        rank = np.argsort(np.load(OUT / f"tasks{k}.npy")) + 1
        print(
            "branch",
            k,
            "objective",
            g.polygon.c,
            "fixed",
            g.N,
            "free",
            g.polygon.free,
            "area",
            g.polygon.area,
            flush=True,
        )
        for rec in refs:
            if rec["branch"] != k:
                continue
            p = pose(Path(rec["path"]))
            task = task_for(g, p)
            idx = np.flatnonzero((bank[:, :10] == task[:, :10]).all(axis=1))
            q = trial(g, p, rec["score"] + 1e-9, cfg)
            one, two, move, s = g.latest
            row = {
                "path": rec["path"],
                "branch": k,
                "score": rec["score"],
                "old_residual": rec["residual"],
                "new_residual": q["residual"],
                "old_recovered": rec["recovered"],
                "new_recovered": q["recovered"],
                "old_nodes": rec["nodes"],
                "new_nodes": q["nodes"],
                "cap": q["cap"],
                "predicted": q["predicted"],
                "relative_volume": float((1 + one + two)[0]),
                "one": float(one[0]),
                "two": float(two[0]),
                "shift": move[0].tolist(),
                "slack": float(s[0]),
                "task": task[0].tolist(),
                "priority_rank": int(rank[6 * idx[0] + q["tilt"]]) if len(idx) else None,
            }
            records.append(row)
            print(row, flush=True)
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
    parser.add_argument("--out", type=Path, default=RUNS / "r45b_centroid")
    main(parser.parse_args().out)
