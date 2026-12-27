"""Reproduce the printed improvement and the counterexample to using only two tilts."""

import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from control import rel
from pilot40 import BASE, BEST, HERE, ROOT, RUNS, Shell, config, sha256_file, write_report
from recover40 import replay, settings

from semipack.official import score_file

WINNER = Path("solutions/round40_official.json")
MISSED = RUNS / "r15c_s1511/incumbents/0001.json"
RUN = RUNS / "r40c_s4002"


def pose(path):
    return np.array([[r[i] for i in ("x", "y", "theta")] for r in json.loads(path.read_bytes())])


def main():
    out = RUNS / "r40d_confirm"
    out.mkdir()
    cpu, start = time.process_time(), time.perf_counter()
    write_report(
        out / "manifest.json",
        {
            "method": "Fresh-basis replay, score repeats and tilt ablation",
            "started": now_utc(),
            "budget_cpu_s": 75,
            "hypothesis": "The winner is reproducible and the missing control requires a third tilt.",
            "inputs": {
                str(p): sha256_file(p)
                for p in [
                    WINNER,
                    BASE,
                    MISSED,
                    HERE / "confirm40.py",
                    HERE / "recover40.py",
                    RUN / "grid.jsonl",
                    ROOT / "periodic1.npy",
                ]
            },
        },
    )
    raw = pose(WINNER)
    delta = rel(raw) - rel(pose(BASE))
    scores = Counter()
    relative = set()
    for line in (RUN / "grid.jsonl").read_text().splitlines():
        r = json.loads(line)
        p = RUN / "incumbents" / r["file"]
        assert sha256_file(p) == r["sha256"] and r["valid"]
        scores[str(r["score"])] += 1
        relative.add(rel(pose(p))[:, :2].tobytes())
    repeated = [score_file(WINNER).score for _ in range(3)]
    assert repeated == [math.nextafter(BEST, 0)] * 3
    assert len(relative) == 1 and not delta[:, :2].any()
    tests = []
    for cfg in (config(4002), settings(4012)):
        g = Shell(1, cfg["spread"], cfg["trust"])
        g.pad[:] = cfg["pad"]
        g.pad[g.fixed_pairs] = 0.00035
        for p, target in [(WINNER, cfg["target"]), (MISSED, 2.9485269562045704 + 1e-9)]:
            grid = pose(p)
            tilt = round((grid[3, 2] - grid[0, 2]) * 1e6)
            rank = [v[0] for v in g.penalties[int(np.sign(tilt))]].index(tilt) + 1
            for skip in [0, 2]:
                g.skip = skip
                result = replay(g, cfg, grid, target - 1e-9)
                tests.append(
                    {
                        "seed": cfg["seed"],
                        "file": str(p),
                        "tilt_rank": rank,
                        "skip": skip,
                        "target": target,
                        **result,
                    }
                )
    data = {
        "relative_changes": delta.tolist(),
        "repeats": repeated,
        "scores": scores,
        "distinct_relative_centers": len(relative),
        "tests": tests,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    write_report(out / "result.json", data)
    print(data)


if __name__ == "__main__":
    main()
