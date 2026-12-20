"""Recover the printed controls after expanding the second diameter angle."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from control import INPUTS, rel
from paired import RUNS, SOURCE, sha256_file, write_report
from release39 import CPP, DRIVER, Released

from semipack.caps import ContactPatches


def main():
    start, cpu = time.perf_counter(), time.process_time()
    out = RUNS / "r39a_recheck"
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "hypothesis": "Changing only the second flat tilt recovers both controls.",
            "method": "Recheck each completion at seven neighboring angle differences",
            "started": now_utc(),
            "budget_cpu_s": 30,
            "inputs": {
                str(p): sha256_file(p)
                for p in [
                    DRIVER,
                    CPP,
                    SOURCE,
                    Path("experiments/r39/recheck39.py"),
                    *[i[2] for i in INPUTS],
                ]
            },
        },
    )
    results = []
    for branch, index, path, score in INPUTS:
        angle = int(np.load(SOURCE, mmap_mode="r")[index, 0])
        g = Released(branch, 310, 0.76, 880)
        poses = []
        for _, _, _, grids, trials in g.explore(angle, score + 1e-9, 0.082, 130000, 2, 1100):
            poses.extend(trials)
        expected = rel(
            np.array([[r[j] for j in ("x", "y", "theta")] for r in json.loads(path.read_bytes())])
        )
        differences = []
        passes = []
        for p in poses:
            delta = expected - rel(p)
            if np.count_nonzero(delta) > int(delta[8, 2] != 0):
                continue
            differences.append(int(delta[8, 2]))
            patch = ContactPatches(p, g.model.pairs, 1e-5)
            for offset in range(-3, 4):
                q = p.copy()
                q[8, 2] += offset * 1e-6
                if max(patch.areas(q)) <= 1e-6:
                    passes.append(offset)
        results.append(
            {
                "branch": branch,
                "angle": angle,
                "trials": len(poses),
                "angle8_offsets_to_match": differences,
                "patch_pass_offsets": passes,
                "recovered": bool(set(differences) & set(passes)),
            }
        )
    write_report(
        out / "result.json",
        {
            "records": results,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )
    print(results)


if __name__ == "__main__":
    main()
