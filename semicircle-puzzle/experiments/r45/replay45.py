"""Replay the same 15 controls in each fitted search window."""

import json
import time

from _ledger import now_utc
from audit45 import pose, trial
from calibration45 import HERE
from paired import sha256_file, write_report
from pilot41 import RUNS, Shell
from tail45 import NORMALS, configure, settings

OUT = RUNS / "r45d_replay"
PRIOR = RUNS / "r45b_controls/result.json"


def main():
    start, cpu = time.perf_counter(), time.process_time()
    OUT.mkdir()
    files = [
        PRIOR,
        NORMALS,
        HERE / "tail45.py",
        HERE / "replay45.py",
        HERE.parent / "r45b/audit45.py",
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 180,
            "hypothesis": "The wider radius restores four archived layouts lost in the R41 window.",
            "method": "Paired recovery at each pinned score plus 1e-9",
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    records = []
    for seed in range(4531, 4535):
        cfg = settings(seed)
        g = Shell(cfg["branch"], cfg["spread"], cfg["trust"])
        configure(g, cfg)
        for case in json.loads(PRIOR.read_bytes())["records"]:
            if case["branch"] != cfg["branch"]:
                continue
            p = pose(HERE.parents[1] / case["path"])
            r = trial(g, p, case["score"] + 1e-9, cfg)
            records.append(dict(seed=seed, path=case["path"], old=case["recovered"], **r))
            if time.process_time() - cpu > 175:
                raise TimeoutError
        print(seed, [r["recovered"] for r in records if r["seed"] == seed], flush=True)
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    main()
