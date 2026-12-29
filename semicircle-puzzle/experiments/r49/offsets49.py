"""Separate the influence of bundle offset and radius on known layouts."""

import json
import time
from pathlib import Path

from _ledger import now_utc
from check49 import CASES, FILES49, HERE, pair, parameters, shell
from paired import RUNS, sha256_file, write_report

OUT = RUNS / "r49d_offsets"


def main():
    start, cpu = time.monotonic(), time.process_time()
    cases = json.loads(CASES.read_bytes())["records"]
    configs = [(0.059, 8), (0.0605, 8), (0.0645, 8)]
    sources = [
        *FILES49,
        HERE / "offsets49.py",
        HERE / "check49.py",
        CASES,
        *[Path(c["path"]) for c in cases],
    ]
    OUT.mkdir()
    write_report(
        OUT / "manifest.json",
        {
            "budget_cpu_s": 100,
            "method": "Counterfactual two-contact bundle replays",
            "hypothesis": "The depth offset accounts for the loss of control zero in the production run.",
            "started": now_utc(),
            "limits": configs,
            "inputs": {str(p): sha256_file(p) for p in sources},
        },
    )
    records = []
    for k in (0, 1):
        cfg = parameters(4901 + k)
        g = shell(cfg)
        for c in cases:
            if c["branch"] != k:
                continue
            for radius, offset in configs:
                options = {**cfg, "radius": radius, "prefix_offset": offset}
                r = pair(g, options, c)
                records.append({"radius": radius, "offset": offset, **r})
            if time.process_time() - cpu > 91:
                break
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    for radius, _ in configs:
        group = [r for r in records if r["radius"] == radius]
        print(
            radius,
            len(group),
            sum(r["matched"] for r in group),
            sum(r["caps"] for r in group),
            sum(r["nodes"] for r in group),
        )


if __name__ == "__main__":
    main()
