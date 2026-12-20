"""Replay each retained alternate grid through both verification paths."""

import json
import subprocess
import sys
import time
from pathlib import Path

from _ledger import now_utc
from r5_area import write_report

from semipack.audit import audit_file
from semipack.io import sha256_file

RUNS = Path("experiments/runs")


def main():
    out = RUNS / "r36c_validation"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    paths = sorted(RUNS.glob("r36[bc]_*/incumbents/*.json"))
    write_report(
        out / "manifest.json",
        {
            "method": "Grid revalidation",
            "hypothesis": "The alternate scores survive serialization and geometric audit.",
            "budget_cpu_s": 80,
            "started": now_utc(),
            "source": sha256_file(Path(__file__)),
            "inputs": {str(p): sha256_file(p) for p in paths},
        },
    )
    records = []
    for path in paths:
        name = path.parents[1].name + "_" + path.stem
        run = subprocess.run(
            [Path(sys.executable).with_name("semipack"), "validate", path],
            capture_output=True,
            text=True,
            check=True,
        )
        checked = json.loads(run.stdout)
        audit = audit_file(path)
        write_report(out / f"{name}.json", audit)
        log = path.parents[1] / "grid.jsonl"
        logged = next(
            v
            for line in log.read_text().splitlines()
            if (v := json.loads(line))["file"] == path.name
        )
        assert audit["official"] == checked and checked["score"] == logged["score"]
        assert sha256_file(path) == logged["sha256"]
        records.append(
            {
                "file": str(path),
                "sha256": sha256_file(path),
                "cli": checked,
                "strict": audit["strict_shape_status"],
            }
        )
    write_report(
        out / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
