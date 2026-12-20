"""Find two verified assignments at one orientation in a single released tree."""

import argparse
import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from pilot39 import (
    CPP,
    DRIVER,
    PILOT,
    RUNS,
    Released,
    check_angles,
    min_enclosing_circle,
    relative_core,
    sha256_file,
    unique_angles,
    write_candidate,
    write_report,
)

from semipack.audit import audit_file


def verify_pair(out, angle, best):
    records = []
    for i, (core, (radius, q)) in enumerate(sorted(best.items(), key=lambda item: item[1][0])[:2]):
        path = out / f"control{i}.json"
        digest = write_candidate(
            path, [dict(zip(("x", "y", "theta"), row, strict=True)) for row in q]
        )
        cli = subprocess.run(
            [Path(sys.executable).with_name("semipack"), "validate", path],
            capture_output=True,
            text=True,
            check=False,
        )
        verdict = json.loads(cli.stdout)
        audit = audit_file(path)
        assert verdict == audit["official"]
        write_report(out / f"control{i}_audit.json", audit)
        records.append(
            {
                "angle": angle,
                "coordinates": list(core),
                "sha256": digest,
                "predicted": radius,
                "validation": verdict,
            }
        )
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r39d_witness")
    out = parser.parse_args().out
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    bank = RUNS / "r39c_multi/second.npy"
    target = 2.94852716
    write_report(
        out / "manifest.json",
        {
            "hypothesis": "Two different center patterns complete in one released tree at a looser target.",
            "method": "Joint positive control on alternative-rich angles",
            "seed": 3933,
            "started": now_utc(),
            "budget_s": 150,
            "target": target,
            "inputs": {
                str(p): sha256_file(p)
                for p in (CPP, DRIVER, PILOT, bank, Path("experiments/r39/witness39.py"))
            },
        },
    )
    pool = unique_angles(np.load(bank))
    g = Released(1, 330, 0.72, 1000)
    counts = Counter()
    records = []
    for angle in pool[:, 0].tolist():
        if time.perf_counter() - start > 145:
            break
        counts["angles"] += 1
        best = {}
        for _, n, total, _, poses in g.explore(angle, target, 0.09, 130000, 2, 1100):
            counts.update(
                nodes=n,
                prefixes=total,
                leaves=len(poses),
                capped=int(n >= 130000 or len(poses) >= 512),
            )
            for p in poses:
                if max(abs(p[:, 2])) > np.pi:
                    continue
                q, _, _ = check_angles(p, g.model.pairs)
                if q is None:
                    continue
                counts["area_pass"] += 1
                radius = min_enclosing_circle(q[:, :2], q[:, 2])[2]
                key = tuple(relative_core(q)[:8].tolist())
                if radius <= target and (key not in best or radius < best[key][0]):
                    best[key] = (radius, q)
        counts["with_completion"] += int(bool(best))
        if len(best) > 1:
            records = verify_pair(out, angle, best)
            break
    report = {
        "records": records,
        "counts": counts,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    write_report(out / "result.json", report)
    print(report)


if __name__ == "__main__":
    main()
