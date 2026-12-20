"""Replay every zero-cost integer prediction against the polygon contact patches."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import FRAMES, ROOT, contact_system, read, source, write_report
from tilts import supports

from semipack.caps import ContactPatches
from semipack.io import sha256_file


def main():
    path = ROOT / "r25b_conflicts/result.json"
    out = ROOT / "r25b_audit"
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "input_sha256": sha256_file(path),
            "script_sha256": sha256_file(Path(__file__)),
            "hypothesis": "Neglected relative rotation can invalidate zero-cost repairs",
            "budget_cpu_s": 200,
            "shared": "r25b_conflicts",
            "seed": "deterministic",
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    systems = {j: contact_system(read(source(j))) for j in FRAMES}
    cases = []
    for row in json.loads(path.read_bytes())["cases"]:
        fit = row["mip"]
        if fit["cost"] is None or fit["cost"] > 1e-8:
            continue
        g = systems[row["frame"]]
        change = np.rint(fit["delta"]).reshape(15, 3)
        q = (np.rint(1e6 * g.p) + change) / 1e6
        areas = ContactPatches(q, g.pairs, 1e-7).areas(q)
        record = {key: row[key] for key in ("frame", "target", "group", "width")}
        cases.append(
            record
            | {
                "supports": supports(g),
                "tilt_03_urad": int(change[3, 2] - change[0, 2]),
                "area_03": float(areas[0]),
                "worst_pair": g.edges[areas.argmax()].tolist(),
                "max_area": float(areas.max()),
            }
        )
    write_report(
        out / "result.json",
        {"cases": cases, "cpu_s": time.process_time() - cpu, "wall_s": time.perf_counter() - start},
    )


if __name__ == "__main__":
    main()
