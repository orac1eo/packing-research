"""Reflect a proper subset about a radial axis and certify the strict result."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from check_isomorphism import isomorphic
from r5_area import write_report
from r12_certificate import propose, verify
from stationary35 import RUNS, graph, read_state

from semipack.geometry import PairTable, containment, pair_clearance
from semipack.io import sha256_file

SOURCE = Path("solutions/round12_continuous.json")
RADIUS = "2.948680783872"
FIXED = [3, 6, 8]
OUT = RUNS / "r36a_switch"


def reflect(z: np.ndarray, pivot: int, fixed: list[int]) -> np.ndarray:
    p = z.copy()
    n = z[pivot, :2] / np.linalg.norm(z[pivot, :2])
    p[:, :2] = z[:, :2] @ (2 * np.outer(n, n) - np.eye(2))
    p[:, 2] = (2 * np.arctan2(n[1], n[0]) - z[:, 2] + np.pi) % (2 * np.pi) - np.pi
    p[fixed] = z[fixed]
    return p


def main():
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        OUT / "manifest.json",
        {
            "hypothesis": "The two branches are related by a partial reflection.",
            "method": "Radial reflection and rational support verification",
            "budget_cpu_s": 60,
            "source": sha256_file(SOURCE),
            "code": sha256_file(Path(__file__)),
            "started": now_utc(),
        },
    )
    z = np.array([[row[k] for k in ("x", "y", "theta")] for row in json.loads(SOURCE.read_bytes())])
    p = reflect(z, 6, FIXED)
    result = {}
    for tag, poses in [("original", z), ("switched", p)]:
        sd = pair_clearance(poses[:, :2], poses[:, 2], PairTable.upper(15))
        result[tag] = {
            "min_clearance": float(min(sd)),
            "containment": max(containment(poses[:, :2], poses[:, 2], np.zeros(2))),
            "graph_matches": [
                isomorphic(
                    graph(poses), graph(read_state(RUNS / f"r35a_compare/{key}.json").placements)
                )
                for key in "ab"
            ],
        }
    rows = [dict(zip(("x", "y", "theta"), r, strict=True)) for r in p]
    raw = (json.dumps(rows, indent=2) + "\n").encode()
    proof = propose(raw, RADIUS, ["0", "0"])
    try:
        proof["gap_units_1e-15"] = verify(raw, proof)
        (OUT / "continuous.json").write_bytes(raw)
        write_report(OUT / "certificate.json", proof)
        result["gap_units_1e-15"] = proof["gap_units_1e-15"]
    except ValueError as exc:
        result["failure"] = str(exc)
    result.update(wall_s=time.perf_counter() - start, cpu_s=time.process_time() - cpu)
    write_report(OUT / "result.json", result)
    print(result)


if __name__ == "__main__":
    main()
