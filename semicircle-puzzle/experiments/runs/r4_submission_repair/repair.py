"""Bounded grid repair following server rejection of contact (1, 9)."""
import hashlib
import itertools
import json
import time
from pathlib import Path

import numpy as np

from semipack.audit import audit_file
from semipack.geometry import PairTable
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.lattice import MOVES, OfficialAreaCache, _radius_of, from_grid, to_grid
from semipack.official import score_file

out = Path(__file__).parent
source = Path("solutions/round4_official.json")
manifest = {
    "hypothesis": "Reduce rejected contact area using one- and two-shape integer moves.",
    "source": str(source),
    "source_sha256": sha256_file(source),
    "seed": None,
    "budget_s": 60,
    "moves": "shapes 1 and 9, original MOVES times 1 or 2, including zero",
    "area_cap": 0.996e-6,
    "rejected_pair_cap": 0.990e-6,
    "source_server_valid": False,
    "server_rejected_pairs": [[1, 9]],
    "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "command": ".venv/bin/python experiments/runs/r4_submission_repair/repair.py",
}
(out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
grid = to_grid(read_candidate(source))
pairs = PairTable.upper(15)
cache = OfficialAreaCache(grid, pairs)
k = int(np.flatnonzero((pairs.i == 1) & (pairs.j == 9))[0])
moves = [np.zeros(3, dtype=int)] + [np.array(m) * s for s in (1, 2) for m in MOVES]
best = None
start, cpu = time.perf_counter(), time.process_time()
trials = feasible = 0
for a, b in itertools.product(moves, repeat=2):
    if time.perf_counter() - start > 60:
        break
    trial = grid.copy()
    trial[1] += a
    trial[9] += b
    areas = cache.trial_pair(trial, (1, 9))
    trials += 1
    if areas[k] > 0.990e-6 or float(areas.max()) > 0.996e-6:
        continue
    feasible += 1
    radius = _radius_of(trial)
    if best is None or radius < best[0]:
        best = radius, trial
report = {"trials": trials, "feasible": feasible, "wall_s": time.perf_counter() - start,
          "cpu_s": time.process_time() - cpu}
if best is not None:
    path = out / "candidate.json"
    report["candidate_sha256"] = write_candidate(path, from_grid(best[1]))
    score = score_file(path)
    report["valid"] = score.valid
    report["score"] = score.score
    (out / "audit.json").write_text(json.dumps(audit_file(path), indent=2) + "\n")
(out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report))
