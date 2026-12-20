"""Translate support shifts measured from the accepted grid to the restored grid."""

import json
import time
from pathlib import Path

from directions import Displaced, FixedSupport, np
from pilot21 import BASE, OPTIONS, POOL, ROOT, sha256_file, write_report

OFFSETS = ROOT / "r21a_support/projected.json"


def main():
    start, cpu = time.perf_counter(), time.process_time()
    g = FixedSupport(475, 0.008, 1020, 0, 0)
    anchor = np.load(POOL)[37611]
    base, _, _ = Displaced.fixed(g, anchor)
    grid = np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(BASE.read_bytes())])
    delta = np.rint(grid * 1e6) - base
    move = delta[5, :2] - delta[1, :2]
    control = np.r_[anchor, move]
    target = (2.948526931599013 - g.model.state.radius) * 1e6 + 0.0004
    trials = [y for _, _, _, ys in g.candidates(control, target, 0.079, 200000, 3) for y in ys]
    if not any(np.max(abs(y - grid)) < 1e-10 for y in trials):
        raise ValueError("Original frame recovery failed")
    shifts = np.array(json.loads(OFFSETS.read_bytes()))[:, :2]
    if np.any(np.all(shifts == 0, axis=1)):
        raise ValueError("Unchanged centers cannot improve the radius")
    data = np.column_stack((np.tile(anchor, (len(shifts), 1)), shifts + move))
    np.save(OPTIONS, data)
    write_report(
        OPTIONS.parent / "result.json",
        {
            "count": len(shifts),
            "prior_offset": move.tolist(),
            "positive_control": len(trials),
            "projected_sha256": sha256_file(OFFSETS),
            "pool_sha256": sha256_file(OPTIONS),
            "source_sha256": sha256_file(Path("experiments/r21/bank21.py")),
            "search_wall_s": time.perf_counter() - start,
            "search_cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    main()
