"""Test the best below-leader leaf again with the full scorer."""

import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from grid36 import BANK, BEST, Alternate, check_angles, min_enclosing_circle, write_report

from semipack.io import sha256_file, write_candidate
from semipack.official import score_file


def main():
    out = Path("experiments/runs/r36b_replay")
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    cfg = {
        "hypothesis": "The closest sub-leader leaf survives the full scorer.",
        "method": "Uncached basis replay",
        "budget_cpu_s": 20,
        "frame": 9353,
        "started": now_utc(),
        "source": sha256_file(Path(__file__)),
        "bank": sha256_file(BANK),
    }
    write_report(out / "manifest.json", cfg)
    model = Alternate(380, 0.0074, 0.005)
    anchor = np.load(BANK)[cfg["frame"]]
    candidates = []
    for branch, n, h, trials in model.candidates(anchor, BEST + 1e-10, 0.077, 120000, 2, 950):
        for p in trials:
            _, areas, _ = check_angles(p, model.model.pairs)
            radius = min_enclosing_circle(p[:, :2], p[:, 2])[2]
            candidates.append((max(areas), radius, p))
    peak, r, p = min(candidates, key=lambda x: (x[0], x[1]))
    path = out / "trial.json"
    checksum = write_candidate(
        path, [dict(zip(("x", "y", "theta"), row, strict=True)) for row in p]
    )
    score = score_file(path)
    result = {
        "radius": r,
        "max_area": peak,
        "sha256": checksum,
        "valid": score.valid,
        "errors": score.errors,
        "trials": len(candidates),
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    write_report(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    main()
