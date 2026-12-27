"""Follow near-record contacts and print the best distinct graph diagnostic."""

import json
import resource
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from r8_joint import walls
from r12_strict import CLEARANCE, MICRO, PAIRS, centered, contacts, strict_slopes
from r35b.control import signature
from r44c.compare import validate
from r44c.search import SOURCES, base, fingerprint, save
from scipy.optimize import linprog

from semipack.geometry import pair_clearance
from semipack.io import sha256_file


def refine(z: np.ndarray, end: float) -> dict:
    state = centered(z)
    trust = 2000.0
    history = []
    refs = [fingerprint(base(path)) for path in SOURCES]
    for _ in range(24):
        if time.process_time() >= end:
            break
        p = state.placements
        pairs, left, right, limit = strict_slopes(p, contacts(p, 0.01))
        rows = np.zeros((pairs.count, 48))
        for k, (i, j) in enumerate(zip(*pairs, strict=True)):
            rows[k, 3 * i : 3 * i + 3] = left[k]
            rows[k, 3 * j : 3 * j + 3] = right[k]
        rho, wall = walls(state)
        bounds = [(-trust, trust)] * 45 + [(0, 0), (0, 0), (None, None)]
        bounds[2] = (0, 0)
        step = linprog(
            np.eye(48)[-1],
            A_ub=np.vstack((rows, wall)),
            b_ub=np.r_[limit + (CLEARANCE - 5e-9) / MICRO, (state.radius - rho) / MICRO],
            bounds=bounds,
            options={"threads": 1},
        )
        if not step.success:
            break
        state = centered(p + MICRO * step.x[:45].reshape(15, 3))
        q = state.placements
        gap = min(pair_clearance(q[:, :2], q[:, 2], PAIRS))
        history.append([state.radius, gap, min(np.max(abs(fingerprint(q) - r)) for r in refs)])
        if np.max(abs(step.x[:45])) < 0.001:
            break
    return {
        "history": history,
        "placements": state.placements.tolist(),
        "signature": signature(state.placements, state.center, state.radius),
    }


def main(out: Path) -> None:
    out.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    files = [Path(f"experiments/runs/r44c_check{s}/result.json") for s in (4421, 4422)]
    paths = [*files, Path(__file__), Path(__file__).with_name("compare.py"), *SOURCES]
    save(
        out / "manifest.json",
        {
            "timestamp_utc": datetime.now(UTC).isoformat(),
            "threads": 1,
            "seed": "deterministic",
            "hypothesis": "The four close checkpoints approach the original graphs under further strict polishing.",
            "method": "Up to 24 linearized contact steps with 0.002 trust. Also print the best eligible repeated-template checkpoint with different graph.",
            "budget_cpu_s": 40,
            "source": sha256_file(__file__),
            "hashes": {str(p): sha256_file(p) for p in paths},
        },
    )
    allrows = []
    for file in files:
        data = json.loads(file.read_text())
        for row in data["table"]:
            if row["min_clearance"] >= -1e-6:
                allrows.append((row, Path(data["input"]) / row["file"]))
    path = min((r["radius"], p) for r, p in allrows if r["types"] < 15 and r["different_graph"])[1]
    check = validate(out, "distinct", json.loads(path.read_text()))
    traces = {}
    for row, p in allrows:
        if row["radius"] < 2.948981:
            traces[str(p)] = refine(np.array(json.loads(p.read_text())["placements"]), cpu + 14)
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    save(
        out / "result.json",
        {
            "source": str(path),
            "checked": check,
            "traces": traces,
            "wall_s": time.monotonic() - start,
            "cpu_s": time.process_time() - cpu + usage.ru_utime + usage.ru_stime,
        },
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
