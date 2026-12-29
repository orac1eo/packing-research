"""Rerank all R41 tasks by the extra volume obtained when translation can vary."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from audit45 import HERE, declare
from batch41 import frames
from check45 import Centroid
from paired import FIXED, RUNS, sha256_file, write_report
from priority41 import OUT, SUPPORT, input_bank, scores
from volume40 import tangent

OUTPUT = RUNS / "r45b_ranking"
CONTROLS = RUNS / "r45b_centroid/result.json"


def additional(g: Centroid, pool: np.ndarray, budget: np.ndarray):
    """Account for all feasible translations, dropping the fixed vertex's own mass."""
    _, x, _ = frames(g, pool)
    rhs = g.b[FIXED] - x @ g.a[FIXED, :45].T + (SUPPORT - g.model.state.radius) * 1e6
    t, cost = g.translations(rhs)
    if not np.all(np.isfinite(cost)):
        raise ValueError("A fixed translation does not exist.")
    h = rhs - t @ g.N.T
    repeated = np.repeat(h, budget.shape[1], axis=0)
    one, two, _ = g.polygon.integrate(repeated, budget.ravel())
    return (one + two).reshape(budget.shape)


def branch(k: int, out: Path):
    pool = np.load(input_bank(k))
    imported = np.load(OUT / f"tasks{k}.npy")
    g = Centroid(k, 385, 1150)
    _, _, log_constant, _ = tangent(g, k)
    fixed, phase = scores(g, k, pool)
    computed = np.argsort(-phase.ravel(), kind="stable")
    extra = np.empty_like(fixed)
    for start in range(0, len(pool), 2000):
        sl = slice(start, start + 2000)
        extra[sl] = additional(g, pool[sl], np.exp((fixed[sl] - log_constant) / 30))
    factor = (extra + 1).ravel()
    volume = np.exp(fixed.ravel())
    original = np.exp(phase.ravel())
    changed = original * factor
    added = original * (factor - 1)
    new = np.argsort(-changed, kind="stable")
    shifted = np.argsort(-added, kind="stable")
    moved = np.argsort(new) + 1
    path = out / f"added{k}.npy"
    np.save(path, shifted[:80000].astype(np.int32))
    ranked = []
    for n in [5000, 30000, 100000]:
        baseline = imported[:n]
        selected = new[:n]
        ranked.append(
            {
                "prefix": n,
                "new": int(np.count_nonzero(~np.isin(selected, baseline))),
                "old_mass": float(changed[baseline].sum()),
                "new_mass": float(changed[selected].sum()),
            }
        )
    comparisons = []
    for record in json.loads(CONTROLS.read_bytes())["records"]:
        if record["branch"] == k and record["priority_rank"] is not None:
            pos = int(record["priority_rank"])
            item = imported[pos - 1]
            np.testing.assert_array_equal(record["task"][:10], pool[item // 6, :10])
            assert int(record["task"][10]) == item % 6
            comparisons.append(
                {
                    "path": record["path"],
                    "original": pos,
                    "weighted": int(moved[item]),
                    "factor": float(factor[item]),
                }
            )
    return {
        "branch": k,
        "cores": len(pool),
        "tasks": len(new),
        "old_order_differences": int((computed != imported).sum()),
        "min_median_max_factor": np.quantile(factor, [0, 0.5, 1]).tolist(),
        "volume": float(volume.sum()),
        "with_translation": float(volume @ factor),
        "phase_mass": float(original.sum()),
        "phase_mass_adjusted": float(changed.sum()),
        "ranked": ranked,
        "controls": comparisons,
        "sha256": sha256_file(path),
    }


def main(out: Path):
    files = [HERE / "check45.py", HERE / "rank45.py", HERE / "marginal45.py", CONTROLS]
    for k in (0, 1):
        files += [input_bank(k), OUT / f"tasks{k}.npy"]
    declare(
        out,
        "Partition linearized volume by the two active wall normals",
        "Marginalizing translation replaces at least 10 percent of the top 30000 in both branches.",
        files,
        160,
        target=SUPPORT,
        bank_rows=180000,
        tilts=6,
        kept=80000,
        priority="extra volume times the original integer phase weight",
    )
    start, cpu = time.monotonic(), time.process_time()
    records = []
    for k in (0, 1):
        if time.process_time() - cpu > 74:
            break
        record = branch(k, out)
        print(record, time.process_time() - cpu, flush=True)
        records.append(record)
        write_report(
            out / "result.json",
            {
                "records": records,
                "cpu_s": time.process_time() - cpu,
                "wall_s": time.monotonic() - start,
            },
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUTPUT)
    main(parser.parse_args().out)
