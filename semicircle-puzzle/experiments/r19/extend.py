"""Rescan orientations with adjusted arc margins, excluding the earlier bank."""

import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from _ledger import now_utc
from bank import CPP, LIB, RADIUS, TURN, make_model, np, priorities, scan, sha256_file, write_report
from search import POOL

OUT = Path("experiments/runs/r19c_bank")
EXTRA = [0, 0, 0, 0, 0, 0, 0.00035, 0, 0, 0.00035, 0.00035]


def main():
    OUT.mkdir()
    workers = 3
    write_report(
        OUT / "manifest.json",
        {
            "created_utc": now_utc(),
            "hypothesis": "Relaxing three arc tests admits new promising orientations",
            "seed": "deterministic",
            "workers": workers,
            "budget_cpu_s": 240,
            "extra_microunits": EXTRA,
            "radius": RADIUS,
            "scripts": {
                str(f): sha256_file(f) for f in [CPP, Path("experiments/r19/extend.py"), POOL]
            },
        },
    )
    LIB.parent.mkdir(exist_ok=True, parents=True)
    if not LIB.exists():
        subprocess.run(["c++", "-O3", "-std=c++17", "-fPIC", "-shared", CPP, "-o", LIB], check=True)
    model = make_model()
    rows = priorities(model, RADIUS)
    rows[:, 3] += EXTRA
    poses = np.ascontiguousarray(model.state.placements)
    old = np.zeros(TURN, dtype=bool)
    old[np.load(POOL)[:, 0].astype(int) + TURN // 2] = True
    start, cpu = time.perf_counter(), time.process_time()

    def batch(pos):
        if time.process_time() - cpu > 233:
            return 0, np.empty((0, 7))
        block = scan(poses, rows, pos - TURN // 2, min(TURN - pos, 16384))
        ids = np.flatnonzero((block[:, 0] < 0.20) & ~old[pos : pos + len(block)])
        return len(block), np.column_stack([ids + pos - TURN // 2, block[ids]])

    with ThreadPoolExecutor(max_workers=workers) as executor:
        parts = list(executor.map(batch, range(0, TURN, 16384)))
    data = np.vstack([p[1] for p in parts])
    keep = np.argsort(data[:, 1], kind="stable")[:160000]
    np.save(OUT / "pool.npy", data[keep])
    result = {
        "frames": sum(p[0] for p in parts),
        "eligible": len(data),
        "retained": len(keep),
        "min_cost": float(data[keep[0], 1]),
        "below_old_cut": int(np.sum(data[:, 1] < 0.17282315427795086)),
        "pool_sha256": sha256_file(OUT / "pool.npy"),
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - start,
    }
    write_report(OUT / "result.json", result)
    print(result)


if __name__ == "__main__":
    main()
