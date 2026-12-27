"""Compare two wall metrics while fixing the grid, radius, tilt and search caps."""

import time

import numpy as np
from _ledger import now_utc
from batch41 import CPP, complete
from float44 import HERE, Floating, config, suffix
from pilot41 import BEST, OUT, RUNS, Shell, input_bank, sha256_file, write_report

DEST = RUNS / "r44d_matched"


def main():
    DEST.mkdir()
    starts = [config(seed) for seed in range(4431, 4435)]
    files = [CPP, HERE / "matched44.py", HERE / "float44.py", HERE.parent / "r41/batch41.py"]
    for branch in (0, 1):
        files.extend(
            (
                input_bank(branch),
                OUT / f"tasks{branch}.npy",
                RUNS / f"r41d_s{4113 + branch}/visited.npy",
            )
        )
    write_report(
        DEST / "manifest.json",
        {
            "method": "Matched common wall subspace comparison",
            "hypothesis": "Doubling the translation axes adds solutions at a similar traversal cost.",
            "seed": "deterministic",
            "created_utc": now_utc(),
            "budget_cpu_s": 68,
            "sources": {str(p): sha256_file(p) for p in files},
            "prefix": 192,
            "controls": [985, 1023, 1169, 1570, 4439, 6762, 9237, 4870, 8843],
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    records = []
    for cfg in starts:
        k = cfg["branch"]
        rank = np.load(OUT / f"tasks{k}.npy")
        bank = np.load(input_bank(k))
        top = suffix(rank, bank, cfg) if cfg["skip_previous"] else rank
        control = rank[[4870, 8843] if k else [985, 1023, 1169, 1570, 4439, 6762, 9237]]
        for kind, ids in [("prefix", top[:192]), ("control", control)]:
            if time.process_time() - cpu > 58:
                break
            tasks = bank[ids // 6].copy()
            tasks[:, 10] = ids % 6
            tasks = tasks[np.lexsort((tasks[:, 10], ids // 6, tasks[:, 0]))]
            options = cfg if kind == "prefix" else {**cfg, "target": BEST + 1e-9, "pad": 0.018}
            for cls in (Shell, Floating):
                g = cls(k, cfg["spread"], cfg["trust"])
                g.pad[:] = options["pad"]
                g.pad[g.fixed_pairs] = cfg["fixed_pad"]
                stats, trials = complete(g, tasks, options)
                records.append(
                    {
                        "seed": cfg["seed"],
                        "model": cls.__name__,
                        "case": kind,
                        "tasks": len(ids),
                        "nodes": int(stats[:, 0].sum()),
                        "leaves": len(trials),
                        "caps": int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= 512)).sum()),
                    }
                )
                print(records[-1], flush=True)
    write_report(
        DEST / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    main()
