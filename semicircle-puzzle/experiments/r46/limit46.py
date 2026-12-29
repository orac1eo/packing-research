"""Time the depth-dependent norm screen on a disjoint slice of integer tasks."""

import time

import numpy as np
from _ledger import now_utc
from batch41 import CPP, decode, prepare, solve
from bench46 import RANK, digest, input_bank
from order46 import HERE
from paired import RUNS, sha256_file, write_report
from pilot41 import schedule
from pilot46 import DualProjected, Projected, config
from prefix46 import OUT as PRIOR
from tail45 import configure

OUT = RUNS / "r46c_depth"


def compare(g, tasks: np.ndarray, cfg: dict) -> list[dict]:
    args, meta = prepare(g, tasks, cfg["target"], cfg["reuse"])
    records = []
    base = set()
    for offset in (None, 4, 8, 12):
        t = time.process_time()
        stats, hits = solve(args, cfg["limit"], cfg["radius"], cfg["trust"], offset)
        elapsed = time.process_time() - t
        caps = (stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= 512)
        poses = decode(meta, stats, hits)
        keys = {digest([pose]) for pose in poses}
        if offset is None:
            base = keys
        elif not records[0]["caps"] and not keys.issubset(base):
            raise ArithmeticError("Prefix traversal introduced a new leaf")
        records.append(
            {
                "offset": offset,
                "tasks": len(tasks),
                "cpu_s": elapsed,
                "caps": int(caps.sum()),
                "nodes": int(stats[:, 0].sum()),
                "leaves": len(hits),
                "hash": digest(poses),
            }
        )
    return records


def main():
    OUT.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    files = [
        CPP,
        CPP.parent / "batch41.py",
        HERE / "limit46.py",
        HERE / "order46.py",
        HERE / "pilot46.py",
        PRIOR / "result.json",
        *[input_bank(k) for k in (0, 1)],
        *[RANK / f"tasks{k}.npy" for k in (0, 1)],
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "method": "Prefix norm profiles on common factorizations",
            "hypothesis": "Offset eight reduces node counts at least twice without losing an archived control.",
            "budget_cpu_s": 135,
            "starts": [1250, 60000],
            "offsets": [None, 4, 8, 12],
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    records = []
    for k in (0, 1):
        cfg = config(4631 + k)
        factory = DualProjected if cfg["dual"] else Projected
        g = factory(k, cfg["spread"], cfg["trust"])
        configure(g, cfg)
        bank, rank = np.load(input_bank(k)), np.load(RANK / f"tasks{k}.npy")
        for i in (1250, 60000):
            if time.process_time() - cpu > 96:
                break
            tasks, _ = next(schedule(bank, rank[i : i + 192], cfg))
            g.last = None
            results = compare(g, tasks, cfg)
            print(k, i, [(r["nodes"], round(r["cpu_s"], 3)) for r in results], flush=True)
            records.append({"branch": k, "start": i, "results": results})
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    main()
