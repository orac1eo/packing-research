"""Compare primal and reverse dual search orders at the same numerical target."""

import hashlib
import json
import time

import numpy as np
from _ledger import now_utc
from audit45 import pose, task_for
from batch41 import CPP, complete
from order46 import HERE, Dual
from paired import RUNS, sha256_file, write_report
from pilot41 import Shell, schedule
from priority41 import OUT as RANK
from priority41 import input_bank
from tail45 import configure, settings

PRIOR = RUNS / "r45b_controls/result.json"
OUT = RUNS / "r46c_order"


def digest(poses):
    """Use sorted absolute printed coordinates to compare different traversal orders."""
    rows = [np.r_[i, np.rint(p.ravel() * 1e6)].astype("<i8").tobytes() for i, p in poses]
    return hashlib.sha256(b"".join(sorted(rows))).hexdigest()


def measure(g, tasks, cfg):
    t0 = time.process_time()
    stats, poses = complete(g, tasks, cfg)
    return {
        "cpu_s": time.process_time() - t0,
        "nodes": int(stats[:, 0].sum()),
        "caps": int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= 512)).sum()),
        "leaves": len(poses),
        "tasks": len(tasks),
        "hash": digest(poses),
    }


def main():
    start, cpu = time.monotonic(), time.process_time()
    OUT.mkdir()
    files = [
        HERE / "bench46.py",
        HERE / "order46.py",
        CPP,
        CPP.parent / "batch41.py",
        PRIOR,
        HERE.parent / "r45/tail45.py",
        HERE.parent / "r45b/audit45.py",
        *[input_bank(k) for k in (0, 1)],
        *[RANK / f"tasks{k}.npy" for k in (0, 1)],
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "method": "Primal and reversed dual QR traversal",
            "hypothesis": "The reversed dual basis visits at least 1.5 times as many tasks per second.",
            "budget_cpu_s": 180,
            "batches_per_branch": 5,
            "radius": 0.084,
            "limit": 500000,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    records = []
    for k in (0, 1):
        cfg = settings(4531 + k)
        cfg.update(limit=500000)
        baseline = cfg["target"]
        models = [Shell(k, cfg["spread"], cfg["trust"]), Dual(k, cfg["spread"], cfg["trust"])]
        for g in models:
            configure(g, cfg)
        samples = []
        for item in json.loads(PRIOR.read_bytes())["records"]:
            if item["branch"] == k:
                p = pose(HERE.parents[1] / item["path"])
                samples.append((task_for(models[0], p), item["score"] + 1e-9, "control"))
        bank, rank = np.load(input_bank(k)), np.load(RANK / f"tasks{k}.npy")
        samples.extend((t, baseline, "bank") for t, _ in schedule(bank, rank[:960], cfg))
        for n, (tasks, target, group) in enumerate(samples):
            cfg["target"] = target
            if group == "control":
                for g in models:
                    g.last = None
            results = [measure(g, tasks, cfg) for g in models]
            cap = any(r["caps"] for r in results)
            if not cap and results[0]["hash"] != results[1]["hash"]:
                raise ArithmeticError("Decoded leaves disagree between bases")
            records.append({"branch": k, "sample": n, "group": group, "results": results})
            print(
                k,
                n,
                group,
                [(r["nodes"], r["leaves"], r["caps"], round(r["cpu_s"], 3)) for r in results],
                flush=True,
            )
            if time.process_time() - cpu > 170:
                break
        if time.process_time() - cpu > 170:
            break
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
