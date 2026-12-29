"""Check direct recovery on each historical grid with production parameters."""

import json
import time

import numpy as np
from _ledger import now_utc
from audit45 import pose, task_for
from bench46 import PRIOR as CASES
from control import rel
from control48 import fixture, model
from fixed49 import HERE, LIMIT, OFFSET, SOURCES, TRUST, WINDOW, decode, prepare, solve
from paired import RUNS, sha256_file, write_report
from pairs49 import FILES49, bundle, parameters, shell

OUT = RUNS / "r49d_recovery"


def same(p, q):
    delta = rel(p) - rel(q)
    delta[8, 2] = 0
    return not np.any(delta)


def section(g, case):
    data, p, task = fixture(case)
    args, meta = prepare(g, task, data, 4500)
    outcomes = []
    for offset in (8, 17):
        stats, hits = solve(args, WINDOW, TRUST, LIMIT, offset)
        exact = any(same(p, q) for _, q in decode(meta, stats, hits))
        outcomes.append(
            {
                "offset": offset,
                "matches": bool(exact),
                "nodes": int(stats[0, 0]),
                "leaves": len(hits),
                "cap": bool(stats[0, 0] >= LIMIT or len(hits) == 512),
            }
        )
    assert outcomes[0]["offset"] == OFFSET
    return {"path": case["reference"]["path"], "outcomes": outcomes}


def pair(g, cfg, case):
    p = pose(HERE.parents[1] / case["path"])
    task = task_for(g, p)[0]
    cfg = dict(cfg, target=case["score"] + 1e-9)
    stats, poses = bundle(g, task, cfg)
    matches = [g.rows[j].tolist() for j, q in poses if same(p, q)]
    return {
        "path": case["path"],
        "matched": bool(matches),
        "first_pairs": matches,
        "nodes": int(stats[:, 0].sum()),
        "leaves": int(stats[:, 1].sum()),
        "unique": len(poses),
        "caps": int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= 512)).sum()),
    }


def main():
    start, cpu = time.monotonic(), time.process_time()
    OUT.mkdir()
    source = HERE.parent / "runs/r48b_corrected/controls.json"
    files = [*SOURCES, *FILES49, HERE / "check49.py", CASES, source]
    write_report(
        OUT / "manifest.json",
        {
            "method": "Paired archived grid replay in 29 dimensions and 435 residual windows",
            "hypothesis": "The lighter prefix preserves all eight support controls and paired windows recover additional archive cases.",
            "started": now_utc(),
            "budget_cpu_s": 135,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    controls = json.loads(CASES.read_bytes())["records"]
    sections = json.loads(source.read_bytes())
    records, triples = [], []
    for k in (0, 1):
        standard = model(k)
        cfg = parameters(4901 + k)
        g = shell(cfg)
        for case in sections:
            if case["reference"]["branch"] == k:
                triples.append(section(standard, case))
        for case in controls:
            if case["branch"] == k:
                records.append(pair(g, cfg, case))
            if time.process_time() - cpu > 120:
                break
    write_report(
        OUT / "result.json",
        {
            "pairs": records,
            "sections": triples,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    print(
        len(records),
        sum(r["matched"] for r in records),
        [sum(t["outcomes"][i]["matches"] for t in triples) for i in (0, 1)],
    )


if __name__ == "__main__":
    main()
