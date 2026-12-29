"""Explain unresolved controls by testing all two-contact shifts in QR coordinates."""

import json
import time

import numpy as np
from _ledger import now_utc
from audit45 import encode, pose, task_for
from batch41 import N, frames, prepare
from caps48 import FILES, HERE, RUNS, config, shell
from check48 import OUT as TRIALS
from check48 import PRIOR
from paired import sha256_file, write_report

OUT = RUNS / "r48d_pairs"


def profile(g, case, cfg):
    grid = pose(HERE.parents[1] / case["path"])
    task = task_for(g, grid)
    args, meta = prepare(g, np.repeat(task, 30, axis=0), case["score"] + 1e-9, 0)
    v, _ = encode(meta, grid)
    r, goals = args[:2]
    _, _, m = frames(g, task)
    q = np.linalg.qr(g.fit @ m[0] @ meta[1][0])[0]
    delta = r[0] @ v - goals.mean(axis=0)
    weights = g.directions @ g.projection.T @ q[:41]
    np.testing.assert_allclose(delta + cfg["shift"] * weights, r @ v - goals, atol=1e-11)
    fraction = np.minimum(1.0, (np.arange(1, N + 1) + cfg["prefix_offset"]) / N)

    def summarize(directions):
        y = delta + directions
        lengths = np.sqrt(np.cumsum(y[:, ::-1] ** 2, axis=1) / fraction)
        best = lengths.max(axis=1)
        i = int(np.argmin(best))
        return {"index": i, "required": float(best[i]), "count": int(sum(best <= cfg["radius"]))}

    i, j = np.triu_indices(len(weights), k=1)
    two = summarize(0.0325 * (weights[i] + weights[j]))
    two["rows"] = [int(g.rows[index[two["index"]]]) for index in (i, j)]
    one = summarize(cfg["shift"] * weights)
    one["row"] = int(g.rows[one["index"]])
    return {
        "path": case["path"],
        "one": one,
        "two": two,
        "mode_norm": float(np.linalg.norm((q @ delta)[-2:])),
        "total_norm": float(np.linalg.norm(delta)),
    }


def main():
    OUT.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    cases = json.loads(PRIOR.read_bytes())["records"]
    actual = json.loads((TRIALS / "result.json").read_bytes())["records"]
    observed = {row["path"]: row["results"][1]["matches"] for row in actual}
    files = [
        *FILES,
        PRIOR,
        HERE / "two48.py",
        HERE / "check48.py",
        HERE / "caps48.py",
        TRIALS / "result.json",
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 42,
            "method": "Reconstruction of all 435 pairwise displacements in each control basis",
            "hypothesis": "Distributing excess across two contacts restores at least one missed control.",
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    records = []
    for k in (0, 1):
        cfg = config(4801 + k)
        g = shell(cfg)
        for case in cases:
            if case["branch"] != k:
                continue
            row = profile(g, case, cfg)
            assert row["one"]["count"] == observed[case["path"]]
            records.append(row)
            if time.process_time() - cpu > 39:
                raise TimeoutError
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    print([r for r in records if not r["one"]["count"]])


if __name__ == "__main__":
    main()
