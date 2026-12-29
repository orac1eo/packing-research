"""Visit ranked two-fixed triangle sections on both R35 branches."""

import argparse
import subprocess
import time
from pathlib import Path

import numpy as np
from control48 import OUTPUT, TRUST, model
from geometric import check_angles
from paired import RUNS, write_report
from pilot41 import input_bank
from section48 import decode, prepare, solve
from support48 import HERE, OUT, finish, start

from semipack.audit import audit_file
from semipack.io import write_candidate
from semipack.official import score_file


def run(out):
    method = "Twenty-nine variable support sections at prescribed third-center hits"
    hypothesis = "A highly ranked third-center grid completes at its supporting radius."
    files = [OUT / f"tasks{k}.npy" for k in (0, 1)]
    start_mark = start(
        out,
        method,
        hypothesis,
        120,
        [
            *files,
            input_bank(0),
            input_bank(1),
            OUTPUT / "result.json",
            HERE / "control48.py",
            HERE / "pilot48.py",
            HERE / "section48.py",
        ],
        budget_wall_s=112,
        window=0.094,
        prefix=17,
        limit=120000,
    )
    models = [model(k) for k in (0, 1)]
    schedules = [np.load(f) for f in files]
    banks = [np.load(input_bank(k)) for k in (0, 1)]
    visited = []
    for i in range(0, 80000, 768):
        for j in (5, 7, 2, 10):
            for k, g in enumerate(models):
                rows = schedules[k][i : i + 768]
                ids = np.flatnonzero(rows[:, 4] == j) + i
                ids = ids[np.argsort(banks[k][schedules[k][ids, 0].astype(int), 0])]
                for part in range(0, len(ids), 96):
                    if time.monotonic() - start_mark[0] > 108:
                        return
                    ix = ids[part : part + 96]
                    data = schedules[k][ix]
                    tasks = banks[k][data[:, 0].astype(int)].copy()
                    tasks[:, 10] = data[:, 1]
                    args, meta = prepare(g, tasks, data, 4500)
                    stats, hits = solve(args, 0.094, TRUST, 120000, 17)
                    visited.extend(
                        [
                            [k, int(rank), int(a), int(b)]
                            for rank, (a, b) in zip(ix, stats, strict=True)
                        ]
                    )
                    for m, p in decode(meta, stats, hits):
                        q, _areas, _ = check_angles(p, g.model.pairs)
                        if q is None or max(abs(q[:, 2])) > np.pi:
                            continue
                        path = out / f"candidate{k}_{ix[m]}.json"
                        digest = write_candidate(
                            path, [dict(zip(("x", "y", "theta"), r, strict=True)) for r in q]
                        )
                        value = score_file(path)
                        cli = subprocess.run(
                            [".venv/bin/semipack", "validate", str(path)],
                            check=False,
                            capture_output=True,
                            text=True,
                        )
                        write_report(
                            out / "candidate_check.json",
                            {
                                "cli": cli.stdout,
                                "sha256": digest,
                                "score": value.score,
                                "valid": value.valid,
                                "audit": audit_file(path),
                            },
                        )
                    v = np.array(visited)
                    np.save(out / "visited.npy", v)
                    finish(
                        out,
                        start_mark,
                        method,
                        hypothesis,
                        tasks=len(v),
                        by_branch=np.bincount(v[:, 0], minlength=2).tolist(),
                        nodes=int(v[:, 2].sum()),
                        leaves=int(v[:, 3].sum()),
                        caps=int(sum((v[:, 2] >= 120000) | (v[:, 3] >= 512))),
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r48b_pilot")
    run(parser.parse_args().out)
