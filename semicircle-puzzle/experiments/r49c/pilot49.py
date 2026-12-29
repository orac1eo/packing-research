"""Complete the 27-variable support slices in alternating rank blocks."""

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
from control49 import OUTPUT, TRUST, model
from geometric import check_angles
from paired import RUNS, sha256_file, write_report
from pilot41 import input_bank
from section49 import decode, prepare, solve
from support49 import HERE, OUT, begin, expired, finish

from semipack.audit import audit_file
from semipack.io import write_candidate
from semipack.official import score_file

BLOCK = 2304
LIMIT = 135000
OFFSET = 15


def batches(rows, bank, start):
    items = rows[start : start + BLOCK]
    code = items[:, 3] * 16 + items[:, 4]
    angle = bank[items[:, 0].astype(int), 0]
    for pair in np.unique(code):
        ids = np.flatnonzero(code == pair)
        ids = ids[np.argsort(angle[ids], kind="stable")] + start
        for i in range(0, len(ids), 96):
            yield ids[i : i + 96]


def validate(out, k, rank, q):
    tag = f"candidate_{k}_{rank}"
    path = out / f"{tag}.json"
    digest = write_candidate(path, [dict(zip(("x", "y", "theta"), r, strict=True)) for r in q])
    verdict = score_file(path)
    command = subprocess.run(
        [".venv/bin/semipack", "validate", str(path)], check=False, capture_output=True, text=True
    )
    record = {
        "cli": command.stdout,
        "sha256": digest,
        "score": verdict.score,
        "valid": verdict.valid,
        "audit": audit_file(path),
    }
    write_report(out / f"{tag}_check.json", record)


def run(out, wall):
    method = "Prescribed integer support pair with twenty-seven variable QR section"
    hypothesis = "One of the ranked one-fixed sections yields a new printed record."
    files = [OUT / f"tasks{k}.npy" for k in (0, 1)]
    mark = begin(
        out,
        method,
        hypothesis,
        390,
        wall,
        [
            *files,
            input_bank(0),
            input_bank(1),
            OUTPUT / "result.json",
            HERE / "control49.py",
            HERE / "pilot49.py",
            HERE / "section49.py",
        ],
        window=0.097,
        prefix=OFFSET,
        limit=LIMIT,
        angle_reuse_steps=6200,
        block=BLOCK,
    )
    controls = json.loads((OUTPUT / "result.json").read_text())["records"]
    assert len(controls) == 14 and all(c["new_recovery"] for c in controls if c["window"] == 0.085)
    models = [model(k) for k in (0, 1)]
    schedules = [np.load(f) for f in files]
    banks = [np.load(input_bank(k)) for k in (0, 1)]
    visited = []
    dest = out / "visited.npy"

    def checkpoint():
        if visited:
            v = np.vstack(visited)
            np.save(dest, v)
            finish(
                out,
                mark,
                tasks=len(v),
                by_branch=np.bincount(v[:, 0], minlength=2).tolist(),
                nodes=int(v[:, 2].sum()),
                leaves=int(v[:, 3].sum()),
                caps=int(sum((v[:, 2] >= LIMIT) | (v[:, 3] >= 512))),
                sha256=sha256_file(dest),
            )

    for i in range(0, max(map(len, schedules)), BLOCK):
        for k, g in enumerate(models):
            for ix in batches(schedules[k], banks[k], i):
                if expired(mark, 7):
                    checkpoint()
                    return
                data = schedules[k][ix]
                tasks = banks[k][data[:, 0].astype(int)].copy()
                tasks[:, 10] = data[:, 1]
                args, meta = prepare(g, tasks, data, 6200)
                stats, hits = solve(args, 0.097, TRUST, LIMIT, OFFSET)
                visited.append(np.column_stack([np.full(len(ix), k), ix, stats]))
                for m, p in decode(meta, stats, hits):
                    q, _, _ = check_angles(p, g.model.pairs)
                    if q is not None and max(abs(q[:, 2])) <= np.pi:
                        validate(out, k, ix[m], q)
                if len(visited) % 24 == 1:
                    checkpoint()
            checkpoint()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r49c_pilot")
    parser.add_argument("--wall", type=int, default=330)
    run(**vars(parser.parse_args()))
