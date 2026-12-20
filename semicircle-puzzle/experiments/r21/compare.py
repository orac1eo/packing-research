"""Check identical relaxed leaves and measure work on matched angular inputs."""

import hashlib
import time
from pathlib import Path

from _ledger import now_utc
from pilot import BASE, POOL, score_file, sha256_file, write_report
from project import CPP, explore, library
from slices import Slices, np

JOINT = Path("experiments/r21/joint.cpp")
OUT = Path("experiments/runs/r21b_compare")
SAMPLE = [37611, *range(64), *range(1000, 65000, 1000)]


def compare(g, pool, target, source, indices):
    began, cpu = time.perf_counter(), time.process_time()
    digest = hashlib.sha256()
    stats = {"nodes": 0, "raw": 0, "screened": 0}
    g.last = None

    def branch(*args):
        leaves, n = explore(*args, source=source)
        if len(leaves) == 512 or n >= args[-1]:
            raise RuntimeError("Comparison truncated")
        digest.update(len(leaves).to_bytes(4, "little"))
        digest.update(leaves.astype("<i8").tobytes())
        return leaves, n

    g.branch = branch
    for idx in indices:
        for _, n, raw, trials in g.candidates(pool[idx], target, 0.081, 2000000, 3):
            stats["nodes"] += n
            stats["raw"] += raw
            stats["screened"] += len(trials)
    return {
        **stats,
        "leaf_digest": digest.hexdigest(),
        "wall_s": time.perf_counter() - began,
        "cpu_s": time.process_time() - cpu,
    }


def main():
    OUT.mkdir()
    paths = [
        CPP,
        JOINT,
        Path("experiments/r21/compare.py"),
        Path("experiments/r19/slices.py"),
        Path("experiments/r17b/project.py"),
        POOL,
        BASE,
    ]
    write_report(
        OUT / "manifest.json",
        {
            "seed": "deterministic",
            "frames": SAMPLE,
            "comparison": "Individual vs joint deficits, both orders",
            "budget_cpu_s": 180,
            "created_utc": now_utc(),
            "base": "974701f",
            "sources": {str(p): sha256_file(p) for p in paths},
        },
    )
    model = Slices(420, 0.008, 850)
    target = (score_file(BASE).score - model.model.state.radius) * 1e6 + 0.0004
    pool = np.load(POOL)
    library(CPP)
    library(JOINT)
    results = []
    for source in (CPP, JOINT, JOINT, CPP):
        report = compare(model, pool, target, source, SAMPLE)
        print(source, report, flush=True)
        results.append({"kernel": source.stem, **report})
        write_report(OUT / "result.json", results)
        assert report["leaf_digest"] == results[0]["leaf_digest"] and report["screened"] >= 1


if __name__ == "__main__":
    main()
