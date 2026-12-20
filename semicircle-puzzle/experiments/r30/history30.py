"""Compare schedules on every distinct improving anchor recorded in round 15."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import ROOT, write_report
from rank30 import ALTERNATE, BANK, OUT
from search import POOL

from semipack.io import sha256_file


def main(out):
    out.mkdir()
    paths = sorted(ROOT.glob("r15*_s*/grid.jsonl"))
    rankings = {k: OUT / f"{k}.npy" for k in ("integer", "continuous")}
    write_report(
        out / "manifest.json",
        {
            "seed": "deterministic",
            "created_utc": now_utc(),
            "budget_cpu_s": 90,
            "shared": "C controls",
            "hypothesis": "Earlier improving assignments rank highly",
            "inputs": {
                str(p): sha256_file(p)
                for p in [
                    *paths,
                    *rankings.values(),
                    POOL,
                    BANK,
                    ALTERNATE,
                    Path("experiments/r30/history30.py"),
                ]
            },
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    records = {}
    for path in paths:
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if r["valid"]:
                records[r["anchor"]] = r["score"]
    old = np.load(POOL)
    bank = np.vstack([np.load(BANK), np.load(ALTERNATE)])
    ranks = {k: np.argsort(np.load(p)[:, 0]) for k, p in rankings.items()}
    rows = []
    for idx, score in sorted(records.items()):
        match = np.flatnonzero(np.all(bank == old[idx], axis=1))
        assert len(match) == 1
        rows.append(
            {
                "index": idx,
                "bank": int(match[0]),
                "score": score,
                **{k: int(x[match[0]]) + 1 for k, x in ranks.items()},
            }
        )
    write_report(
        out / "result.json",
        {"cases": rows, "cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - start},
    )
    print(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
