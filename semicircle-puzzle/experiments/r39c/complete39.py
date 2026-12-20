"""Complete nonprimary cores on the cheaper branch, then test a looser control."""

import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from curved import CPP, DATA, Curved
from geometric import check_angles
from grid36 import BEST, LEADER
from multi39 import HERE, OUT, POOL, RUNS, cpu, sha256_file, write_report

from semipack.audit import audit_file
from semipack.geometry import min_enclosing_circle
from semipack.io import write_candidate
from semipack.official import score_file

DEST = RUNS / "r39c_complete"
PRIMARY = OUT / "primary.npy"
PRICES = OUT / "prices.npy"
LIMIT = 100000
BLOCK = 4096
TRIAL = BEST - 1e-10
CONTROL = 2.94852712


def search(g, anchor, record, summary, target, radius, log, best):
    summary["cores"] += 1
    for tilt, n, h, trials in g.candidates(anchor, target, radius, LIMIT, 2, 1100):
        summary.update(nodes=n, leaves=h, capped=int(n >= LIMIT or h >= 512))
        for p in trials:
            if np.max(abs(p[:, 2])) > np.pi:
                summary["unsigned"] += 1
                continue
            q, areas, change = check_angles(p, g.model.pairs)
            r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
            summary.update(
                below_incumbent=int(r < BEST),
                below_leader=int(r < LEADER),
                patch_pass=int(q is not None),
            )
            if q is None or r >= best:
                continue
            path = DEST / f"{record['arm']}_{summary['checked']}.json"
            digest = write_candidate(
                path, [dict(zip(("x", "y", "theta"), row, strict=True)) for row in q]
            )
            check = score_file(path)
            summary["checked"] += 1
            event = record | {
                "file": path.name,
                "tilt": tilt,
                "max_patch": max(areas),
                "angle8": change,
                "sha256": digest,
                "pinned": check.score,
                "valid": check.valid,
                "mec": check.mec,
            }
            log.write(json.dumps(event) + "\n")
            log.flush()
            if check.valid:
                best = min(best, check.score)
    return best


def verify():
    for line in (DEST / "trials.jsonl").read_text().splitlines():
        event = json.loads(line)
        p = DEST / event["file"]
        assert event["sha256"] == sha256_file(p)
        result = subprocess.run(
            [Path(sys.executable).with_name("semipack"), "validate", p],
            capture_output=True,
            check=False,
            text=True,
        )
        check = json.loads(result.stdout)
        audit = audit_file(p)
        assert (
            check == audit["official"]
            and event["valid"] == check["valid"]
            and event["pinned"] == check["score"]
        )
        write_report(p.with_suffix(".audit.json"), audit)
        write_report(p.with_suffix(".validation.json"), check)


def main():
    start, c = time.perf_counter(), cpu()
    DEST.mkdir()
    files = [
        POOL,
        PRIMARY,
        PRICES,
        HERE / "complete39.py",
        CPP,
        DATA,
        Path("experiments/r38/curved.py"),
    ]
    write_report(
        DEST / "manifest.json",
        {
            "started": now_utc(),
            "method": "Nonprimary positions with curved shell search",
            "hypothesis": "New center choices support a competitive completion, or a valid relaxed control.",
            "budget_cpu_s": 245,
            "target": TRIAL,
            "control": CONTROL,
            "block": BLOCK,
            "spread": 320,
            "search_radius": 0.066,
            "control_radius": 0.073,
            "node_limit": LIMIT,
            "tilts": 2,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    cores, primary, prices = map(np.load, [POOL, PRIMARY, PRICES])
    models = [Curved(k, 320) for k in [0, 1]]
    result = {"search": Counter(), "relaxed": Counter(), "primary": Counter()}
    best = BEST
    with (DEST / "trials.jsonl").open("w") as log:
        for offset in range(0, len(cores), BLOCK):
            order = offset + np.argsort(cores[offset : offset + BLOCK, 0], kind="stable")
            for j in order:
                if cpu() - c >= 174 or time.perf_counter() - start > 215:
                    break
                k = int(np.argmin(prices[j]))
                result["search"][f"branch_{k}"] += 1
                best = search(
                    models[k],
                    cores[j],
                    {"index": int(j), "graph": k, "arm": "search"},
                    result["search"],
                    TRIAL,
                    0.066,
                    log,
                    best,
                )
            write_report(
                DEST / "progress.json",
                {"summary": result["search"], "best": best, "cpu_s": cpu() - c},
            )
            if cpu() - c >= 174 or time.perf_counter() - start > 215:
                break
        result["search_best_including_incumbent"] = best
        result["search_cpu_s"] = cpu() - c
        for j, anchor in enumerate(cores):
            if cpu() - c >= 213 or time.perf_counter() - start > 258:
                break
            k = int(np.argmin(prices[j]))
            meta = {"index": j, "graph": k}
            alternate = search(
                models[k],
                anchor,
                meta | {"arm": "relaxed"},
                result["relaxed"],
                CONTROL,
                0.073,
                log,
                CONTROL,
            )
            if alternate < CONTROL:
                p = search(
                    models[k],
                    primary[j],
                    meta | {"arm": "primary"},
                    result["primary"],
                    CONTROL,
                    0.073,
                    log,
                    CONTROL,
                )
                result["control_pair"] = meta | {
                    "new": anchor.tolist(),
                    "chosen": primary[j].tolist(),
                    "new_score": alternate,
                    "primary_score": p if p < CONTROL else None,
                }
                break
    verify()
    result.update(wall_s=time.perf_counter() - start, cpu_s=cpu() - c)
    write_report(DEST / "result.json", result)
    print(result)


if __name__ == "__main__":
    main()
