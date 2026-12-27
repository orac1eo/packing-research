"""Screen many different action masks before polishing promising new shapes."""

import time

import numpy as np
from _ledger import now_utc
from actions44 import CPP, HERE, gaps
from joint44 import BEST, REFS, RUNS, distance, fingerprint, load, poses, verify
from r6_area import write_report
from r7_strict import polish
from r35b.control import signature

from semipack.fast import soft_relax_c
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file, to_placements, write_candidate
from semipack.model import pack, unpack
from semipack.official import score_file

OUT = RUNS / "r44a_refit"


def distinct_masks(path):
    rows = np.load(path)
    _, index = np.unique(rows[:, 3], return_index=True)
    return rows[np.sort(index)]


def layout(x):
    p, t, _ = unpack(x)
    return np.column_stack((p, (t + np.pi) % (2 * np.pi) - np.pi))


def main():
    OUT.mkdir()
    paths = {(s, k): RUNS / f"r44a_s{s}/actions{k}.npy" for s in (4401, 4402) for k in (2, 4)}
    sources = [
        *paths.values(),
        *REFS,
        CPP,
        HERE / "actions44.py",
        HERE / "joint44.py",
        HERE / "refit44.py",
        HERE.parent / "r7_strict.py",
        HERE.parent / "r35b/control.py",
    ]
    write_report(
        OUT / "manifest.json",
        {
            "method": "Screen different masks and refit by SLSQP",
            "hypothesis": "Some of the new shapes survive exact clearance polishing.",
            "budget_cpu_s": 150,
            "created_utc": now_utc(),
            "seed": "deterministic",
            "sources": {str(p): sha256_file(p) for p in sources},
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    refs = [load(p) for p in REFS]
    features = np.array([fingerprint(z) for z in refs])
    screens = {}
    for key, path in paths.items():
        rows = distinct_masks(path)
        if key[1] == 4:
            # Interleave the strong returns with masks from across the loss distribution.
            ids = np.unique(np.r_[np.arange(32), np.linspace(0, len(rows) - 1, 600, dtype=int)])
            rows = rows[ids]
        screens[key] = rows
    pool = {key: [] for key in paths}
    with (OUT / "relaxed.tsv").open("w") as log:
        print("seed\tlabels\tindex\tcode\tfirst_gap\tproxy\tdistance", file=log)
        for i in range(max(map(len, screens.values()))):
            if time.process_time() - cpu > 91:
                break
            for (s, k), rows in screens.items():
                if i >= len(rows):
                    continue
                mid, p = poses(rows[i], refs[s - 4401])
                x, _ = soft_relax_c(
                    pack(p[:, :2], p[:, 2], 2.95), (2.0, 20.0, 200.0, 2000.0), 110, 0.0
                )
                d = distance(layout(x), features)
                print(s, k, i, int(rows[i, 3]), gaps(mid).min(), x[-1], d, sep="\t", file=log)
                if d > 0.035:
                    pool[s, k].append((float(x[-1]), i, x))
    counts = {str(k): len(v) for k, v in pool.items()}
    print("screened", counts, time.process_time() - cpu, flush=True)
    for group in pool.values():
        group.sort(key=lambda r: r[:2])
    fits = []
    best = 9.0
    for j in range(8):
        if time.process_time() - cpu > 129:
            break
        for (s, k), group in pool.items():
            if len(group) <= j:
                continue
            _, i, x = group[j]
            y = polish(x, 1e-7, np.inf).x
            p = layout(y)
            cx, cy, r = min_enclosing_circle(p[:, :2], p[:, 2])
            sd = float(min(gaps(p)))
            d = distance(p, features)
            sig = signature(p, np.array([cx, cy]), r)
            fits.append(
                {
                    "seed": s,
                    "labels": k,
                    "row": screens[s, k][i].tolist(),
                    "radius": float(r),
                    "clearance": sd,
                    "distance": d,
                    "graph": sig,
                }
            )
            if sd > 0 and r < best and d > 0.035:
                best = r
                y[30:45] = p[:, 2]
                y[:30] *= 1.000004
                write_candidate(OUT / "candidate.json", to_placements(y))
            if time.process_time() - cpu > 129:
                break
    record = {
        "fits": fits,
        "novel": counts,
        "strict_estimate": best,
        "search_wall_s": time.monotonic() - start,
        "search_cpu_s": time.process_time() - cpu,
        "source_official_radius": BEST,
    }
    write_report(OUT / "search.json", record)
    if best < 9:
        verdict = score_file(OUT / "candidate.json")
        record["best_official_radius"] = verdict.score
        record = verify(OUT, record)
    write_report(OUT / "result.json", record)
    print(best, record.get("official"), flush=True)


if __name__ == "__main__":
    main()
