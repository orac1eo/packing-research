"""Compare single radial cuts with a jointly chosen pair of radial cuts."""

import argparse
import time

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from actions44 import CPP, HERE, apply, gaps, solve, tables
from r6_area import verify, write_report
from r35b.control import signature
from scipy.spatial.distance import pdist

from semipack.fast import al_polish_c, soft_relax_c
from semipack.geometry import PairTable
from semipack.io import read_candidate, sha256_file, to_placements, write_candidate
from semipack.model import pack, unpack
from semipack.official import score_file
from semipack.relax import evaluate

RUNS = HERE.parent / "runs"
REFS = [RUNS / f"r36a_strict/{k}.json" for k in "ab"]
N = 256
CAP = 0.52
PAIRS = PairTable.upper(15)
BEST = 2.9485269315990124


def load(path):
    return np.array([[row[k] for k in ("x", "y", "theta")] for row in read_candidate(path)])


def fingerprint(z):
    p = z[:, :2]
    centers = p + 4 / (3 * np.pi) * np.column_stack((np.cos(z[:, 2]), np.sin(z[:, 2])))
    return np.r_[np.sort(pdist(p)), np.sort(pdist(centers))]


def distance(z, features):
    return float(abs(fingerprint(z) - features).max(axis=1).min())


def scan(z, out, rng, start):
    data = tables(z, N)
    stats = {}
    winners = {}
    for labels in (2, 4):
        rows = []
        nodes = 0
        ticks = 0
        for a in rng.permutation(N):
            if time.monotonic() - start > 90:
                break
            codes, loss, count = solve(data, int(a), labels, CAP)
            nodes += int(count.sum())
            ticks += len(loss)
            for b in np.flatnonzero(codes >= 0):
                rows.append((loss[b], a, b, codes[b]))
        rows.sort()
        np.save(out / f"actions{labels}.npy", np.array(rows))
        grouped = {}
        for row in rows:
            grouped.setdefault(row[-1], []).append(row)
        queue = [q[0] for q in grouped.values()]
        queue += [v for q in grouped.values() for v in q[1 :: max(1, len(q) // 5)]]
        winners[labels] = queue
        stats[labels] = {
            "cells": ticks,
            "nodes": nodes,
            "hits": len(rows),
            "unique": len(grouped),
            "queue": len(queue),
        }
    return stats, winners


def poses(row, z):
    loss, i, j, code = row
    mid, final = apply(z, i * 2 * np.pi / N, j * 2 * np.pi / N, int(code))
    actual = (np.minimum(gaps(final), 0) ** 2).sum()
    if abs(actual - loss) > 1e-8:
        raise RuntimeError("Inconsistent pair action loss")
    return mid, final


def refine(x, margin):
    y, _ = al_polish_c(x, 1e4, 18, 380, margin, 1e-10)
    y[30:45] = (y[30:45] + np.pi) % (2 * np.pi) - np.pi
    result = evaluate(y, PAIRS, margin)
    p, t, _ = unpack(y)
    return y, result, np.column_stack((p, t))


def main(seed):
    out = RUNS / f"r44a_s{seed}"
    out.mkdir()
    sources = [
        CPP,
        HERE / "actions44.py",
        HERE / "joint44.py",
        HERE.parent / "r35b/control.py",
        *REFS,
    ]
    write_report(
        out / "manifest.json",
        {
            "hypothesis": "An infeasible first cut can lead to a different competitive packing after a second cut.",
            "method": "Four-label pair search, then free L-BFGS and augmented Lagrangian",
            "seed": seed,
            "created_utc": now_utc(),
            "threads": 1,
            "budget_s": 300,
            "angles": N,
            "squared_cap": CAP,
            "first_required_penetration": 0.025,
            "minimum_changed": 3,
            "anchor": 0,
            "scorer_commit": SCORER_COMMIT,
            "solver_revision": solver_digest(),
            "sources": {str(p): sha256_file(p) for p in sources},
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    rng = np.random.default_rng(seed)
    refs = [load(f) for f in REFS]
    features = np.array([fingerprint(z) for z in refs])
    z = refs[seed - 4401]
    stats, queue = scan(z, out, rng, start)
    write_report(out / "screen.json", stats)
    print(stats, flush=True)
    best = {}
    kept = []
    with (out / "trials.tsv").open("w") as log:
        print(
            "actions\tindex\tnoise\tstart_distance\tfirst_gap\tproxy\tend_distance\tfit\tgap\tgraph",
            file=log,
        )
        for repeat in range(32):
            for i in range(max(map(len, queue.values()))):
                if time.monotonic() - start > 288:
                    break
                for labels in (2, 4):
                    if len(queue[labels]) <= i:
                        continue
                    row = queue[labels][i]
                    mid, p = poses(row, z)
                    first = float(min(gaps(mid)))
                    if labels == 4 and first >= -0.025:
                        raise RuntimeError("Missing intermediate conflict")
                    dist = distance(p, features)
                    noise = float(rng.choice([0.035, 0.09, 0.2])) if repeat else 0.0
                    if noise:
                        p += rng.normal(0, noise, p.shape)
                    x, _ = soft_relax_c(
                        pack(p[:, :2], p[:, 2], 2.95), (2.0, 20.0, 200.0, 2000.0), 120, 0.0
                    )
                    pos, ang, r = unpack(x)
                    diff = distance(np.column_stack((pos, ang)), features)
                    info = []
                    if diff > 0.035 and r < best.get(labels, (9.0,))[0] + 0.002:
                        y, ev, layout = refine(x, 1e-8)
                        graph, _, _ = signature(layout, np.array(ev.center), ev.radius)
                        info = [ev.radius, ev.min_clearance, graph]
                        d = distance(layout, features)
                        if (
                            d > 0.035
                            and ev.min_clearance >= -1e-8
                            and ev.radius < best.get(labels, (9.0,))[0]
                        ):
                            rec = {
                                "actions": labels,
                                "index": i,
                                "row": np.array(row).tolist(),
                                "noise": noise,
                                "repeat": repeat,
                                "placements": layout.tolist(),
                                "radius": ev.radius,
                                "center": ev.center,
                                "min_clearance": ev.min_clearance,
                                "distance": d,
                                "graph": graph,
                                "first_gap": first,
                            }
                            kept.append(rec)
                            best[labels] = (ev.radius, y, rec)
                            write_report(out / "improvements.json", kept)
                            print(labels, i, ev.radius, d, flush=True)
                    print(labels, i, noise, dist, first, r, diff, *info, sep="\t", file=log)
            if time.monotonic() - start > 288:
                break
    if not best:
        write_report(
            out / "result.json",
            {
                "stats": stats,
                "status": "no distinct fit",
                "search_wall_s": time.monotonic() - start,
                "search_cpu_s": time.process_time() - cpu,
            },
        )
        return
    _, x, chosen = min(best.values(), key=lambda a: a[0])
    state, _, _ = refine(x, 4e-6)
    path = out / "candidate.json"
    write_candidate(path, to_placements(state))
    verdict = score_file(path)
    if not verdict.valid:
        raise RuntimeError("Printing failed")
    report = {
        "stats": stats,
        "search_wall_s": time.monotonic() - start,
        "search_cpu_s": time.process_time() - cpu,
        "chosen": chosen,
        "best": {k: v[2] for k, v in best.items()},
        "source_official_radius": BEST,
        "best_official_radius": verdict.score,
    }
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[4401, 4402])
    main(parser.parse_args().seed)
