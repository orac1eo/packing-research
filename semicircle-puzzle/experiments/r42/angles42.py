"""Discrete constraint propagation on simultaneous printed angle changes."""

import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
import shapely
from pilot41 import BASE, BEST, RUNS, SUPPORT, Shell, begin, checkpoint, verify, write_report
from recover42 import HERE, RECOVER

from semipack.caps import ContactPatches, _rotate

OUT = RUNS / "r42a_angles"


def read_grid(path):
    return np.array(
        [[row[k] for k in ("x", "y", "theta")] for row in json.loads(path.read_bytes())]
    )


def tables(p, pairs, offsets):
    patches = ContactPatches(p, pairs, 5e-6 * (1 + np.max(abs(offsets))))
    shapes = []
    for d in offsets:
        theta = (np.rint(p[:, 2] * 1e6) + d) / 1e6
        coords = _rotate(patches.points, theta[patches.ids]) + p[patches.ids, :2]
        shapes.append(shapely.polygons(shapely.linearrings(coords, indices=patches.groups)))
    polygons = np.stack(shapes)
    area = shapely.area(
        shapely.intersection(polygons[:, None, : pairs.count], polygons[None, :, pairs.count :])
    )
    mat = area.transpose(2, 0, 1)
    return [(int(i), int(j), m) for i, j, m in zip(pairs.i, pairs.j, mat, strict=True)]


def solve(edges, domains):
    """Each index represents a possible value in the corresponding angle domain."""
    domains = domains.copy()
    while True:
        changed = False
        for i, j, table in edges:
            for left, right, mat in ((i, j, table), (j, i, table.T)):
                keep = domains[left] & (mat @ domains[right])
                if not keep.any():
                    return None
                if not np.array_equal(domains[left], keep):
                    domains[left] = keep
                    changed = True
        if not changed:
            break
    # A value on a disconnected vertex never needs branching.
    pending = {
        v for i, j, mat in edges if not mat[np.ix_(domains[i], domains[j])].all() for v in (i, j)
    }
    counts = domains.sum(axis=1)
    if not pending:
        return domains.argmax(axis=1)
    i = min((k for k in pending if counts[k] > 1), key=lambda k: (counts[k], k))
    for v in np.flatnonzero(domains[i]):
        sub = domains.copy()
        sub[i, :] = False
        sub[i, v] = True
        result = solve(edges, sub)
        if result is not None:
            return result
    return None


def core(edges, domains):
    """Return an inclusion-minimal infeasible set for this finite table."""
    current = list(edges)
    for i, j, _ in edges:
        rest = [e for e in current if e[:2] != (i, j)]
        if solve(rest, domains) is None:
            current = rest
    return [[i, j] for i, j, _ in current]


def scan(p, pairs, offsets):
    areas = tables(p, pairs, offsets)
    edges = [(i, j, a <= 1e-6 + 1e-14) for i, j, a in areas if a.max() > 1e-6 + 1e-14]
    domains = np.ones((15, len(offsets)), bool)
    choice = solve(edges, domains)
    record = {
        "single_pair_blocks": [
            [i, j, float(a.min())] for i, j, a in areas if a.min() > 1e-6 + 1e-14
        ]
    }
    if choice is None:
        record["core"] = core(edges, domains)
        return record, None
    q = p.copy()
    record["shifts"] = offsets[choice].tolist()
    q[:, 2] = (np.rint(q[:, 2] * 1e6) + offsets[choice]) / 1e6
    return record, q


def main():
    rows = json.loads((RECOVER / "leaves.json").read_bytes())
    paths = [RECOVER / r["file"] for r in rows if r["radius"] < SUPPORT]
    cfg = {"seed": "deterministic", "budget_s": 55, "extra_steps": 12, "unit": "microradian"}
    begin(
        OUT,
        BASE,
        cfg,
        "Angle compatibility and conflict minimization",
        "At least one sub-leader center set admits an angular repair.",
        [
            HERE / "angles42.py",
            HERE / "recover42.py",
            RECOVER / "leaves.json",
            *paths,
            Path("src/semipack/caps.py"),
        ],
    )
    wall, cpu = time.perf_counter(), time.process_time()
    groups = {}
    for path in paths:
        p = read_grid(path)
        groups.setdefault(tuple(p[:, :2].ravel()), []).append((path.name, p))
    best = BEST
    counts = Counter()
    details = []
    records = [[(BASE.name, read_grid(BASE))], *groups.values()]
    models = [Shell(k) for k in (0, 1)]
    with (OUT / "grid.jsonl").open("w") as log:
        for idx, group in enumerate(records):
            if time.process_time() - cpu > 52:
                break
            p = group[0][1]
            spread = round(max(abs(q[:, 2] - p[:, 2]).max() for _, q in group) * 1e6)
            width = min(29, spread + cfg["extra_steps"])
            offsets = np.array(sorted(range(-width, width + 1), key=abs))
            r, proposal = scan(p, models[int(idx == 0)].model.pairs, offsets)
            r.update(width=width, spread=spread, files=[f for f, _ in group])
            if idx == 0:
                assert proposal is not None and np.array_equal(p, proposal)
            if proposal is not None:
                best = checkpoint(OUT, proposal, best, counts, log, r)
            details.append(r)
            print(idx, len(group), spread, r.get("core"), r["single_pair_blocks"], flush=True)
    report = {
        "cases": details,
        "counts": counts,
        "center_sets": len(groups),
        "best_official_radius": best,
        "source_official_radius": BEST,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - wall,
    }
    write_report(OUT / "result.json", verify(OUT, report))


if __name__ == "__main__":
    main()
