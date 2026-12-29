"""Measure contact retention after release and validate both best distinct survivors."""

import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from r35b.control import signature
from r45a.align45 import INPUTS, RUNS, apply, manifest, save
from r45a.grid45 import cpu
from r45a.polish45 import describe, minimize_radius
from r46a.refit46 import GOAL, check, selection
from r47c.groups47 import FILES, HERE, MODES, PAIRS, PILOTS, SEEDS, fingerprint, indices, sources

from semipack.geometry import containment, pair_clearance

OUT = RUNS / "r47c_check"
BUDGET = 238
FIT_CPU = 146
FIT_WALL = 185
TOL = 1e-4


def register(out: Path) -> None:
    paths = [
        *FILES,
        INPUTS[-1],
        *[
            root / f
            for root in PILOTS
            for f in ("alignments.json", "history.tsv", "states.npy", "result.json")
        ],
        HERE / "groups47.py",
        HERE / "check47.py",
        Path("experiments/r7_strict.py"),
        Path("experiments/r35b/control.py"),
        Path("experiments/r35/branch.py"),
        Path("experiments/r45a/exchange45.py"),
        Path("experiments/r45a/polish45.py"),
        Path("experiments/r45a/grid45.py"),
        Path("experiments/r46a/refit46.py"),
        Path("experiments/r7_contacts.py"),
        Path("experiments/r6_area.py"),
        Path("experiments/r12_search.py"),
    ]
    manifest(
        out,
        "Paired free SLSQP after group exchange, donor edge retention and signed polygon grids",
        "Retaining rigid contact groups gives a distinct geometry within 0.0005 of the strict record.",
        "4721,4722",
        paths,
        budget_cpu_s=BUDGET,
        fit_cpu_s=FIT_CPU,
        fit_wall_guard_s=FIT_WALL,
        threshold=GOAL,
        contact_tolerance=TOL,
        parent_fingerprint_distance=0.005,
        signed_grid_phases=8192,
    )


def donor_edges(z: np.ndarray, mask: int) -> np.ndarray:
    """All close pairs internal to the exchanged group, after relabeling."""
    inside = np.zeros(15, bool)
    inside[indices(mask)] = True
    gap = pair_clearance(z[:, :2], z[:, 2], PAIRS)
    return np.flatnonzero(inside[PAIRS.i] & inside[PAIRS.j] & (gap <= TOL))


def read_pilots(refs: dict):
    banks, history, arrays = [], [], []
    for root in PILOTS:
        alignments = json.loads((root / "alignments.json").read_text())["fits"]
        banks.append(
            [
                (r["host"], r["donor"], apply(refs[r["donor"]], r["sign"], r["angle"], r["perm"]))
                for r in alignments
            ]
        )
        with (root / "history.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        data = np.load(root / "states.npy")
        assert len(rows) == 2 * len(data)
        for j, row in enumerate(rows):
            assert int(row["trial"]) == j // 2 and row["mode"] == MODES[j % 2]
            assert data[j // 2, j % 2, -1] == float(row["proxy"])
        arrays.append(data)
        history.append(rows[::2])
    return banks, history, arrays


def fit_pool(start: float, wall: float) -> tuple[dict, list]:
    refs = sources()
    keys = np.array([fingerprint(z) for z in refs.values()])
    parents = set()
    for z in refs.values():
        r = float(containment(z[:, :2], z[:, 2], np.zeros(2)).max())
        parents.add(signature(z, np.zeros(2), r)[0])
    earlier = {
        r["signature"][0]
        for path in [INPUTS[-1], *FILES[2:]]
        for r in json.loads(path.read_text())["fits"]
    }
    banks, history, arrays = read_pilots(refs)
    records, best = [], {}
    with (OUT / "history.jsonl").open("x") as log:
        for k, i, arm, cut in selection(arrays, keys):
            if cpu() - start >= FIT_CPU - 1 or time.monotonic() - wall >= FIT_WALL:
                break
            record = history[k][i]
            idx, mask = int(record["fit"]), int(record["mask"])
            host, donor, poses = banks[k][idx]
            edges = donor_edges(poses, mask)
            assert len(edges) >= mask.bit_count() - 1
            pair = []
            for j, mode in enumerate(MODES):
                try:
                    fit, splits = minimize_radius(
                        arrays[k][i, j], time.process_time() + FIT_CPU - (cpu() - start)
                    )
                except TimeoutError:
                    return best, records
                rec, z = describe(fit, parents, keys)
                gaps = pair_clearance(z[:, :2], z[:, 2], PAIRS)
                rec.update(
                    seed=SEEDS[k],
                    trial=i,
                    mode=mode,
                    selection=MODES[arm],
                    cutoff=cut,
                    host=host,
                    donor=donor,
                    alignment=idx,
                    mask=mask,
                    size=mask.bit_count(),
                    angle=float(record["angle"]),
                    earlier_signature=rec["signature"][0] in earlier,
                    donor_edges=len(edges),
                    retained_edges=int((gaps[edges] <= TOL).sum()),
                    opposed_splits=splits,
                )
                pair.append((rec, z))
            for rec, z in pair:
                print(json.dumps(rec), file=log)
                records.append(rec)
                if rec["min_clearance"] > 0 and rec["different"]:
                    key = rec["mode"], rec["signature"][0]
                    if key not in best or rec["radius"] < best[key]["radius"]:
                        best[key] = {**rec, "placements": z.tolist()}
            if len(records) % 40 == 0:
                log.flush()
                save(OUT / "survivors.json", {"fits": list(best.values())})
                radius = min((r["radius"] for r in best.values()), default=None)
                print(len(records), len(best), radius, cpu() - start, time.monotonic() - wall)
    return best, records


def compare(records: list, best: dict) -> tuple[dict, list]:
    stats, selected = {}, []
    pairs = [
        (a, b)
        for a, b in zip(records[::2], records[1::2], strict=True)
        if min(a["min_clearance"], b["min_clearance"]) > 0
    ]
    for j, mode in enumerate(MODES):
        rows = [r for r in records if r["mode"] == mode]
        positive = [r for r in rows if r["min_clearance"] > 0]
        candidates = [r for (m, _), r in best.items() if m == mode]
        stats[mode] = {
            "attempts": len(rows),
            "success": sum(r["success"] for r in rows),
            "positive": len(positive),
            "different": sum(r["different"] for r in positive),
            "signatures": len(candidates),
            "absent_from_previous_survivors": sum(not r["earlier_signature"] for r in candidates),
            "best_any": min((r["radius"] for r in positive), default=None),
            "best_different": min((r["radius"] for r in candidates), default=None),
            "best_absent": min(
                (r["radius"] for r in candidates if not r["earlier_signature"]), default=None
            ),
            "within_goal": sum(r["radius"] < GOAL for r in candidates),
            "edges_retained_in_pairs": sum(p[j]["retained_edges"] for p in pairs),
            "contact_counts": Counter(r["signature"][1] for r in positive),
        }
        if candidates:
            selected.append(min(candidates, key=lambda r: r["radius"]))
    stats["matched"] = {
        "both_positive": len(pairs),
        "donor_edges": sum(a["donor_edges"] for a, _ in pairs),
        "rigid_keeps_more": sum(a["retained_edges"] < b["retained_edges"] for a, b in pairs),
        "free_keeps_more": sum(a["retained_edges"] > b["retained_edges"] for a, b in pairs),
        "rigid_radius_lower_by_1e-6": sum(b["radius"] < a["radius"] - 1e-6 for a, b in pairs),
        "free_radius_lower_by_1e-6": sum(a["radius"] < b["radius"] - 1e-6 for a, b in pairs),
        "distinct_union": len({k[1] for k in best}),
        "absent_union": len({k[1] for k, r in best.items() if not r["earlier_signature"]}),
        "same_final_signature": sum(a["signature"] == b["signature"] for a, b in pairs),
    }
    # Count retention by group size as well as over all edges. A larger group contributes
    # more edges per trial and can otherwise dominate the comparison.
    stats["by_size"] = {}
    for size in range(2, 9):
        subset = [(a, b) for a, b in pairs if a.get("size") == size]
        if subset:
            stats["by_size"][size] = {
                "pairs": len(subset),
                "donor_edges": sum(a["donor_edges"] for a, _ in subset),
                "free_kept": sum(a["retained_edges"] for a, _ in subset),
                "rigid_kept": sum(b["retained_edges"] for _, b in subset),
            }
    return stats, selected


def main() -> None:
    register(OUT)
    sys.stdout = (OUT / "stdout.log").open("x", buffering=1)
    sys.stderr = (OUT / "stderr.log").open("x", buffering=1)
    start, wall = cpu(), time.monotonic()
    best, records = fit_pool(start, wall)
    save(OUT / "survivors.json", {"fits": list(best.values())})
    stats, selected = compare(records, best)
    print(stats)
    result = {"stats": stats, "fit_cpu_s": cpu() - start, "fit_wall_s": time.monotonic() - wall}
    save(OUT / "comparison.json", result)
    checks = {}
    for rec in sorted(selected, key=lambda r: r["radius"]):
        mode = rec["mode"]
        checks[mode] = check(OUT, rec, min(start + BUDGET - 2, cpu() + 43))
        print(mode, checks[mode]["official"])
        save(OUT / "checks.json", checks)
    valid = [r for r in checks.values() if r["official"]["valid"]]
    top = min(valid, key=lambda r: r["official"]["score"]) if valid else None
    result.update(
        checks=checks,
        best_official_radius=top["official"]["score"] if top else None,
        candidate_sha256=top["sha256"] if top else None,
        strict_shape_status=top["strict_shape_status"] if top else None,
        cpu_s=cpu() - start,
        wall_s=time.monotonic() - wall,
    )
    save(OUT / "result.json", result)


if __name__ == "__main__":
    main()
