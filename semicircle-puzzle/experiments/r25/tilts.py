"""Combine the curved relative-angle cost with integer repair of a contact patch."""

from __future__ import annotations

import argparse
import time
from collections import Counter
from pathlib import Path

from conflicts import (
    ALL,
    BASE,
    BEST,
    FRAMES,
    INCIDENT,
    PATCH,
    ROOT,
    SUPPORT,
    TARGET,
    ContactSystem,
    columns,
    contact_system,
    np,
    read,
    sha256_file,
    source,
    write_report,
)
from directions import wedge
from pilot import THREAD_ENV, begin, checkpoint, verify
from scipy.optimize import linprog

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle

# The two endpoints of 1 occupy the first two wall rows.
WALL = (1, 1, 0, 2, 4, 5, 6, 7, 8, 11, 12)
GROUPS = ("patch", "incident", "fixed", "active", "open")


def supports(g: ContactSystem) -> tuple[int, ...]:
    return tuple(WALL[i] for i in np.flatnonzero(abs(g.b[30:]) < 1e-4))


def chords(p: np.ndarray, i: int, j: int, width: int = 10):
    """Majorize the integer normal penetration by every adjacent secant."""
    normal = np.array([np.cos(p[i, 2]), np.sin(p[i, 2])])
    delta = p[j, :2] - p[i, :2]
    u = 1e6 * delta @ normal
    v = delta @ [-normal[1], normal[0]]
    phi = (np.remainder(p[j, 2] - p[i, 2], 2 * np.pi) - np.pi) * 1e6
    h = np.arange(-width, width + 1)
    values = np.array([wedge(phi + k, v) for k in h])
    slopes = np.diff(values)
    assert np.all(np.diff(slopes) <= 1e-10)
    A = np.zeros((len(slopes), 45))
    A[:, 3 * j : 3 * j + 2] = normal
    A[:, 3 * i : 3 * i + 2] = -normal
    A[:, 3 * i + 2] = v + slopes
    A[:, 3 * j + 2] = -slopes
    return A, values[:-1] - slopes * h[:-1] - u


def constraints(g: ContactSystem, target: float):
    A, b = g.inequalities(target)
    # Only the two nearly opposed diameter contacts use a discrete angle envelope.
    keep = np.delete(np.arange(30), [0, 21])
    blocks = [(A[keep], b[keep]), chords(g.p, 0, 3), chords(g.p, 8, 9)]
    pairs = np.vstack([a for a, _ in blocks])
    rhs = np.concatenate([r for _, r in blocks])
    rows = np.vstack((pairs, A[30:]))
    return np.column_stack((rows, -np.r_[np.ones(len(pairs)), np.zeros(len(A) - 30)])), np.r_[
        rhs, b[30:]
    ]


def indices(g, group):
    if group == "active":
        # Keep the wall endpoint on body 1 stationary as well as its center.
        return np.setdiff1d(columns(ALL, supports(g)), [5])
    if group == "open":
        return columns(ALL, (1,))
    if group == "fixed":
        return columns(ALL, SUPPORT)
    return columns(INCIDENT if group == "incident" else PATCH, ())


def attempt(g, group, width, target, limit, relax):
    A, b = constraints(g, target)
    ids = indices(g, group)
    # A fixed center removes translations. The box is measured from the rejected poses.
    bounds = [(-width, width)] * len(ids) + [(0, None)]
    fit = (
        linprog(
            np.eye(len(ids) + 1)[-1],
            A[:, np.r_[ids, 45]],
            b,
            bounds=bounds,
            integrality=np.r_[np.ones(len(ids)), 0],
            options={"time_limit": limit, "mip_rel_gap": 0.0, "presolve": True},
        )
        if not relax
        else linprog(np.eye(len(ids) + 1)[-1], A[:, np.r_[ids, 45]], b, bounds=bounds)
    )
    if fit.status not in (0, 1, 2):
        raise ValueError(fit.message)
    report = {
        "group": group,
        "width": width,
        "target": target,
        "relaxed": relax,
        "status": ("optimal", "limited", "infeasible")[fit.status],
        "cost": fit.fun,
        "lower": fit.fun if fit.success else fit.get("mip_dual_bound"),
    }
    if fit.x is None or relax:
        return report, None
    change = np.zeros(45)
    change[ids] = np.rint(fit.x[:-1])
    p = (np.rint(g.p * 1e6) + change.reshape(15, 3)) / 1e6
    if np.max(abs(p[:, 2])) > np.pi:
        return report | {"angle": False}, None
    areas = ContactPatches(p, g.pairs, 1e-7).areas(p)
    r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
    report.update(
        delta=change.astype(int).tolist(),
        radius=float(r),
        area=float(areas.max()),
        bad=np.flatnonzero(areas > 1e-6).tolist(),
    )
    return report, p


def main(seed: int, out: Path):
    j = FRAMES[seed - 2501]
    cfg = {
        "seed": seed,
        "budget_s": 180,
        "threads": THREAD_ENV,
        "frame": j,
        "source_rejected": sha256_file(source(j)),
        "groups": GROUPS,
        "widths": [8, 64, 512, 1600],
        "targets": [TARGET, BEST - 1e-11],
        "solver_limit_s": 4.2,
    }
    files = [
        Path("experiments") / n
        for n in (
            "r25/tilts.py",
            "r25/conflicts.py",
            "r13c_stress.py",
            "r21/directions.py",
            "r12_search.py",
        )
    ]
    begin(
        out,
        BASE,
        cfg,
        "Discrete flat envelope",
        "Releasing the actual supporting bodies permits a repair",
        files,
    )
    start, cpu = time.perf_counter(), time.process_time()
    g = contact_system(read(source(j)))
    report = {"supports": supports(g), "cases": []}
    counts = Counter()
    best = BEST
    with (out / "grid.jsonl").open("w") as log:
        for target in cfg["targets"]:
            for width in cfg["widths"]:
                for group in GROUPS:
                    if time.perf_counter() - start > 174:
                        break
                    for relaxed in (True, False):
                        r, p = attempt(g, group, width, target, cfg["solver_limit_s"], relaxed)
                        report["cases"].append(r)
                        if not relaxed:
                            counts[r["status"]] += 1
                        if p is not None and r["area"] <= 1e-6 and r["radius"] < best - 1e-12:
                            best = checkpoint(out, p, best, counts, log, r)
                    write_report(out / "progress.json", report)
    search = {
        "counts": counts,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - start,
    }
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(out, search, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(2501, 2502, 2503))
    parser.add_argument("--run-id")
    args = parser.parse_args()
    main(args.seed, ROOT / (args.run_id or f"r25c_s{args.seed}"))
