"""Finish four omitted first releases and rank adjacent paths by their local radial slope."""

import json
import sys
import time
from pathlib import Path

import numpy as np
from r45a.align45 import HERE, INPUTS, RUNS, manifest, references, save
from r45a.exchange45 import fingerprint, layout
from r45a.flex45 import FLEX, Chart
from r45a.grid45 import GRID, cpu, project, validate
from r45a.polish45 import POLISH

EVENTS = RUNS / "r45a_events"
BUDGET = 16


def branches(events: list, chart: Chart):
    """Orient each departing tangent toward increasing slack in its released constraint."""
    queue = []
    for key, y, active in events:
        jac = chart.gaps(y)[1]
        for idx in active:
            act = active[active != idx]
            try:
                t = chart.tangent(y, act, jac[idx])
            except np.linalg.LinAlgError:
                continue
            queue.append((float(t[-1]), key, int(idx), y, act, t))
    return sorted(queue, key=lambda r: r[:3])


def main() -> None:
    paths = [
        FLEX / "result.json",
        FLEX / "paths.jsonl",
        POLISH / "survivors.json",
        GRID / "result.json",
        *INPUTS,
        *(HERE / f"{name}45.py" for name in ("exchange", "polish", "grid", "flex", "events")),
        Path("experiments/r7_strict.py"),
    ]
    manifest(
        EVENTS,
        "Complete first releases and continue the smallest-radius events by tangent slope",
        "A second release chosen by initial slope can beat the 28-pair fit.",
        "deterministic",
        paths,
        budget_cpu_s=BUDGET,
        events=4,
        minimum_improvement=1e-6,
    )
    start, wall = cpu(), time.monotonic()
    sys.stdout = (EVENTS / "stdout.log").open("x", buffering=1)
    sys.stderr = (EVENTS / "stderr.log").open("x", buffering=1)
    roots = json.loads(paths[0].read_text())["roots"]
    rows = [json.loads(line) for line in paths[1].read_text().splitlines()]
    fits = json.loads(paths[2].read_text())["fits"]
    src = min((r for r in fits if r["mode"] == "fixed"), key=lambda r: r["radius"])
    z = np.array(src["placements"])
    z[:, :2] -= np.array(src["center"])
    chart = Chart(z, src["radius"])
    end = start + BUDGET - 5
    best = chart.x
    first, second, adjacent = [], [], []
    done = {r["key"] for r in rows if r["status"] != "budget"}
    pending = sorted(set(range(2, 90)) - done)
    revisit = {}
    for row in sorted(rows, key=lambda v: v["end_radius"]):
        if row["depth"] == 1 and row["status"] == "contact":
            revisit.setdefault(round(row["end_radius"], 7), row["key"])
    anchors = list(revisit.values())[:4]
    for key in pending + anchors:
        if cpu() > end:
            break
        k, j = divmod(key - 2, 44)
        base = roots[k]
        x = np.array(base["endpoint"])
        idx = base["active"][j]
        act = np.array(sorted(set(base["active"] + [base["hit"]]) - {idx}))
        y, low, info = chart.walk(x, act, chart.gaps(x)[1][idx], end)
        first.append({"key": key, "released": idx, "endpoint": y.tolist(), **info})
        if low[-1] < best[-1]:
            best = low
        if key in anchors and info["hit"] is not None:
            adjacent.append((key, y, np.sort(np.r_[act, info["hit"]])))
    directions = branches(adjacent, chart)
    for slope, key, idx, x, act, tangent in directions:
        if cpu() > end:
            break
        y, low, info = chart.walk(x, act, tangent, end)
        second.append(
            {
                "from": key,
                "released": idx,
                "slope": slope,
                "end_radius": y[-1],
                "minimum": low[-1],
                **info,
            }
        )
        if low[-1] < best[-1]:
            best = low
    result = {
        "previously_missing": pending,
        "anchors": anchors,
        "first": first,
        "second": second,
        "available_directions": len(directions),
        "best_radius": float(best[-1]),
    }
    if best[-1] < chart.x[-1] - 1e-6:
        q = layout(best)
        dist = min(abs(fingerprint(q) - fingerprint(p)).max() for p in references().values())
        result["candidate"] = q.tolist()
        if dist > 0.005:
            grid, _ = project(q, q, end)
            result["print"] = validate(EVENTS, "distinct", grid)
    result.update(cpu_s=cpu() - start, wall_s=time.monotonic() - wall)
    save(EVENTS / "result.json", result)
    print(pending, anchors, len(second), len(directions), result["best_radius"], result["cpu_s"])


if __name__ == "__main__":
    main()
