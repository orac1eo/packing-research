"""Check the lowest equal-radius signature pair for an independent partial reflection."""

import json
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from r45a.align45 import RUNS, manifest, save
from r46a.switch46 import match
from r47c.check47 import OUT as FIT
from r47c.groups47 import FILES, HERE, sources

OUT = RUNS / "r47c_switch"


def centered(r: dict) -> np.ndarray:
    z = np.array(r["placements"])
    z[:, :2] -= np.array(r["center"])
    return z


def main() -> None:
    paths = [
        FIT / "survivors.json",
        FIT / "comparison.json",
        *FILES,
        HERE / "groups47.py",
        HERE / "check47.py",
        HERE / "switch47.py",
        Path("experiments/r46a/switch46.py"),
    ]
    manifest(
        OUT,
        "Compare the first different signature pair at matching radii by partial reflection",
        "A second 28-pair family reproduces the radial switch of the round 45 and 46 sources.",
        "deterministic",
        paths,
        budget_cpu_s=2,
        tolerance=1e-6,
        maximum_pose_error=1e-4,
    )
    cpu, wall = time.process_time(), time.monotonic()
    refs = sources()
    control = match(refs["h"], refs["k"])
    rows = json.loads(paths[0].read_text())["fits"]
    fits = {}
    for r in sorted(rows, key=lambda q: q["radius"]):
        if r["signature"][1] == 28:
            fits.setdefault(r["signature"][0], r)
    matches = [
        (a, b)
        for a, b in combinations(fits.values(), 2)
        if abs(a["radius"] - b["radius"]) < 1e-6
        and not (a["earlier_signature"] and b["earlier_signature"])
    ]
    result = {"control": control, "eligible_pairs": len(matches)}
    if matches:
        a, b = min(matches, key=lambda pair: max(r["radius"] for r in pair))
        if b["earlier_signature"]:
            a, b = b, a
        result["sources"] = [
            {k: r[k] for k in ("signature", "trial", "mode", "seed", "radius")} for r in (a, b)
        ]
        result["candidate"] = match(centered(a), centered(b))
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.monotonic() - wall)
    save(OUT / "result.json", result)


if __name__ == "__main__":
    main()
