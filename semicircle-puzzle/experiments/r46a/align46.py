"""Align the four earlier graphs with the round 45 collective-release target."""

import json
import time
from pathlib import Path

import numpy as np
from r45a.align45 import INPUTS, RUNS, aligned, manifest, references, save
from r45a.grid45 import GRID
from r45a.polish45 import POLISH

HERE = Path("experiments/r46a")
ALIGN = RUNS / "r46a_align"
FILES = [*INPUTS, POLISH / "survivors.json", GRID / "result.json"]
SOURCE = Path("experiments/r45a")
SEEDS = (4601, 4602)
PILOTS = [RUNS / f"r46a_s{s}" for s in SEEDS]


def sources() -> tuple[np.ndarray, dict, np.ndarray]:
    info = json.loads(FILES[-1].read_text())["checks"]["fixed"]
    fits = json.loads(FILES[-2].read_text())["fits"]
    rec = next(
        r
        for r in fits
        if r["mode"] == "fixed"
        and r["trial"] == info["source"]["trial"]
        and r["seed"] == info["source"]["seed"]
    )
    z = np.array(rec["placements"])
    z[:, :2] -= np.array(rec["center"])
    opposed = np.array(info["strict_fit_support"]["opposed"])
    assert opposed.shape == (4, 2)
    return z, references(), opposed


def main() -> None:
    manifest(
        ALIGN,
        "Rigid centroid assignment of two 30-pair and two 31-pair layouts to the 28-pair exchange",
        "At least one alignment preserves 24 of 28 near pairs and changes two opposed pairs.",
        "deterministic",
        [*FILES, HERE / "align46.py", SOURCE / "polish45.py", SOURCE / "grid45.py"],
        budget_cpu_s=10,
    )
    wall, cpu = time.monotonic(), time.process_time()
    base, refs, opposed = sources()
    rows = []
    summary = {}
    for name, donor in refs.items():
        fits = aligned(base, donor)
        for rec in fits:
            changes = [i for i, pair in enumerate(opposed.tolist()) if pair in rec["changes"]]
            rows.append(dict(donor=name, opposed_changes=changes, **rec))
        summary[name] = {
            "fits": len(fits),
            "closest": fits[0]["error"],
            "closest_pairs": fits[0]["shared_pairs"],
            "max_pairs": max(q["shared_pairs"] for q in fits),
            "max_pairs_changing_two": max(
                (
                    r["shared_pairs"]
                    for r in rows
                    if r["donor"] == name and len(r["opposed_changes"]) >= 2
                ),
                default=None,
            ),
        }
    save(ALIGN / "alignments.json", {"fits": rows})
    save(
        ALIGN / "result.json",
        {
            "anchors": summary,
            "opposed": opposed.tolist(),
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - wall,
        },
    )


if __name__ == "__main__":
    main()
