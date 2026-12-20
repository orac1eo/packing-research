"""Matched phase statistics for the restored modes in round 14 A."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

from r14a import BATCH, INITIAL, MODES

RUNS = Path("experiments/runs")
REFERENCE = json.loads(INITIAL.read_text())["radius"]
ANALYTIC = json.loads(MODES.read_text())["analytic"]


def records(path: Path) -> dict[int, dict]:
    blocks = {}
    for line in path.read_text().splitlines():
        row = json.loads(line)
        if "radius" not in row:
            continue
        if row["phases"] != BATCH or row["block"] in blocks:
            raise ValueError("Unrecognized block size or duplicate")
        blocks[row["block"]] = row
    return blocks


def matched(seed: int) -> dict:
    runs = [RUNS / f"r14a_m{mode}_s{seed}" for mode in (2, 3)]
    two, three = [records(d / "blocks.jsonl") for d in runs]
    common = two.keys() & three.keys()
    counts = Counter()
    bins = [Counter() for _ in range(3)]
    for block in sorted(common):
        if two[block]["coefficients"][:2] != three[block]["coefficients"][:2]:
            raise ValueError("Mismatched tangent coefficients")
        groups = []
        for mode, run in zip(("two", "three"), (two, three), strict=True):
            keys = set()
            for group, index, estimate in run[block]["scores"]:
                expected = "uniform" if index < BATCH // 4 else "ranked"
                if group != expected or index in keys:
                    raise ValueError("Phase assignment mismatch")
                keys.add(index)
                counts[f"{mode}_{group}"] += 1
                for cutoff in [600, 650]:
                    if estimate < REFERENCE + cutoff * 1e-9:
                        counts[f"{mode}_{group}_below_{cutoff}e-9"] += 1
            groups.append(keys)
        a, b = groups
        # Post hoc diagnostic of the effect of the third coordinate.
        z = three[block]["coefficients"][2]
        bucket = bins[int(abs(z) * 1e6 // 2)]
        bucket.update(blocks=1, two=len(a), three=len(b))
        observed = (three[block]["radius"] - two[block]["radius"]) * 1e9
        predicted = (
            1e9
            * z
            * (ANALYTIC["radius_derivative_by_mode"][2] + 0.5 * ANALYTIC["eigenvalues"][2] * z)
        )
        bucket["radius_delta_nano"] += observed
        bucket["predicted_nano"] += predicted
        bucket["absolute_error_nano"] += abs(observed - predicted)
        counts["two_only"] += len(a - b)
        counts["three_only"] += len(b - a)
        counts["both"] += len(a & b)
        counts[
            "blocks_two_more"
            if len(a) > len(b)
            else "blocks_three_more"
            if len(a) < len(b)
            else "blocks_tied"
        ] += 1
    return {
        "seed": seed,
        "matched_blocks": len(common),
        "uniform_per_mode": len(common) * BATCH // 4,
        "ranked_per_mode": len(common) * 3 * BATCH // 4,
        "counts": dict(sorted(counts.items())),
        "by_absolute_third_coordinate_micro": [
            {
                "lower": 2 * i,
                "upper": 2 * i + 2,
                "blocks": b["blocks"],
                "two": b["two"],
                "three": b["three"],
                "mean_restored_radius_delta_nanounits": b["radius_delta_nano"] / b["blocks"],
                "mean_predicted_delta_nanounits": b["predicted_nano"] / b["blocks"],
                "mean_absolute_error_nanounits": b["absolute_error_nano"] / b["blocks"],
            }
            for i, b in enumerate(bins)
        ],
        "minimum_restored_radius": [min(d[k]["radius"] for k in common) for d in (two, three)],
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "measure": "Phase passed 0.70 microunit projected limit and polygon patch check (nonunique). Tighter estimates are descriptive post-analysis only.",
                "reference": REFERENCE,
                "matched": [matched(s) for s in (1401, 1402)],
            },
            indent=2,
        )
    )
