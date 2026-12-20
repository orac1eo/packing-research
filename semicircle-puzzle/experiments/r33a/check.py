"""Recompute all required area and wall certificates from the input grids."""

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

from release import FREE, INPUTS, K, old, prior, triangle

ROOT = old.RUNS / "r33a_tight"
LONG = {(0, 6), (3, 7), (3, 14), (14, 9), (14, 10)}


def verify(grid: list, proof: dict, bound: str) -> None:
    assert proof["walls"] == list(old.walls(grid, K, proof["normals"], Fraction(bound)))
    shapes = [old.semicircle_polygon(old.Semicircle(*(x / old.U for x in p))) for p in grid]
    for i, j, g, rhs, minimum, kind in proof["contacts"]:
        assert i in FREE
        if kind == "triangle":
            first, second = triangle(grid[i]), triangle(grid[j])
        else:
            lens = shapes[i].intersection(shapes[j])
            if (i, j) in LONG:
                pts = list(lens.exterior.coords)
                marks = [min(pts), max(pts)]
                first, second = [old.long_patch(grid[t], 0, marks, 0, 0) for t in (i, j)]
            else:
                first, second = [old.patch(grid[t], lens) for t in (i, j)]
        value = old.certify(grid[i], grid[j], first, second, g, rhs, K, j in FREE)
        assert value == minimum > old.LIMIT, (i, j)


def run(out: Path) -> None:
    start, cpu = time.monotonic(), time.process_time()
    out.mkdir()
    manifest = json.loads((ROOT / "manifest.json").read_text())
    manifest["sources"]["experiments/r33a/check.py"] = old.digest(Path(__file__))
    manifest["inputs"].update(
        {str(ROOT / prior(p).name): old.digest(ROOT / prior(p).name) for p in INPUTS}
    )
    for name, digest in (manifest["sources"] | manifest["inputs"]).items():
        assert old.digest(Path(name)) == digest
    manifest.update(
        created_utc=old.now_utc(),
        budget_cpu_s=120,
        hypothesis="Rechecking all inequalities reproduces the exclusions, but a single angular slope may fail",
        method="Exact polygon and wall replay, ablation and leading radius control",
    )
    old.save(out / "manifest.json", manifest)
    results = []
    try:
        for path in INPUTS:
            proof = json.loads((ROOT / prior(path).name).read_text())
            grid = old.poses(path)
            control = path == old.FILE
            verify(grid, proof, old.CONTROL if control else old.LEADER)
            record = {"path": str(path), "certified": len(proof["contacts"])}
            if control:
                assert all(r[3] >= 0 for r in proof["contacts"])
                assert all(r[1] >= 0 for r in proof["walls"])
                proof["walls"] = list(old.walls(grid, K, proof["normals"], Fraction(old.LEADER)))
                # A negative constant inequality alone excludes the target.
                record["fixed_conflicts"] = [
                    row for row in proof["walls"] if row[1] < 0 and set(row[2::4]).isdisjoint(FREE)
                ]
                assert record["fixed_conflicts"]
                proof["walls"] = list(old.walls(grid, K, proof["normals"], Fraction(old.CONTROL)))
            record["full"] = old.search(proof, K, FREE)
            record["single"] = old.search(proof | {"contacts": proof["contacts"][:-5]}, K, FREE)
            print(record, flush=True)
            results.append(record)
            old.chain.cache_clear()
    finally:
        old.save(
            out / "result.json",
            {
                "runs": results,
                "cpu_s": time.process_time() - cpu,
                "wall_s": time.monotonic() - start,
            },
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run(Path(sys.argv[1]))
