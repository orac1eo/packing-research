"""Replay the finite exclusion, optionally recomputing every polygon intersection."""

from __future__ import annotations

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

from r16_box import BOUND, DELTAS, FILE, MICRO, OUT, SHA, masks, projections, sha256_file, solve


def verify(directory: Path = OUT, *, rebuild_pairs: bool = False):
    if sha256_file(FILE) != SHA:
        raise ValueError("Changed grid")
    grid = json.loads(FILE.read_text(), parse_float=Q, parse_int=Q)
    poses = []
    for row in grid:
        p = tuple(row[k] * MICRO for k in ("x", "y", "theta"))
        if any(v.denominator != 1 for v in p):
            raise ValueError("Off-grid input")
        poses.append([(int(p[0]) + i, int(p[1]) + j, int(p[2]) + k) for i, j, k in DELTAS])
    proof = json.loads((directory / "proof.json").read_text())
    normals, lower = projections(poses)
    if proof["normals"] != list(map(list, normals)) or proof["lower"] != lower:
        raise ValueError("Changed wall inequalities")
    tables = proof["tables"]
    if rebuild_pairs:
        pairs = json.loads((directory / "manifest.json").read_text())["pairs"]
        rebuilt, _ = masks(poses, pairs)
        if list(map(list, rebuilt)) != tables:
            raise ValueError("Polygon decisions differ from recorded tables")
    if any(not (row[13] & (1 << 13)) for _, _, row in tables):
        raise ValueError("Baseline not compatible")
    result = solve(tables, normals, lower, BOUND)
    if result["witness"] is not None:
        raise ValueError("Exclusion failed")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild-pairs", action="store_true")
    print(verify(rebuild_pairs=parser.parse_args().rebuild_pairs))
