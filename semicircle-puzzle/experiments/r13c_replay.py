"""Rebuild every improving C phase and compare serialized bytes, including the fallback."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from r13c import BASE, BLOCK, dual_bounds, make_model, project, samples

from semipack.io import round_placements, serialize, sha256_file


def replay(run: Path) -> dict:
    model = make_model()
    weights = dual_bounds(model)
    config = json.loads((run / "manifest.json").read_text())["config"]
    retained = BASE
    entries = []
    for line in (run / "grid.jsonl").read_text().splitlines():
        rec = json.loads(line)
        batch, idx = divmod(rec["phase"], BLOCK)
        sample = samples(config["seed"], batch * BLOCK)[idx : idx + 1]
        hit, poses, _ = project(model, weights, sample, config["ceiling"])
        if hit.tolist() != [0]:
            raise ValueError("Failed to replay phase")
        rows = [dict(zip(("x", "y", "theta"), map(float, row), strict=True)) for row in poses[0]]
        path = run / "incumbents" / rec["file"]
        if (
            path.read_text() != serialize(round_placements(rows))
            or sha256_file(path) != rec["sha256"]
        ):
            raise ValueError("Replayed candidate differs from checkpoint")
        entries.append({"phase": rec["phase"], "sha256": rec["sha256"], "byte_identical": True})
        if rec["valid"]:
            retained = path
    if retained.read_bytes() != (run / "candidate.json").read_bytes():
        raise ValueError("Unexpected final candidate")
    return {"entries": entries, "retained": str(retained), "sha256": sha256_file(retained)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.run), indent=2))
