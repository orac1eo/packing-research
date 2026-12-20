"""Rebuild every improving C phase and compare serialized bytes, including the fallback."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from r14c import ARMS, BASE, BATCH, block, dual_bounds, make_model, np, project

from semipack.io import round_placements, serialize, sha256_file


def replay(run: Path) -> dict:
    model = make_model()
    digest = sha256_file(run / "pool.npy")
    if digest != json.loads((run / "result.json").read_text())["pool_sha256"]:
        raise ValueError("Profile checksum mismatch")
    pool = np.load(run / "pool.npy", allow_pickle=False)
    manifest = json.loads((run / "manifest.json").read_text())
    config = manifest["config"]
    for source, expected in manifest["scripts"].items():
        if sha256_file(source) != expected:
            raise ValueError(f"Source checksum mismatch for {source}")
    if sha256_file(config["initial"]) != config["initial_sha256"]:
        raise ValueError("Continuous reference checksum mismatch")
    retained = BASE
    entries = []
    for line in (run / "grid.jsonl").read_text().splitlines():
        rec = json.loads(line)
        idx = rec["index"]
        seed = config["seed"]
        m, phases = block(model, pool, seed, rec["block"])
        hit, poses, _ = project(
            m, dual_bounds(m), phases[idx : idx + 1], ARMS[seed][1], threshold=0.695
        )
        if hit.tolist() != [0]:
            raise ValueError("Failed to replay phase")
        rows = [dict(zip(("x", "y", "theta"), map(float, row), strict=True)) for row in poses[0]]
        path = run / "incumbents" / rec["file"]
        if (
            path.read_text() != serialize(round_placements(rows))
            or sha256_file(path) != rec["sha256"]
        ):
            raise ValueError("Replayed candidate differs from checkpoint")
        rng = np.random.default_rng([seed, rec["block"]])
        coeff = rng.uniform(-130, 130, 2)
        anchor = int((rng.random(BATCH) ** 1.65 * len(pool))[idx])
        entries.append(
            {
                "block": rec["block"],
                "index": idx,
                "sha256": rec["sha256"],
                "byte_identical": True,
                "coefficients_micro": coeff.tolist(),
                "profile_rank": anchor + 1,
                "angle_1_anchor_microradians": int(pool[anchor, 0]),
                "profile_cost": float(pool[anchor, 1]),
            }
        )
        if rec["valid"]:
            retained = path
    if retained.read_bytes() != (run / "candidate.json").read_bytes():
        raise ValueError("Unexpected final candidate")
    return {
        "pool_sha256": digest,
        "entries": entries,
        "retained": str(retained),
        "sha256": sha256_file(retained),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.run), indent=2))
