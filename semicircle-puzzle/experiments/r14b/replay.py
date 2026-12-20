"""Repeat the integer enumeration at each improving anchor and compare serialized poses."""

import argparse
import json
from pathlib import Path

from run import Geometry, assign, np, reconstruct, sha256_file

from semipack.io import round_placements, serialize


def replay(directory: Path) -> int:
    manifest = json.loads((directory / "manifest.json").read_text())
    config = manifest["config"]
    for path, digest in manifest["scripts"].items():
        # Early manifests recorded the absolute checkout path of these four files.
        if Path(path).is_absolute():
            path = Path("experiments/r14b") / Path(path).name
        if sha256_file(path) != digest:
            raise ValueError(f"Source changed since search: {path}")
    if sha256_file(config["pool"]) != config["pool_sha256"]:
        raise ValueError("Profile bank has changed")
    pool = np.load(config["pool"])
    spread, mean, radius, limit = config["scale"]
    geometry = Geometry()
    retained = Path(manifest["source"])
    records = (directory / "grid.jsonl").read_text().splitlines()
    for line in records:
        rec = json.loads(line)
        frame = geometry.frame(pool[rec["anchor"]], config["profile_radius"])
        base, transform, T, z, e, J = geometry.system(frame, config["target"], spread, mean)
        hits, _ = assign(T, z, e, J, geometry.dual, radius, rec["cutoff"], limit)
        if not np.any(np.all(hits[:, 1:] == rec["q"], axis=1)):
            raise ValueError("Could not reproduce integer correction")
        poses = reconstruct(base, transform, rec["q"])
        rows = [dict(zip(("x", "y", "theta"), map(float, p), strict=True)) for p in poses]
        path = directory / "incumbents" / rec["file"]
        if (
            serialize(round_placements(rows)) != path.read_text()
            or sha256_file(path) != rec["sha256"]
        ):
            raise ValueError("Serialized poses differ from checkpoint")
        if rec["valid"]:
            retained = path
    if retained.read_bytes() != (directory / "candidate.json").read_bytes():
        raise ValueError("Unexpected retained file")
    return len(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", type=Path, nargs="+")
    for directory in parser.parse_args().directories:
        print(directory.name, replay(directory), "reproduced")
