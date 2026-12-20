"""Audit saved grids and reconstruct coverage from the recorded worker prefixes."""

import json
from collections import Counter
from itertools import islice
from pathlib import Path

import numpy as np
from pilot39 import (
    BEST,
    RUNS,
    SOURCE,
    Released,
    check_angles,
    min_enclosing_circle,
    order,
    relative_core,
    sha256_file,
    unique_angles,
)


def read(path: Path):
    return json.loads(path.read_bytes())


def coverage() -> None:
    union = set()
    for arm, bank in [("b", SOURCE), ("d", RUNS / "r39c_multi/second.npy")]:
        pool = unique_angles(np.load(bank))
        total = Counter()
        for path in sorted(RUNS.glob(f"r39{arm}_s*")):
            cfg = read(path / "manifest.json")["config"]
            result = read(path / "result.json")
            assert sha256_file(bank) == cfg["bank"]
            assert sha256_file(path / "candidate.json") == result["candidate_sha256"]
            assert (
                result["official"]
                == read(path / "validation.json")
                == read(path / "audit.json")["official"]
            )
            counts = result["counts"]
            total.update(counts)
            indices = order(pool, cfg["part"], cfg["workers"], cfg["block"])
            union.update(int(pool[i, 0]) for i in islice(indices, counts["angles"]))
        print(arm, total, "cumulative distinct orientations", len(union))


def controls() -> None:
    folder = RUNS / "r39c_complete"
    for line in (folder / "trials.jsonl").read_text().splitlines():
        row = json.loads(line)
        path = folder / row["file"]
        audit = read(path.with_suffix(".audit.json"))
        assert sha256_file(path) == row["sha256"]
        assert audit["official"] == read(path.with_suffix(".validation.json"))
        assert audit["official"]["valid"] and audit["official"]["score"] == row["pinned"] > BEST
        assert not audit["exact"]["strict_nonoverlap"]
    folder = RUNS / "r39d_witness"
    records = read(folder / "result.json")["records"]
    assert len(records) == 2 and records[0]["coordinates"] != records[1]["coordinates"]
    for i, row in enumerate(records):
        path = folder / f"control{i}.json"
        audit = read(folder / f"control{i}_audit.json")
        assert sha256_file(path) == row["sha256"]
        assert audit["official"] == row["validation"]
        assert audit["official"]["valid"] and audit["official"]["score"] > BEST
        assert not audit["exact"]["strict_nonoverlap"]
        q = np.array([[r[k] for k in ("x", "y", "theta")] for r in read(path)])
        assert relative_core(q)[:8].tolist() == row["coordinates"]
        assert round(q[1, 2] * 1e6) == 2936721


def incumbent_replay() -> None:
    g = Released(1, 310, 0.76, 880)
    radii = []
    for _, _, _, _, poses in g.explore(2137960, BEST - 1e-10, 0.082, 130000, 2, 1100):
        for p in poses:
            q, _, _ = check_angles(p, g.model.pairs)
            assert q is not None
            radii.append(min_enclosing_circle(q[:, :2], q[:, 2])[2])
    assert len(radii) == 12 and min(radii) > BEST - 1e-10
    print("Independent radii of the 12 leaves", min(radii), max(radii))


if __name__ == "__main__":
    coverage()
    controls()
    incumbent_replay()
