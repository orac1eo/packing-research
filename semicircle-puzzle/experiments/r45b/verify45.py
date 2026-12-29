"""Verify the archived R45 B digests, budget and matched replay summaries."""

import json
import subprocess
from hashlib import sha256
from pathlib import Path

ROOT = Path("experiments/runs")
NAMES = ("controls", "axis", "centroid", "projected", "ranking", "established", "pilot", "classify")


def checked(key: str) -> dict:
    path = ROOT / f"r45b_{key}"
    manifest = json.loads((path / "manifest.json").read_bytes())
    sources = manifest.get("scripts", manifest.get("sources"))
    for name, digest in sources.items():
        if key == "controls" and name == "experiments/r45b/audit45.py":
            data = subprocess.check_output(
                ["patch", "--quiet", "-o", "-", name, str(path / "launch.patch")]
            )
        else:
            data = Path(name).read_bytes()
        assert sha256(data).hexdigest() == digest, (name, key)
    result = json.loads((path / "result.json").read_bytes())
    if key == "pilot":
        assert result["search_wall_s"] <= manifest["config"]["budget_s"]
        assert (
            sha256((path / "candidate.json").read_bytes()).hexdigest() == result["candidate_sha256"]
        )
        assert sha256((path / "visited.npy").read_bytes()).hexdigest() == result["visited_sha256"]
    else:
        assert result["cpu_s"] <= manifest["budget_cpu_s"]
    return result


def main() -> None:
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    rows = {name: checked(name) for name in NAMES}
    cpu = sum(x.get("cpu_s", 0) for x in rows.values())
    wall = sum(x.get("wall_s", 0) for x in rows.values())
    assert cpu <= 380
    print("Diagnostic CPU and wall seconds", cpu, wall)
    print(
        "Pilot CPU and wall seconds", rows["pilot"]["search_cpu_s"], rows["pilot"]["search_wall_s"]
    )
    for key in ("ranking", "established"):
        assert all(r["old_order_differences"] == 0 for r in rows[key]["records"])
    assert all(r["predicted"] == r["recovered"] for r in rows["controls"]["records"])
    matched = rows["projected"]["records"]
    assert all(r["new_residual"] <= r["old_residual"] + 1e-11 for r in matched)
    assert all(not r["old_recovered"] or r["new_recovered"] for r in matched)
    report = rows["classify"]
    assert report["pilot_leaves"] == rows["pilot"]["counts"]["leaves"]
    assert report["unexplained"] == 0 and report["positive_matches"] == len(report["checked"])
    assert rows["pilot"]["official"]["valid"] and not report["official"]["valid"]
    print(
        "Archive matches",
        report["archived_matches"],
        "rejected and",
        report["positive_matches"],
        "accepted by the pinned scorer",
    )


if __name__ == "__main__":
    main()
