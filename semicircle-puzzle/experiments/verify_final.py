"""Recheck the three retained files, the baseline and the public comparator."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from _ledger import SCORER_COMMIT

from semipack.audit import audit_file
from semipack.io import sha256_file
from semipack.plot import draw_packing

CHECKS = {
    "round11_strict": "r11a_block",
    "round9_official": "r9b_angles",
    "round9_guarded": "r9a_angles",
    "published_rorz": None,
    "baseline": None,
}


def main():
    cli = Path(sys.executable).with_name("semipack")
    upstream = Path("vendor/official")
    sources = (
        upstream / "run.py",
        upstream / "src/semicircle_packing/scoring.py",
        upstream / "src/semicircle_packing/geometry.py",
    )
    hashes = {str(path): sha256_file(path) for path in sources}
    pinned = Path("UPSTREAM.md").read_text()
    if not all(digest in pinned for digest in hashes.values()):
        raise RuntimeError("Scorer sources differ from the pinned checksums")
    checks = {}
    for name, run in CHECKS.items():
        path = (
            upstream / "solution.json"
            if name == "baseline"
            else Path("solutions") / (name + ".json")
        )
        cli_result = subprocess.run(
            [cli, "validate", path], text=True, capture_output=True, check=True
        )
        official = json.loads(cli_result.stdout)
        digest = sha256_file(path)
        if run:
            result = json.loads((Path("experiments/runs") / run / "result.json").read_text())
            if result["candidate_sha256"] != digest or result["official"] != official:
                raise RuntimeError(f"Mismatch with {run}")
        audit = audit_file(path)
        if audit["official"] != official or not official["valid"]:
            raise RuntimeError(f"Repeat validation failed for {path}")
        if name == "round11_strict" and not audit["exact"]["strict_nonoverlap"]:
            raise RuntimeError("Strict construction failed clearance check")
        checks[name] = {
            "path": str(path),
            "sha256": digest,
            "run": run,
            "official": official,
            "exact": audit["exact"],
        }
        print(name, official["score"], audit["strict_shape_status"], flush=True)
        if name in ("round11_strict", "round9_official"):
            title = "Strict geometry" if name == "round11_strict" else "Competition geometry"
            draw_packing(path, Path("paper/figures") / (name + ".pdf"), title=title)
    data = {
        "scorer_commit": SCORER_COMMIT,
        "scorer_files": hashes,
        "lock_sha256": sha256_file("uv.lock"),
        "results": checks,
    }
    Path("experiments/final_validation.json").write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
