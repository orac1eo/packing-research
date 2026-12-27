"""Recheck the retained six-decimal files, the baseline and the public comparator."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from _ledger import SCORER_COMMIT

from semipack.audit import audit_file
from semipack.io import sha256_file
from semipack.plot import draw_packing

HISTORICAL = {
    "round11_strict": "r11a_block",
    "round9_official": "r9b_angles",
    "round9_guarded": "r9a_angles",
    "published_rorz": None,
    "baseline": None,
}


ROUND12 = {
    "round12_strict": "r12b2_strict",
    "round12_official": "r12c_wide_s1212",
    "round9_accepted": "r9c_angles",
    "published_rorz": None,
    "baseline": None,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--round15", action="store_true", help="reproduce the round 15 checks")
    group.add_argument("--round14", action="store_true", help="reproduce the round 14 checks")
    group.add_argument("--round12", action="store_true", help="reproduce the round 12 checks")
    group.add_argument("--round11", action="store_true", help="reproduce the historical checks")
    args = parser.parse_args()
    targets = {
        "round12_strict": "r12b2_strict",
        "round14_official": "r14b_near_s1411",
        "round12_official": "r12c_wide_s1212",
        "published_rorz": None,
        "baseline": None,
    }
    output = "round14_validation.json"
    if not (args.round14 or args.round12 or args.round11):
        targets = {
            "round12_strict": "r12b2_strict",
            "round15_official": "r15b_s1501",
            **targets,
        }
        output = "round15_validation.json"
        if not args.round15:
            targets = {
                "round12_strict": "r12b2_strict",
                "round40_official": "r40c_s4002",
                **targets,
            }
            output = "round40_validation.json"
    if args.round11 or args.round12:
        targets = HISTORICAL if args.round11 else ROUND12
        output = "final_validation.json" if args.round11 else "round12_validation.json"
    strict, competition = list(targets)[:2]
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
    for name, run in targets.items():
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
        if name in ("round12_official", "round14_official", "round15_official", "round40_official"):
            record = Path("experiments/runs") / run / "server_validation.json"
            check = json.loads(record.read_text())
            if (
                check["candidate_sha256"] != digest
                or check["changed_angles"]
                or not check["server"]["valid"]
                or check["server"]["score"] != official["score"]
            ):
                raise RuntimeError("Server validation record does not match the retained solution")
        audit = audit_file(path)
        if audit["official"] != official or not official["valid"]:
            raise RuntimeError(f"Repeat validation failed for {path}")
        if name == strict and not audit["exact"]["strict_nonoverlap"]:
            raise RuntimeError("Strict construction failed clearance check")
        checks[name] = {
            "path": str(path),
            "sha256": digest,
            "run": run,
            "official": official,
            "exact": audit["exact"],
        }
        print(name, official["score"], audit["strict_shape_status"], flush=True)
        if name in (strict, competition) and (args.round11 or args.round12 or name == competition):
            title = "Strict geometry" if name == strict else "Competition geometry"
            draw_packing(path, Path("paper/figures") / (name + ".pdf"), title=title)
    data = {
        "scorer_commit": SCORER_COMMIT,
        "scorer_files": hashes,
        "lock_sha256": sha256_file("uv.lock"),
        "results": checks,
    }
    (Path("experiments") / output).write_text(json.dumps(data, indent=2) + "\n")


if __name__ == "__main__":
    main()
