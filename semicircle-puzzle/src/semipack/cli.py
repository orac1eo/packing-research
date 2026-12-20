"""Command line entry points for pinned scoring and submission preflight."""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path

from semicircle_packing.scoring import validate_and_score

from .compatibility import compare_file, signed_pose, verdict
from .official import load_solution


def main() -> None:
    parser = argparse.ArgumentParser(description="Semicircle research tools")
    subcommands = parser.add_subparsers(dest="command", required=True)
    validate = subcommands.add_parser("validate", help="score a file with the frozen local judge")
    validate.add_argument("solution", type=Path)
    preflight = subcommands.add_parser(
        "preflight", help="check signed-angle compatibility before submission"
    )
    preflight.add_argument("solution", type=Path)
    preflight.add_argument(
        "--online",
        action="store_true",
        help="send the rounded coordinates to the public validation endpoint without submitting",
    )
    args = parser.parse_args()

    if args.command == "validate":
        poses = load_solution(args.solution)
        principal = [signed_pose(p) for p in poses]
        if any(p.theta != q.theta for p, q in zip(poses, principal, strict=True)):
            prediction = verdict(validate_and_score(principal))
            summary = (
                f"score {prediction.score}"
                if prediction.valid
                else f"invalid, overlap pairs {list(prediction.pairs)}"
            )
            print(
                f"Angles change under signed wrapping. Predicted server result ({summary}). "
                "Use semipack preflight --online for server validation.",
                file=sys.stderr,
            )
        result = validate_and_score(poses)
        print(json.dumps(asdict(result), indent=2, allow_nan=False))
        if not result.valid:
            raise SystemExit(1)
        return

    try:
        report = compare_file(args.solution, online=args.online)
    except (TypeError, ValueError, OSError, RuntimeError) as exc:
        parser.error(f"Preflight unavailable ({type(exc).__name__}). No submission was sent.")
    print(json.dumps(report, indent=2, allow_nan=False))
    decision = report["server"] if args.online else report["predicted"]
    if not report["pinned"]["valid"] or not decision["valid"]:
        raise SystemExit(1)
