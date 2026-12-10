"""Command line entry point for deterministic validation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .official import score_file


def main() -> None:
    parser = argparse.ArgumentParser(description="Semicircle research tools")
    subcommands = parser.add_subparsers(dest="command", required=True)
    validate = subcommands.add_parser("validate", help="score a JSON candidate with the official judge")
    validate.add_argument("solution", type=Path)
    args = parser.parse_args()

    if args.command == "validate":
        result = score_file(args.solution)
        report = {
            "valid": result.valid,
            "score": result.score,
            "mec": result.mec,
            "errors": result.errors,
        }
        print(json.dumps(report, indent=2, allow_nan=False))
        if not result.valid:
            raise SystemExit(1)

