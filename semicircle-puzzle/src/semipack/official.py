"""Small, explicit adapter to the pinned organizer scorer."""

from __future__ import annotations

import json
from pathlib import Path

from semicircle_packing.geometry import Semicircle
from semicircle_packing.scoring import ValidationResult, validate_and_score


def load_solution(path: str | Path) -> list[Semicircle]:
    """Read a submission and apply the same six-decimal rounding as upstream run.py."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, list):
        raise TypeError("solution must be a JSON array")
    placements: list[Semicircle] = []
    for index, item in enumerate(data):
        if not isinstance(item, dict) or not all(key in item for key in ("x", "y", "theta")):
            raise ValueError(f"placement {index} must contain x, y, and theta")
        placements.append(
            Semicircle(
                x=round(float(item["x"]), 6),
                y=round(float(item["y"]), 6),
                theta=round(float(item["theta"]), 6),
            )
        )
    return placements


def score_file(path: str | Path) -> ValidationResult:
    """Score the serialized, rounded submission using the unmodified official judge."""
    return validate_and_score(load_solution(path))

