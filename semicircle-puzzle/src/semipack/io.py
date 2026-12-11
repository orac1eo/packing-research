"""Serialisation of candidates in the competition's six-decimal JSON format."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from .model import N_SHAPES

DECIMALS = 6


def to_placements(x: np.ndarray, n: int = N_SHAPES) -> list[dict[str, float]]:
    """State vector to a list of `{x, y, theta}` records (unrounded)."""
    return [
        {"x": float(x[i]), "y": float(x[n + i]), "theta": float(x[2 * n + i])}
        for i in range(n)
    ]


def round_placements(placements: list[dict[str, float]]) -> list[dict[str, float]]:
    """Round every field to six decimals, as the official harness does."""
    return [
        {"x": round(p["x"], DECIMALS), "y": round(p["y"], DECIMALS), "theta": round(p["theta"], DECIMALS)}
        for p in placements
    ]


def serialize(placements: list[dict[str, float]]) -> str:
    """Canonical JSON text for a list of placements."""
    return json.dumps(placements, indent=2, allow_nan=False) + "\n"


def write_candidate(path: str | Path, placements: list[dict[str, float]]) -> str:
    """Write a rounded candidate and return its SHA-256 hex digest."""
    text = serialize(round_placements(placements))
    Path(path).write_text(text, encoding="utf-8")
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def read_candidate(path: str | Path) -> list[dict[str, float]]:
    """Read a candidate JSON file."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, list):
        raise TypeError("candidate must be a JSON array")
    return data


def sha256_file(path: str | Path) -> str:
    """SHA-256 hex digest of a file's bytes."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def state_from_placements(placements: list[dict[str, float]]) -> np.ndarray:
    """Rounded placements to a state vector with the MEC centre at the origin."""
    from .geometry import min_enclosing_circle

    P = np.array([[round(float(p["x"]), DECIMALS), round(float(p["y"]), DECIMALS)] for p in placements])
    TH = np.array([round(float(p["theta"]), DECIMALS) for p in placements])
    cx, cy, radius = min_enclosing_circle(P, TH)
    P = P - np.array([cx, cy])
    return np.concatenate([P[:, 0], P[:, 1], TH, [radius]])
