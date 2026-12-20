"""Compare the frozen scorer to the empirically observed server angle convention.

Always start with the six-decimal payload. The remote verdict concerns exactly
this payload. No credential is needed for the public validation endpoint.
"""

from __future__ import annotations

import json
import math
import re
import urllib.error
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path

from semicircle_packing.geometry import Semicircle
from semicircle_packing.scoring import ValidationResult, validate_and_score

from .io import sha256_file
from .official import load_solution
from .submit import BASE_URL, USER_AGENT

PAIR = re.compile(
    r"(?:semicircles?|shapes?|pair)\s*[(#\[]?\s*(\d+)\s*(?:and|,|&)\s*#?(\d+)", re.IGNORECASE
)


@dataclass(frozen=True)
class Verdict:
    valid: bool
    score: float | None
    pairs: tuple[tuple[int, int], ...]


def rejection_pairs(errors: object) -> tuple[tuple[int, int], ...]:
    """Retain only shape indices, never arbitrary server error text."""
    found = set()
    for first, second in PAIR.findall(str(errors)):
        i, j = int(first), int(second)
        if 0 <= i < 15 and 0 <= j < 15 and i != j:
            found.add((min(i, j), max(i, j)))
    return tuple(sorted(found))


def verdict(result: ValidationResult) -> Verdict:
    return Verdict(bool(result.valid), result.score, rejection_pairs(result.errors))


def signed_pose(pose: Semicircle) -> Semicircle:
    """Map a serialized orientation to its principal value and re-quantize."""
    theta = round(math.remainder(pose.theta, math.tau), 6)
    return Semicircle(pose.x, pose.y, theta)


def decode_validation(data: object) -> Verdict:
    if not isinstance(data, dict) or type(data.get("valid")) is not bool:
        raise ValueError("No validation verdict in the server response")
    if data["valid"]:
        score = data.get("score")
        if type(score) not in (int, float) or not math.isfinite(score) or score <= 0:
            raise ValueError("No finite positive server score")
        return Verdict(True, float(score), ())
    return Verdict(False, None, rejection_pairs(data.get("errors", data.get("error", []))))


def remote_verdict(poses: list[Semicircle]) -> Verdict:
    """Perform a single public score check. This function cannot submit an entry."""
    payload = {"semicircles": [asdict(p) for p in poses]}
    request = urllib.request.Request(
        BASE_URL + "/packing/validate",
        data=json.dumps(payload, allow_nan=False).encode(),
        headers={
            "User-Agent": USER_AGENT,
            "Content-Type": "application/json",
            "Accept": "application/json",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=45) as response:
            data = json.load(response)
    except urllib.error.HTTPError as exc:
        if exc.code not in (400, 422):
            raise RuntimeError(f"Server validation returned HTTP {exc.code}") from None
        data = json.load(exc)
    return decode_validation(data)


def compare_file(path: Path, *, online: bool = False) -> dict:
    """Report the raw local score, a prediction and optional authoritative validation."""
    poses = load_solution(path)
    principal = [signed_pose(p) for p in poses]
    changed = [
        i for i, (a, b) in enumerate(zip(poses, principal, strict=True)) if a.theta != b.theta
    ]
    pinned = verdict(validate_and_score(poses))
    predicted = verdict(validate_and_score(principal)) if changed else pinned
    result = {
        "candidate_sha256": sha256_file(path),
        "changed_angles": changed,
        "pinned": asdict(pinned),
        "predicted": asdict(predicted),
        "server": None,
    }
    if online:
        result["server"] = asdict(remote_verdict(poses))
    return result
