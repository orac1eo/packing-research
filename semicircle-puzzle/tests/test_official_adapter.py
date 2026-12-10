"""Parity checks for the organizer's published baseline and rounding contract."""

from pathlib import Path

from semipack.official import load_solution, score_file

BASELINE = Path(__file__).resolve().parents[1] / "vendor" / "official" / "solution.json"


def test_baseline_score() -> None:
    result = score_file(BASELINE)
    assert result.valid
    assert result.score is not None
    assert abs(result.score - 3.5) < 1e-6


def test_submitted_values_are_rounded() -> None:
    placements = load_solution(BASELINE)
    assert placements[1].theta == round(3.141592653589793, 6)

