"""Geometry checks for the round-5 area linearization and projection."""

from pathlib import Path
from runpy import run_path

import numpy as np

from semipack.geometry import PairTable
from semipack.tolerance import official_pair_areas

PILOT = run_path(str(Path(__file__).resolve().parents[1] / "experiments" / "r5_area.py"))


def test_area_model_matches_official_polygon_and_contact_direction() -> None:
    distance = 1.9999
    placements = np.array([[0.0, 0.0, 0.0], [distance, 0.0, np.pi], [5.0, 2.0, 0.0]])
    pairs = PairTable.upper(len(placements))
    measured = PILOT["exact_areas"](placements, pairs)
    official = official_pair_areas(placements[:, :2], placements[:, 2], pairs)
    np.testing.assert_array_equal(measured, official)

    model = PILOT["area_model"](placements, pairs, 4e-6)
    np.testing.assert_array_equal(model.pairs.i, [0])
    np.testing.assert_array_equal(model.pairs.j, [1])
    np.testing.assert_array_equal(model.areas, measured[:1])
    # For two facing arcs, the exact lens derivative is the negative chord length.
    chord = np.sqrt(4.0 - distance**2)
    np.testing.assert_allclose(model.gradient[0, :2, 0], [chord, -chord], rtol=2e-3)


def test_rounded_projection_errors_are_in_base_frame() -> None:
    placements = np.array([[1.25, -0.73, -2.0], [-0.0900006, 1.16, 0.89]])
    state = PILOT["State"](placements, np.zeros(2), 3.0)
    phase = np.array([[0.2, 0.65, 0.85]])
    grid, errors = PILOT["rounded_phases"](state, phase)

    angle = (2 * phase[0, 2] - 1) * PILOT["CONFIG"]["projection_rotation_half_width_rad"]
    shift = (2 * phase[0, :2] - 1) * PILOT["CONFIG"]["projection_translation_half_width"]
    c, s = np.cos(angle), np.sin(angle)
    unrotated = (grid[0, :, :2] - shift) @ np.array([[c, s], [-s, c]])
    np.testing.assert_allclose(placements[:, :2] + errors[0, :, :2], unrotated, atol=1e-15)
    np.testing.assert_allclose(placements[:, 2] + errors[0, :, 2], grid[0, :, 2] + angle)
    np.testing.assert_array_equal(grid, np.round(grid, 6))
