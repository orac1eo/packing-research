"""Compare reduced contact geometry with the full official polygons."""

import numpy as np
import pytest
from semicircle_packing.geometry import Semicircle, semicircle_polygon

from semipack.caps import ContactPatches
from semipack.geometry import PairTable, pair_clearance
from semipack.official import load_solution


@pytest.mark.parametrize("name", ["round6_official", "round4_strict"])
def test_cap_areas_and_derivatives(name):
    rows = np.array([[s.x, s.y, s.theta] for s in load_solution(f"solutions/{name}.json")])
    all_pairs = PairTable.upper(len(rows))
    near = pair_clearance(rows[:, :2], rows[:, 2], all_pairs) < 0.001
    pairs = PairTable(all_pairs.i[near], all_pairs.j[near])
    patches = ContactPatches(rows, pairs, 5e-5)
    rng = np.random.default_rng(7)
    for scale in [0, 1e-5]:
        trial = rows + rng.uniform(-scale, scale, rows.shape)
        polygons = [semicircle_polygon(Semicircle(*row)) for row in trial]
        full = [polygons[i].intersection(polygons[j]).area for i, j in zip(*pairs, strict=True)]
        np.testing.assert_allclose(patches.areas(trial), full, atol=2e-15)
    if name == "round6_official":
        h = 1e-9
        gradient = patches.jacobian(rows, pairs, h)
        v = rng.uniform(-1, 1, rows.shape)
        fd = (patches.areas(rows + h * v) - patches.areas(rows - h * v)) / (2 * h)
        np.testing.assert_allclose(np.einsum("kij,ij->k", gradient, v), fd, atol=2e-6)
