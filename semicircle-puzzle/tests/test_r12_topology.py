"""Check that topology stress targets selected contacts and preserves graph invariance."""

from pathlib import Path
from runpy import run_path

import numpy as np
import pytest

from semipack.fast import kernel_name
from semipack.geometry import PairTable, pair_clearance
from semipack.io import read_candidate, state_from_placements
from semipack.model import N_SHAPES, pack, unpack

ROOT = Path(__file__).resolve().parents[1]


def test_contact_stress_targets_and_permutation_invariance(monkeypatch: pytest.MonkeyPatch) -> None:
    if kernel_name() != "c":
        pytest.skip("Compiled kernel unavailable")
    monkeypatch.syspath_prepend(str(ROOT / "experiments"))
    pilot = run_path(str(ROOT / "experiments/r12_topology.py"))
    state = state_from_placements(read_candidate(ROOT / "solutions/round11_strict.json"))
    points, angles, radius = unpack(state)
    pairs = PairTable.upper(N_SHAPES)
    clearance = pair_clearance(points, angles, pairs)
    rng = np.random.default_rng(1201)
    observed_modes = set()
    for _ in range(30):
        permutation = rng.permutation(N_SHAPES)
        assert pilot["fingerprint"](state) == pilot["fingerprint"](
            pack(points[permutation], angles[permutation], radius)
        )
        trial, margins, move = pilot["propose"](state, rng)
        selected = np.flatnonzero(margins != pilot["MARGIN"])
        assert 1 <= len(selected) <= 3
        assert np.all(clearance[selected] < 0.025)
        assert all(move["pivot"] in (pairs.i[k], pairs.j[k]) for k in selected)
        assert np.all(np.abs(margins[selected]) >= 0.06)
        assert np.all(np.abs(margins[selected]) <= 0.36)
        p, a, _ = unpack(trial)
        unchanged = np.arange(N_SHAPES) != move["pivot"]
        np.testing.assert_array_equal(p[unchanged], points[unchanged])
        np.testing.assert_array_equal(a[unchanged], angles[unchanged])
        if move["mode"] == "open":
            assert np.all(margins[selected] > 0)
        elif move["mode"] == "yield":
            assert np.all(margins[selected] < 0)
        observed_modes.add(move["mode"])
    assert observed_modes == {"open", "yield", "mixed"}
