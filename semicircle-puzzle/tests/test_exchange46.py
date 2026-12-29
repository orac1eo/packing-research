"""Check the collective-release ablation and the geometric selection rules."""

import json

import numpy as np
import pytest

from semipack.model import pack


@pytest.fixture
def setup(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r45a.align45 import apply
    from r46a import exchange46, refit46

    z, refs, pairs = exchange46.sources()
    fits = json.loads(exchange46.DATA.read_text())["fits"]
    rec = max(fits, key=lambda f: f["shared_pairs"])
    q = apply(refs[rec["donor"]], rec["sign"], rec["angle"], rec["perm"])
    return exchange46, refit46, z, q, pairs


def test_opposition_is_signed_reflection_invariant(setup):
    mod, _, z, q, pairs = setup
    np.testing.assert_allclose(mod.angles(z[:, 2], pairs), 0.0, atol=2e-9)
    t = q[:, 2]
    a = mod.angles(t, pairs)
    np.testing.assert_allclose(mod.angles(mod.wrap(t + 2.406), pairs), a, atol=1e-14)
    np.testing.assert_allclose(mod.angles(mod.wrap(1.34 - t), pairs), -a, atol=1e-14)


def test_identical_ordinary_labels_and_whole_pair_releases(setup):
    mod, _, z, q, pairs = setup
    paired = set(pairs.ravel())
    samples = mod.windows(z, q, pairs)
    assert samples
    for a, b, rank in samples:
        assert a & b == a
        assert rank in {0, 1, 4, 12, 35}
        for i in range(15):
            if i not in paired:
                assert (a ^ b) & (1 << i) == 0
        for mask in (a, b):
            for i, j in pairs:
                assert (mask >> i) & 1 == (mask >> j) & 1
        for code in (a, b):
            p = mod.proposal(z, q, code, pairs, 1.0)
            count = int((abs(mod.angles(p[:, 2], pairs)) > 0.08).sum())
            assert count == 1 if code == a else count >= 2


def test_centroid_interpolation_does_not_rotate_nonselected_labels(setup):
    mod, _, z, q, pairs = setup
    _, code, _ = mod.windows(z, q, pairs)[0]
    full = mod.exchange(z, q, code)
    selected = pairs[((code >> pairs[:, 0]) & 1) == 1].ravel()
    rest = np.setdiff1d(np.arange(15), selected)
    for t in (0.0, 0.5, 1.0):
        p = mod.proposal(z, q, code, pairs, t)
        expected = (1.0 - t) * mod.moments(z)[0] + t * mod.moments(q)[0]
        np.testing.assert_allclose(mod.moments(p)[0][selected], expected[selected], atol=1e-13)
        np.testing.assert_array_equal(p[rest], full[rest])
        np.testing.assert_array_equal(p[:, 2], full[:, 2])


def test_fitting_selector_thins_duplicates_and_keeps_whole_trials(setup):
    mod, refit, z, q, _ = setup
    a, b = [pack(p[:, :2], p[:, 2], 2.95) for p in (z, q)]
    trials = np.array([[a, b], [a, b], [b, a]])
    keys = np.array([mod.fingerprint(z), mod.fingerprint(q)])
    rows = list(refit.selection([trials, trials], keys))
    assert len(rows) == len({(k, i) for k, i, _, _ in rows})
    assert {k for k, _, _, _ in rows} == {0, 1}
    assert all(cut == 0.0 for _, _, _, cut in rows)


def test_partial_reflection_assignment_and_radial_rejection(setup):
    _, _, z, _, _ = setup
    from r45a.align45 import apply
    from r46a.switch46 import match

    perm = np.random.default_rng(4601).permutation(15).tolist()
    positive = apply(z, 1, 0.461, perm)
    negative = apply(z, -1, 0.931, perm)
    combined = np.where((np.arange(15) % 2)[:, None], positive, negative)
    result = match(z, combined)
    assert result["match"]
    assert result["maximum_error"] < 1e-12
    combined[0, :2] *= 1.3
    assert not match(z, combined)["match"]
