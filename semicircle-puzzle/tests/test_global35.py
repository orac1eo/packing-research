"""Regression checks for cap crossover and wall-colored contact signatures."""

import numpy as np

from semipack.model import unpack
from semipack.search import random_state


def test_splice_preserves_parents_and_rotates_normals(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r35b.search import splice

    rng = np.random.default_rng(42)
    a, b = random_state(rng), random_state(rng)
    originals = np.stack([a, b])
    p, t, _ = unpack(splice(a, b, 7, np.pi / 2))
    np.testing.assert_array_equal([a, b], originals)
    q, u, _ = unpack(b)
    selected = np.argsort(-q[:, 1] - 4 / (3 * np.pi) * np.sin(u))[-7:]
    loc, ang, _ = unpack(a)
    changed = np.flatnonzero(ang != t)
    assert len(changed) == 7
    assert np.array_equal(loc[ang == t], p[ang == t])
    order = changed[np.argsort(p[changed, 0] + 4 / (3 * np.pi) * np.cos(t[changed]))]
    np.testing.assert_allclose(p[order], q[selected, ::-1] * [-1, 1])
    np.testing.assert_allclose(t[order], u[selected] + np.pi / 2)


def test_signature_tracks_wall_and_ignores_labels(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r35b.control import REFERENCE, read_candidate, signature

    poses = np.array([[p[k] for k in ("x", "y", "theta")] for p in read_candidate(REFERENCE)])
    r = 2.948680783872
    expected = signature(poses, np.zeros(2), r)
    shifted = poses[::-1].copy()
    shifted[:, 1:] *= -1
    shifted[:, :2] += [3, 4]
    assert signature(shifted, np.array([3, 4]), r) == expected
    assert expected[1] > 0 and expected[2] > 0
    assert signature(poses, np.zeros(2), r + 1)[0] != expected[0]
