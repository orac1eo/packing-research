"""Check the two independently certified packings and the partial reflection."""

import json

import numpy as np

from semipack.geometry import PairTable, pair_clearance


def test_distinct_graphs_and_exact_certificates(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from check_isomorphism import isomorphic
    from r36.verify36 import ROOT, check

    graphs = []
    for tag in "ab":
        assert check(ROOT, tag) >= 1996
        z = np.array(
            [
                [r[k] for k in ("x", "y", "theta")]
                for r in json.loads((ROOT / f"{tag}.json").read_bytes())
            ]
        )
        pairs = PairTable.upper(15)
        sd = pair_clearance(z[:, :2], z[:, 2], pairs)
        adj = [[None] * 15 for _ in z]
        assert (sd < 1e-4).sum() == 30
        for i, j in zip(pairs.i[sd < 1e-4], pairs.j[sd < 1e-4], strict=True):
            adj[i][j] = adj[j][i] = "contact"
        graphs.append(adj)
    assert isomorphic(*graphs) is None


def test_partial_reflection_keeps_pivot_and_is_an_involution(monkeypatch):
    for part in ["experiments", "experiments/r35", "experiments/r36"]:
        monkeypatch.syspath_prepend(part)
    from switch import FIXED, reflect

    z = np.random.default_rng(3601).normal(size=(15, 3))
    z[:, 2] = np.arctan2(np.sin(z[:, 2]), np.cos(z[:, 2]))
    q = reflect(z, 6, FIXED)
    np.testing.assert_array_equal(q[FIXED], z[FIXED])
    np.testing.assert_allclose(reflect(q, 6, FIXED), z, atol=1e-14)
