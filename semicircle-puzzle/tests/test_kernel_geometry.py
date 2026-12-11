"""Checks of the exact geometry kernel against independent references."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest
from shapely.geometry import Polygon

from semipack.geometry import (
    PairTable,
    containment,
    farthest_points,
    min_enclosing_circle,
    pair_clearance,
)
from semipack.model import N_SHAPES, augmented_lagrangian_numpy, pack, unpack

ROOT = Path(__file__).resolve().parents[1]


def _support_f(a: np.ndarray) -> np.ndarray:
    """Support function of the unit half disk about the origin, f(a) = h(u.n)."""
    return np.where(a >= 0.0, 1.0, np.sqrt(np.maximum(0.0, 1.0 - a * a)))


def _bruteforce_clearance(pi, thi, pj, thj, n_dir: int = 4001) -> float:
    """Max over a dense fan of directions of the support-function bracket."""
    psi = np.linspace(0.0, 2 * math.pi, n_dir, endpoint=False)
    ux, uy = np.cos(psi), np.sin(psi)
    d = np.asarray(pj) - np.asarray(pi)
    return float(
        np.max(
            d[0] * ux
            + d[1] * uy
            - _support_f(ux * math.cos(thi) + uy * math.sin(thi))
            - _support_f(-(ux * math.cos(thj) + uy * math.sin(thj)))
        )
    )


def _dense_polygon(p, th, n_arc: int = 4000) -> Polygon:
    ang = np.linspace(th - math.pi / 2, th + math.pi / 2, n_arc)
    return Polygon(np.column_stack([p[0] + np.cos(ang), p[1] + np.sin(ang)]))


def _random_state(rng: np.random.Generator, n: int = 6, spread: float = 2.2):
    P = rng.uniform(-spread, spread, size=(n, 2))
    TH = rng.uniform(-math.pi, math.pi, size=n)
    return P, TH


def test_pair_table_count() -> None:
    assert PairTable.upper(15).count == 105


def test_pair_clearance_matches_bruteforce_support() -> None:
    rng = np.random.default_rng(20261211)
    pairs = PairTable.upper(6)
    worst = 0.0
    for _ in range(12):
        P, TH = _random_state(rng)
        sd = pair_clearance(P, TH, pairs)
        for k, (i, j) in enumerate(zip(pairs.i, pairs.j)):
            worst = max(worst, abs(float(sd[k]) - _bruteforce_clearance(P[i], TH[i], P[j], TH[j])))
    assert worst < 2e-3


def test_pair_clearance_sign_matches_dense_polygon() -> None:
    rng = np.random.default_rng(7)
    pairs = PairTable.upper(6)
    checked = 0
    for _ in range(12):
        P, TH = _random_state(rng)
        sd = pair_clearance(P, TH, pairs)
        for k, (i, j) in enumerate(zip(pairs.i, pairs.j)):
            if abs(float(sd[k])) < 1e-4:
                continue
            area = _dense_polygon(P[i], TH[i]).intersection(_dense_polygon(P[j], TH[j])).area
            assert (area > 0.0) == (float(sd[k]) < 0.0), (k, sd[k], area)
            checked += 1
    assert checked > 50


def test_pair_clearance_distance_matches_dense_polygon() -> None:
    rng = np.random.default_rng(11)
    pairs = PairTable.upper(6)
    worst = 0.0
    for _ in range(8):
        P, TH = _random_state(rng, spread=3.0)
        sd = pair_clearance(P, TH, pairs)
        for k, (i, j) in enumerate(zip(pairs.i, pairs.j)):
            if float(sd[k]) > 1e-3:
                dist = _dense_polygon(P[i], TH[i]).distance(_dense_polygon(P[j], TH[j]))
                worst = max(worst, abs(dist - float(sd[k])))
    assert worst < 1e-6


def test_known_clearance_values() -> None:
    pairs = PairTable.upper(2)
    # Two halves of one disk: flat sides coincide, clearance 0.
    P = np.array([[0.0, 0.0], [0.0, 0.0]])
    assert abs(float(pair_clearance(P, np.array([0.0, math.pi]), pairs)[0])) < 1e-12
    # Facing arcs at centre distance 2 - delta penetrate by delta.
    for delta in (0.0, 1e-3, 0.4):
        P = np.array([[0.0, 0.0], [2.0 - delta, 0.0]])
        assert abs(float(pair_clearance(P, np.array([0.0, math.pi]), pairs)[0]) + delta) < 1e-12
    # A downward arc above a horizontal flat side: distance is height minus 1.
    P = np.array([[0.0, 0.0], [0.3, 1.5]])
    assert abs(float(pair_clearance(P, np.array([-math.pi / 2, -math.pi / 2]), pairs)[0]) - 0.5) < 1e-12
    # A curved side above a flat side, and a flat side behind an arc.
    P = np.array([[0.0, 0.0], [0.0, 2.5]])
    assert abs(float(pair_clearance(P, np.array([math.pi / 2, math.pi / 2]), pairs)[0]) - 1.5) < 1e-12
    P = np.array([[0.0, 0.0], [1.5, 0.0]])
    assert abs(float(pair_clearance(P, np.array([0.0, 0.0]), pairs)[0]) - 0.5) < 1e-12
    # Two half disks sharing a lens: penetration equals the disk penetration.
    P = np.array([[0.0, 0.0], [1.5, 0.0]])
    assert abs(float(pair_clearance(P, np.array([0.0, math.pi]), pairs)[0]) + 0.5) < 1e-12


def test_flat_side_contact_gradients() -> None:
    """Flat-side contacts maximise at a kink of the support function."""
    pairs = PairTable.upper(2)
    h = 1e-7
    # Arc of shape 0 against the flat side of shape 1.  The foot of the
    # perpendicular from p_i to the flat line y = 1.3 is (0, 1.3), which lies
    # 0.3 away from the centre of that flat side.
    P = np.array([[0.0, 0.0], [0.3, 1.3]])
    TH = np.array([math.pi / 2, math.pi / 2])
    g = pair_clearance(P, TH, pairs, grad=True)
    assert abs(float(g.sd[0]) - 0.3) < 1e-12
    assert abs(float(g.dtj[0]) - (-0.3)) < 1e-12  # lever arm (p_j - p_i) . t_j
    assert abs(float(g.dti[0])) < 1e-12
    # Arc of shape 0 against an endpoint of shape 1: not a kink contact.
    P = np.array([[0.0, 0.0], [1.5, 1.3]])
    TH = np.array([0.0, math.pi / 2])
    assert abs(float(pair_clearance(P, TH, pairs)[0]) - (math.hypot(0.5, 1.3) - 1.0)) < 1e-12
    # Parallel flat sides with tangential offset s: kinked in both angles.
    for s in (0.0, 0.5, -0.7, 1.4):
        P = np.array([[0.0, 0.0], [s, 0.4]])
        TH = np.array([-math.pi / 2, math.pi / 2])  # facing flat sides
        assert abs(float(pair_clearance(P, TH, pairs)[0]) - 0.4) < 1e-12
        g = pair_clearance(P, TH, pairs, grad=True)
        for idx, ref in ((0, g.dti[0]), (1, g.dtj[0])):
            THp = TH.copy()
            THm = TH.copy()
            THp[idx] += h
            THm[idx] -= h
            right = (pair_clearance(P, THp, pairs)[0] - g.sd[0]) / h
            left = (g.sd[0] - pair_clearance(P, THm, pairs)[0]) / h
            assert ref >= min(left, right) - 1e-5 and ref <= max(left, right) + 1e-5


def test_pair_gradient_matches_finite_differences() -> None:
    rng = np.random.default_rng(3)
    pairs = PairTable.upper(6)
    h = 1e-6
    for _ in range(6):
        P, TH = _random_state(rng)
        g = pair_clearance(P, TH, pairs, grad=True)
        for k, (i, j) in enumerate(zip(pairs.i, pairs.j)):
            for axis in (0, 1):
                for idx, sign in ((i, -1.0), (j, 1.0)):
                    Pp = P.copy()
                    Pm = P.copy()
                    Pp[idx, axis] += h
                    Pm[idx, axis] -= h
                    fd = (pair_clearance(Pp, TH, pairs)[k] - pair_clearance(Pm, TH, pairs)[k]) / (2 * h)
                    ref = sign * (g.ux[k] if axis == 0 else g.uy[k])
                    assert abs(fd - ref) < 1e-5
            for idx, ref in ((i, g.dti[k]), (j, g.dtj[k])):
                THp = TH.copy()
                THm = TH.copy()
                THp[idx] += h
                THm[idx] -= h
                fd = (pair_clearance(P, THp, pairs)[k] - pair_clearance(P, THm, pairs)[k]) / (2 * h)
                assert abs(fd - ref) < 1e-5


def test_containment_matches_dense_boundary_sampling() -> None:
    rng = np.random.default_rng(5)
    ang = np.linspace(-math.pi / 2, math.pi / 2, 4001)
    s = np.linspace(-1.0, 1.0, 401)
    for _ in range(20):
        P, TH = _random_state(rng)
        c = rng.uniform(-3.0, 3.0, size=2)
        rho = containment(P, TH, c)
        for i in range(len(P)):
            nx, ny = math.cos(TH[i]), math.sin(TH[i])
            arc = P[i] + np.column_stack([np.cos(TH[i] + ang), np.sin(TH[i] + ang)])
            flat = P[i] + np.outer(s, [-ny, nx])
            samples = np.vstack([arc, flat])
            brute = float(np.max(np.hypot(samples[:, 0] - c[0], samples[:, 1] - c[1])))
            assert abs(brute - float(rho[i])) < 1e-6
            far = farthest_points(P[i : i + 1], TH[i : i + 1], c)[0]
            assert abs(math.hypot(far[0] - c[0], far[1] - c[1]) - float(rho[i])) < 1e-12


def test_containment_gradient_matches_finite_differences() -> None:
    rng = np.random.default_rng(9)
    h = 1e-6
    for _ in range(8):
        P, TH = _random_state(rng)
        c = rng.uniform(-3.0, 3.0, size=2)
        g = containment(P, TH, c, grad=True)
        for i in range(len(P)):
            for axis in (0, 1):
                Pp = P.copy()
                Pm = P.copy()
                Pp[i, axis] += h
                Pm[i, axis] -= h
                fd = (containment(Pp, TH, c)[i] - containment(Pm, TH, c)[i]) / (2 * h)
                assert abs(fd - (g.gx[i] if axis == 0 else g.gy[i])) < 1e-5
            THp = TH.copy()
            THm = TH.copy()
            THp[i] += h
            THm[i] -= h
            fd = (containment(P, THp, c)[i] - containment(P, THm, c)[i]) / (2 * h)
            assert abs(fd - g.gt[i]) < 1e-5


def _load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    data = json.loads(path.read_text(encoding="utf-8"))
    P = np.array([[round(float(d["x"]), 6), round(float(d["y"]), 6)] for d in data])
    TH = np.array([round(float(d["theta"]), 6) for d in data])
    return P, TH


@pytest.mark.parametrize(
    "rel,expected",
    [
        ("vendor/official/solution.json", 3.5),
        ("solutions/published_rorz.json", 2.948526950912552),
    ],
)
def test_mec_matches_official_on_known_inputs(rel: str, expected: float) -> None:
    from semipack.official import score_file

    P, TH = _load(ROOT / rel)
    _, _, radius = min_enclosing_circle(P, TH)
    assert abs(radius - expected) < 1e-9
    official = score_file(ROOT / rel)
    assert official.mec is not None
    assert abs(official.mec[0] - min_enclosing_circle(P, TH)[0]) < 1e-8
    assert abs(official.mec[1] - min_enclosing_circle(P, TH)[1]) < 1e-8


def test_augmented_lagrangian_gradient_matches_finite_differences() -> None:
    rng = np.random.default_rng(13)
    pairs = PairTable.upper(N_SHAPES)
    x = pack(
        rng.uniform(-2.0, 2.0, size=(N_SHAPES, 2)),
        rng.uniform(-math.pi, math.pi, size=N_SHAPES),
        2.6,
    )
    lam_pair = rng.uniform(0.0, 0.05, size=pairs.count)
    lam_cont = rng.uniform(0.0, 0.05, size=N_SHAPES)
    _, grad = augmented_lagrangian_numpy(x, pairs, 37.0, lam_pair, lam_cont, 1e-3)
    h = 1e-6
    for k in range(len(x)):
        xp = x.copy()
        xm = x.copy()
        xp[k] += h
        xm[k] -= h
        fd = (
            augmented_lagrangian_numpy(xp, pairs, 37.0, lam_pair, lam_cont, 1e-3)[0]
            - augmented_lagrangian_numpy(xm, pairs, 37.0, lam_pair, lam_cont, 1e-3)[0]
        ) / (2 * h)
        assert abs(fd - grad[k]) < 1e-4 * max(1.0, abs(grad[k]))


def test_compiled_kernel_matches_numpy_reference() -> None:
    """The optional C kernel must agree with the NumPy reference to rounding."""
    from semipack import fast

    if fast.load_kernel() is None:
        pytest.skip("compiled kernel unavailable")
    rng = np.random.default_rng(0)
    pairs = PairTable.upper(N_SHAPES)
    for t in range(40):
        x = pack(
            rng.uniform(-2.4, 2.4, size=(N_SHAPES, 2)),
            rng.uniform(-math.pi, math.pi, size=N_SHAPES),
            rng.uniform(2.0, 3.4),
        )
        lam_pair = rng.uniform(0.0, 0.2, size=pairs.count) if t % 2 else np.zeros(pairs.count)
        lam_cont = rng.uniform(0.0, 0.2, size=N_SHAPES) if t % 2 else np.zeros(N_SHAPES)
        mu = 10.0 ** float(rng.uniform(0.0, 5.0))
        v0, g0 = augmented_lagrangian_numpy(x, pairs, mu, lam_pair, lam_cont, 1e-3)
        v1, g1 = fast.augmented_lagrangian_c(x, pairs, mu, lam_pair, lam_cont, 1e-3)
        assert abs(v0 - v1) < 1e-12 * max(1.0, abs(v0))
        assert np.max(np.abs(g0 - g1)) < 1e-12 * max(1.0, float(np.max(np.abs(g0))))
        P = np.column_stack([x[:N_SHAPES], x[N_SHAPES : 2 * N_SHAPES]])
        TH = x[2 * N_SHAPES : 3 * N_SHAPES]
        sd_c, _, _, dti_c, dtj_c = fast.pair_clearance_c(P, TH)
        ref = pair_clearance(P, TH, pairs, grad=True)
        assert np.max(np.abs(sd_c - ref.sd)) < 1e-12
        assert np.max(np.abs(dti_c - ref.dti)) < 1e-12
        assert np.max(np.abs(dtj_c - ref.dtj)) < 1e-12


def test_unpack_pack_roundtrip() -> None:
    rng = np.random.default_rng(1)
    P = rng.normal(size=(N_SHAPES, 2))
    TH = rng.normal(size=N_SHAPES)
    x = pack(P, TH, 2.9)
    P2, TH2, R = unpack(x)
    assert np.allclose(P, P2) and np.allclose(TH, TH2) and R == 2.9
