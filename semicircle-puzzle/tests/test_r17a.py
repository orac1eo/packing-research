"""Check the archived radial comparison and the circular-segment transfer."""

import subprocess
from fractions import Fraction as Q
from hashlib import sha256
from math import atan, sqrt
from pathlib import Path

from scipy.integrate import quad

RUN = Path("experiments/runs/r17a_bound")


def test_radial_proof_data() -> None:
    # Full interval replay is a separate long-running check in the run instructions.
    data = (RUN / "2.834_210a.txt").read_bytes()
    assert sha256(data).hexdigest() == (
        "71ee7b219d61d50d7c9911dbfe69e8b584001193377fa902f4fcbfddabba1869"
    )
    target, *lines = data.decode().splitlines()
    assert target == "2834000"
    rings = [tuple(map(int, line.split())) for line in lines]
    assert len(rings) == 206
    assert all(0 < r < 2834000 and r != 1000000 and w > 0 for r, w in rings)
    capacity = 2 * 10**6 * sum(w for r, w in rings)
    log = (RUN / "2.834_210a.check").read_text().splitlines()
    assert log[0] == "R in microunits 2834000 rings 206 boxes 6823297 leaves 3410796"
    assert log[1] == f"15 * minimum 20000000003539605 > capacity {capacity}"
    assert 20_000_000_003_539_605 > capacity


def test_two_segments_and_polygon_transfer() -> None:
    # Coordinates divided by t. At x=2, y=1 the squared distances are 5 and 2.
    # On the common vertical strip the test disk lies inside the unit circle.
    t2 = Q(1, 5)
    assert (2**2 + 1) * t2 == 1
    assert ((2 - 1) ** 2 + 1) * t2 == 2 * t2
    # Disk area minus four test-disk segments plus two caps of the unit circle.
    # The coefficient of pi vanishes and the remaining linear terms cancel.
    assert 2 * t2 - 4 * (t2 / 2) == 0
    assert 4 * t2 - 2 * (2 * t2) == 0
    alpha_lower = sum(Q((-1) ** j, (2 * j + 1) * 2 ** (2 * j + 1)) for j in range(6))
    delta = Q("0.0010385")
    inner = Q("0.9999999")
    assert 2 * alpha_lower * (delta * inner) ** 2 > Q("1e-6")
    assert Q("2.834") * (1 - delta) * inner - Q("1e-9") > Q("2.8310566")


def test_quarter_turn_overlap() -> None:
    # Independent numerical check using vertical slices in the frame at c.
    t = 1 / sqrt(5)

    def width(u: float) -> float:
        half_chord = sqrt(max(0, 1 - (u + t) ** 2))
        bottom = max(-half_chord, -t)
        top = min(half_chord, sqrt(1 - u**2) - t)
        return max(0, top - bottom)

    area, _ = quad(width, -t, 1 - t, points=[t], epsabs=1e-12, epsrel=1e-12)
    assert abs(area - 2 * atan(0.5)) < 1e-12


def test_integer_replay_rejects_bad_certificate(tmp_path: Path) -> None:
    exe = tmp_path / "replay"
    subprocess.run(
        ["c++", "-std=c++17", "-O3", "experiments/r17a/replay.cpp", "-o", exe], check=True
    )
    witness = tmp_path / "weights.txt"
    for entry, expected in (
        ("500000 1", 1),  # A single ring can be missed entirely.
        ("500000 -1", 2),
        ("500000 20000000001", 2),
        ("1000000 1", 2),  # A boundary can coincide with a charging circle.
        ("500000 1\n600000", 2),
    ):
        witness.write_text(f"2834000\n{entry}\n")
        assert subprocess.run([exe, witness], check=False, timeout=10).returncode == expected
