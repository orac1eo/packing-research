"""Diagnose residual deficits while searching displaced or support-conditioned grids."""

from collections import Counter
from functools import partial

from compare import JOINT
from pose import FREE
from project import explore
from slices import LIFT, TILTS, Slices, np

CENTER5 = np.flatnonzero((FREE == 15) | (FREE == 16))
KEEP = ~np.any(LIFT[CENTER5] != 0, axis=0)


def wedge(phi: float, v: float) -> float:
    """Flat-fragment contact threshold of round 19 in millionths."""
    width = 2 + v
    if abs(phi) * width**2 <= 2:
        return 1 / width - phi * v / 2
    return np.sqrt(2 * abs(phi)) + (-phi * (1 + v) if phi > 0 else phi)


class Displaced(Slices):
    branch = staticmethod(partial(explore, source=JOINT))

    def __init__(self, spread, mean, amplitude, a, b):
        self.shift = [450 + a, 110 + b]
        super().__init__(spread, mean, amplitude)
        self.worst = Counter()
        self.closest = None
        self.observe = self.track
        p, q = self.model.state.placements[[0, 3]]
        tangent = np.array([-np.sin(p[2]), np.cos(p[2])])
        v = tangent @ (q[:2] - p[:2])
        phi = (q[2] - p[2] - np.pi) * 1e6
        self.penalties = {}
        for sign, entries in TILTS.items():
            penalties = []
            for offset, _ in entries:
                d = sign * (3141593 - np.pi * 1e6) + offset
                excess = wedge(phi, v) - wedge(d, v) - (d - phi) * self.a[0, 11]
                penalties.append((sign * 3141593 + offset, excess))
            self.penalties[sign] = penalties

    def angles(self, base, count):
        diff = base[3, 2] - base[0, 2]
        sign = 1 if diff > 0 else -1
        return [(d - diff, penalty) for d, penalty in self.penalties[sign][:count]]

    def track(self, anchor, branch, slack, delta):
        pair = -slack[:, :30]
        wall = -(slack[:, 30:] @ self.dual.T).min(axis=1)
        damage = np.column_stack((pair, wall))
        self.worst.update(map(int, damage.argmax(axis=1)))
        peak = damage.max(axis=1)
        j = peak.argmin()
        if self.closest is None or peak[j] < self.closest["max_violation"]:
            self.closest = {
                "anchor": anchor.tolist(),
                "branch": branch,
                "max_violation": float(peak[j]),
                "wall": float(wall[j]),
                "worst_pair": int(pair[j].argmax()),
                "pair": float(pair[j].max()),
                "motion": (delta[j] @ self.modes[:, :2]).tolist(),
            }

    def diagnostics(self):
        return {
            "reference": self.model.state.radius,
            "worst_rows": dict(self.worst),
            "closest": self.closest,
            "penalties": self.penalties,
        }


class FixedSupport(Displaced):
    """Freeze center 5 after rounding relative to body 1. Retain its angular freedom."""

    lift = LIFT[:, KEEP]

    def fixed(self, anchor):
        base, x, D = super().fixed(anchor[:7])
        offset = anchor[7:9]
        base[5, :2] += offset
        x[15:17] += D[15:17, CENTER5] @ offset
        return base, x, D
