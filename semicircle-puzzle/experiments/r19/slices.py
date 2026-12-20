"""Condition the integer fit on the difference between two nearly parallel flats."""

from pose import FREE
from project import PAIRS, Profile, explore, np, unimodular

# Signed offsets from +/-3141593, then excess over the tangent in microunits.
TILTS = {
    -1: ((1, 0.00488085), (0, 0.05433641), (2, 0.12145406)),
    1: ((0, 0.02007259), (1, 0.05608801), (-1, 0.06952815)),
}
ZERO = int(np.flatnonzero(FREE == 2)[0])
THREE = int(np.flatnonzero(FREE == 11)[0])
LIFT = np.delete(np.eye(32), THREE, axis=1)
LIFT[THREE, ZERO] = 1


def tilt_changes(base, count):
    diff = base[3, 2] - base[0, 2]
    sign = 1 if diff > 0 else -1
    if abs(abs(diff) - 3141593) > 5:
        raise ValueError("Expected an opposed pair")
    return [(sign * 3141593 + k - diff, cost) for k, cost in TILTS[sign][:count]]


class Slices(Profile):
    def __init__(self, spread, mean, amplitude):
        super().__init__(spread, 1, mean, amplitude)
        self.fit = self.fit[:-1]
        self.fit_scale = self.reg[:2, None] * self.modes[:, :2].T

    angles = staticmethod(tilt_changes)
    branch = staticmethod(explore)
    lift = LIFT
    observe = None

    def fit_rhs(self, rhs):
        return (self.w * rhs - self.mean) @ self.eliminate.T

    def select(self, slack, tolerance):
        good = (slack[:, :30] >= -tolerance).all(axis=1)
        good &= (slack[:, 30:] @ self.dual.T).min(axis=1) >= -0.0007
        return good

    def candidates(self, anchor, target, radius, limit, count, reuse=350):
        base, x, D = self.fixed(anchor)
        mat = D @ self.lift
        dim = mat.shape[1]
        B = self.fit @ mat
        if self.last is None or abs(anchor[0] - self.last[0]) > reuse:
            self.transform = unimodular(B)
            self.last = anchor
        U = self.transform
        Q, R = np.linalg.qr(B @ U)
        # Extra unit pivots force unused coordinates to zero at radius below one.
        if radius >= 1:
            raise ValueError("Radius must stay below one with padded pivots")
        T = np.eye(32)
        T[:dim, :dim] = R
        J = np.zeros((41, 32))
        J[:, :dim] = Q[:41] / self.w[:, None]
        wall = self.dual @ J[30:]
        norm = np.maximum(1e-12, np.linalg.norm(wall, axis=1))
        step, price = np.array(self.angles(base, count)).T
        X = x + step[:, None] * D[:, THREE]
        rhs = self.b - X @ self.a[:, :45].T
        rhs[:, 30:] += target
        rhs[:, 0] -= price
        y = np.hstack([self.fit_rhs(rhs), -X @ self.fit_scale.T])
        centers = np.zeros((count, 32))
        centers[:, :dim] = y @ Q
        bias = rhs - centers @ J.T
        walls = bias[:, 30:] @ self.dual.T
        score = walls[0] / norm
        keep = [v[score[v].argmin()] for v in self.single]
        keep.extend(self.multi[np.argsort(score[self.multi])[: 8 - len(keep)]])
        G = np.vstack([J[PAIRS], wall[keep]])
        room = np.hstack([bias[:, PAIRS] + self.pad[PAIRS], walls[:, keep]])
        room[:, 0] += 0.004
        for i, z in enumerate(centers):
            hits, n = self.branch(T, z, G, room[i], radius, limit)
            if not len(hits):
                yield i, n, 0, []
                continue
            k = hits[:, :dim] @ U.T
            delta = X[i] + k @ mat.T
            a, b = (delta @ self.modes[:, :2]).T
            correction = np.column_stack([a * a, 2 * a * b, b * b]) @ self.coef
            slack = rhs[i] - k @ (self.a[:, :45] @ mat).T - correction
            tol = np.minimum(
                self.pad, 0.002 + 0.09 * np.max(abs(correction[:, :30]), axis=1)[:, None]
            )
            tol[:, 0] = 0.007
            if self.observe is not None:
                self.observe(anchor, i, slack, delta)
            good = self.select(slack, tol)
            trials = np.tile(base, (int(good.sum()), 1, 1))
            trials.reshape(len(trials), 45)[:, FREE] += k[good] @ self.lift.T
            trials[:, 3, 2] += step[i]
            yield i, n, len(hits), trials * 1e-6
