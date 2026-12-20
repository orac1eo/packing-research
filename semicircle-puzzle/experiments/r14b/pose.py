"""Integer contact corrections in the frame of body 1, measured in microunits."""

from r12_search import dual_bounds
from r13c_stress import constraints, make_model, stresses
from r14a import mode_basis
from r14c import priorities

# isort: split
import numpy as np
from flint import fmpz_mat

FREE = np.array([i for i in range(45) if i // 3 not in (1, 2, 8, 9, 11) or i in (8, 35)])
OFFSETS = np.array([(i, j) for i in range(-2, 3) for j in range(-2, 3)])


class Geometry:
    def __init__(self):
        self.model = make_model()
        self.a, scale = constraints(self.model, np.zeros(45))
        self.w = stresses(self.a)
        self.b = np.r_[self.model.limit / scale, -self.model.wall_error]
        self.modes = mode_basis()[:-1, [0, 1, 3]]
        self.modes[:, 2] = np.eye(45)[11] - np.eye(45)[2]
        self.dual = dual_bounds(self.model)
        center = np.linalg.qr(self.w[:, None] * self.a[:, 45:47])[0]
        self.eliminate = np.eye(41) - center @ center.T

    def frame(self, anchor, radius):
        """Recover a low-cost core assignment from a ranked angular frame."""
        angle, _, dx, dy = anchor
        p = self.model.state.placements
        t = p[1, 2] - angle * 1e-6
        c, s = np.cos(t), np.sin(t)
        R = np.array([[c, -s], [s, c]])
        raw = np.empty_like(p)
        raw[:, :2] = (p[:, :2] - p[1, :2]) @ R * 1e6
        raw[:, 2] = ((p[:, 2] - t + np.pi) % (2 * np.pi) - np.pi) * 1e6
        base = np.rint(raw)
        if np.max(abs(base[:, 2])) > 3141350:
            return None
        error = base - raw
        core = priorities(self.model, radius)
        ids = [2, 8, 11, 9]
        pos = (error[ids, None, :2] + OFFSETS) @ R.T
        tilts = error[9, 2] + np.arange(-2, 3)

        def charge(k, p, dt=0):
            x, y, z, b, w = core[k]
            gap = b - p[..., 0] * x - p[..., 1] * y - dt * z
            return np.where(gap < -0.00005, 100, w * gap * (1 + gap))

        q = pos[3]
        key = []
        value = np.zeros(len(q))
        for i, k in [(0, 10), (2, 9)]:
            cost = charge(i + 2, pos[i] + [dx, dy])
            if i == 2:
                cost += charge(6, pos[i])
            cost = cost + charge(k, pos[i] - q[:, None, :])
            value += cost.min(axis=1)
            key.append(cost.argmin(axis=1))
        h = charge(3, pos[1] + [dx, dy]) + charge(5, pos[1])
        extra = h + charge(8, pos[1] - q[:, None, None, :], tilts[:, None])
        total = value[:, None] + charge(7, q[:, None, :], tilts) + extra.min(axis=2)
        j, k = np.unravel_index(total.argmin(), total.shape)
        if total[j, k] > 1:
            return None
        base[ids, :2] += OFFSETS[[key[0][j], extra[j, k].argmin(), key[1][j], j]]
        base[9, 2] += k - 2
        delta = base - raw
        base[:, :2] += np.rint(p[1, :2] @ R * 1e6)
        delta[:, :2] = delta[:, :2] @ R.T
        turn = np.eye(3)
        turn[:2, :2] = R
        return base, delta.ravel(), np.kron(np.eye(15), turn)[:, FREE]

    def system(self, frame, target, spread, mean):
        base, x, D = frame
        rhs = self.b - self.a[:, :45] @ x
        rhs[30:] += target
        # Eliminate continuous center motion orthogonally before fitting integer poses.
        skew = self.eliminate * self.w
        reg = 0.010 / np.array([spread, spread * 0.65, 0.35])
        B = np.vstack([skew @ self.a[:, :45] @ D, reg[:, None] * (self.modes.T @ D)])
        y = np.r_[
            self.eliminate @ (self.w * rhs - mean),
            reg * (np.array([170.0, 70.0, 0.0]) - self.modes.T @ x),
        ]
        _, matrix = fmpz_mat(np.rint(1e10 * B.T).astype(np.int64).tolist()).lll(transform=True)
        U = np.array(matrix.tolist(), dtype=np.float64).T
        Q, T = np.linalg.qr(B @ U)
        z = Q.T @ y
        # First 30 rows are true linearized contact slacks. Center translation
        # drops out of every convex combination of balancing wall normals.
        free = self.w * rhs - (skew @ self.a[:, :45] @ D @ U) @ np.linalg.solve(T, z)
        J = Q[:41] / self.w[:, None]
        return base, U, T, z, free / self.w, J
