"""Center a lattice fit at the best translation of the fixed supports."""

from itertools import combinations

import numpy as np
from directions import Displaced
from project import MOVING, PAIRS

FIXED = np.delete(np.arange(11), MOVING)
ACTIVE = np.r_[PAIRS, 30 + MOVING]
PAIRS_OF_WALLS = np.array(list(combinations(range(5), 2)))


class Corner(Displaced):
    def __init__(self, spread, mean, amplitude, a=0, b=0):
        super().__init__(spread, mean, amplitude, a, b)
        self.N = self.a[30 + FIXED, 45:47]
        self.inverse = np.linalg.inv(self.N[PAIRS_OF_WALLS])
        self.weights = self.w[30 + FIXED]
        self.fit[:41] = 0
        self.fit[ACTIVE] = self.w[ACTIVE, None] * self.a[ACTIVE, :45]

    def translations(self, h):
        """Minimize fixed wall slack, allowing independent centers for each frame."""
        points = np.einsum("ijk,bik->bij", self.inverse, h[:, PAIRS_OF_WALLS])
        left = h[:, None, :] - points @ self.N.T
        price = left @ self.weights
        price[left.min(axis=2) < -1e-8] = np.inf
        idx = np.arange(len(h)), price.argmin(axis=1)
        return points[idx], price[idx]

    def fit_rhs(self, rhs):
        center, _ = self.translations(rhs[:1, 30 + FIXED])
        return self.w * (rhs - center @ self.a[:, 45:47].T) - self.mean
