"""Small polygon patches for local overlap models, independent of the judge."""

from __future__ import annotations

import numpy as np
import shapely

from .geometry import PairTable, pair_clearance

# The first and last arc vertices are connected by the diameter.
_ANGLES = np.linspace(-np.pi / 2, np.pi / 2, 4096)
_ARC = np.column_stack((np.cos(_ANGLES), np.sin(_ANGLES)))


def _rotate(points: np.ndarray, angles: np.ndarray) -> np.ndarray:
    c, s = np.cos(angles), np.sin(angles)
    return np.column_stack(
        (points[:, 0] * c - points[:, 1] * s, points[:, 0] * s + points[:, 1] * c)
    )


class ContactPatches:
    """Reduce each polygon to vertices in or next to its contact strip.

    Each point in the intersection projects at least as far as the opposite
    body's minimum support along the chosen axis. Retain both vertices of
    every edge meeting that half-plane. The retained convex hull therefore
    contains the entire intersection and is contained in the original
    polygon. Padding covers motions of both bodies in a local stencil.
    """

    def __init__(self, rows: np.ndarray, pairs: PairTable, padding: float):
        p, theta = rows[:, :2], rows[:, 2]
        g = pair_clearance(p, theta, pairs, grad=True)
        ids = np.r_[pairs.i, pairs.j]
        axes = np.column_stack((g.ux, g.uy))
        axes = _rotate(np.vstack((axes, -axes)), -theta[ids])
        projection = axes @ _ARC.T
        support = np.where(axes[:, 0] >= 0, 1.0, np.abs(axes[:, 1]))
        keep = projection >= (support + np.tile(g.sd, 2) - padding)[:, None]
        # Tiny or empty caps still need three vertices for GEOS. Keep both
        # diameter endpoints and a midpoint, then add the adjacent vertices.
        keep[:, [0, len(_ARC) // 2, -1]] = True
        keep |= np.roll(keep, 1, axis=1) | np.roll(keep, -1, axis=1)
        self.groups, indices = np.nonzero(keep)
        self.ids = ids[self.groups]
        self.points = _ARC[indices]
        self.count = pairs.count

    def areas(self, rows: np.ndarray) -> np.ndarray:
        coords = _rotate(self.points, rows[self.ids, 2]) + rows[self.ids, :2]
        polygons = shapely.polygons(shapely.linearrings(coords, indices=self.groups))
        return shapely.area(shapely.intersection(polygons[: self.count], polygons[self.count :]))

    def jacobian(self, rows: np.ndarray, pairs: PairTable, step: float) -> np.ndarray:
        """Differentiate all pairs at once by moving one side of each pair."""
        idx = np.arange(self.count)
        gradient = np.zeros((self.count, len(rows), 3))
        # For rigid motions, the second body's derivatives follow from
        # translation and rotation invariance. Use duplicate poses for the
        # moving and fixed sides when a body occurs in several contacts.
        fixed = _rotate(self.points, rows[self.ids, 2]) + rows[self.ids, :2]
        cut = int(np.searchsorted(self.groups, self.count))
        right = shapely.polygons(
            shapely.linearrings(fixed[cut:], indices=self.groups[cut:] - self.count)
        )
        left_ids = self.ids[:cut]

        def shifted(delta: np.ndarray) -> np.ndarray:
            moved = _rotate(self.points[:cut], rows[left_ids, 2] + delta[2])
            moved += rows[left_ids, :2] + delta[:2]
            left = shapely.polygons(shapely.linearrings(moved, indices=self.groups[:cut]))
            return shapely.area(shapely.intersection(left, right))

        for axis, delta in enumerate(np.eye(3) * step):
            gradient[idx, pairs.i, axis] = (shifted(delta) - shifted(-delta)) / (2 * step)
        a = gradient[idx, pairs.i]
        gradient[idx, pairs.j] = -a
        dx, dy = (rows[pairs.j, :2] - rows[pairs.i, :2]).T
        gradient[idx, pairs.j, 2] += dx * a[:, 1] - dy * a[:, 0]
        return gradient
