"""Square lattice rotations with signed microradian angle residuals."""

import numpy as np
from conflicts import BASE, FRAMES, ROOT, read, source
from slack import FILES

from semipack.io import sha256_file


def inputs():
    paths = [BASE, *FILES[1:], *sorted(ROOT.glob("r28*_s*/rejected.json")), *map(source, FRAMES)]
    return list({sha256_file(p): p for p in reversed(paths)}.values())[::-1]


def turn(p: np.ndarray, quarter: int) -> np.ndarray:
    """Rotate integer centers exactly, retaining continuous angles in [-pi,pi)."""
    if quarter not in range(4):
        raise ValueError("Expected a quarter-turn count from zero to three")
    c, s = ((1, 0), (0, 1), (-1, 0), (0, -1))[quarter]
    q = p.copy()
    q[:, :2] = p[:, :2] @ np.array([[c, s], [-s, c]])
    q[:, 2] = (p[:, 2] + quarter * np.pi / 2 + np.pi) % (2 * np.pi) - np.pi
    return q


def centered(path, quarter):
    p = turn(read(path), quarter)
    # A common integer translation puts the wall projections near the origin.
    from semipack.geometry import min_enclosing_circle

    x, y, _ = min_enclosing_circle(p[:, :2], p[:, 2])
    p[:, :2] -= np.round([x, y], 6)
    return np.rint(p * 1e6).astype(np.int64)
