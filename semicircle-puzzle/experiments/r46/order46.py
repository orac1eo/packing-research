"""Explore the same conditional integer lattice from its shortest dual directions."""

from pathlib import Path

import numpy as np
from pilot41 import Shell
from project import unimodular

HERE = Path("experiments/r46")


def reverse_dual(basis: np.ndarray) -> np.ndarray:
    """Return an integer basis change whose QR tail starts at the short dual vectors."""
    _, r = np.linalg.qr(basis, mode="reduced")
    dual = np.linalg.inv(r.T)
    u = unimodular(dual)
    inverse = np.rint(np.linalg.inv(u))
    if not np.array_equal(u @ inverse, np.eye(len(u))):
        raise ArithmeticError("Nonintegral inverse of reduction matrix")
    return inverse.T[:, ::-1].copy()


class Dual(Shell):
    reduce_basis = staticmethod(reverse_dual)
