"""Complete both shell charts with all 28 relative center components free."""

import ctypes
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from curved import CPP, SCALE, Curved
from paired import CORE, FIXED, rotations, sha256_file
from pose import FREE
from project import unimodular
from slices import LIFT

N = 40
SHELL = 31
CORE_COLS = [3 * i + d for i in CORE for d in (0, 1)] + [29]
MOVE = np.column_stack((np.eye(45)[:, FREE] @ LIFT, np.eye(45)[:, CORE_COLS]))
MOVE[26] = MOVE[29]
CAPACITY = 512
PREFIXES = 256
DRIVER = Path("experiments/r39/release39.py")


@lru_cache
def native():
    """Specialize the archived kernel without modifying its launch files."""
    code = CPP.read_text()
    edits = [
        ("Dim=31,", "Dim=40,"),
        ("int count=0, nodes=0;", "int count=0, nodes=0, prefixes=0; double *prefix;"),
        (
            "++nodes;",
            """++nodes;
        if(k==30) {
            if(prefixes<256) std::copy_n(values+31,9,prefix+9*prefixes);
            ++prefixes;
        }""",
        ),
        ("int* visits) {", "int* visits, double* prefix) {"),
        ("auto &root=tree.state[Dim];", "tree.prefix=prefix; auto &root=tree.state[Dim];"),
        ("*visits=tree.nodes;", "visits[0]=tree.nodes; visits[1]=tree.prefixes;"),
    ]
    for old, new in edits:
        if code.count(old) != 1:
            raise ValueError("Round 38 kernel changed")
        code = code.replace(old, new)
    dst = Path(".cache/semipack") / f"joint_{sha256_file(CPP)[:12]}_{sha256_file(DRIVER)[:12]}.so"
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.exists():
        with tempfile.NamedTemporaryFile(dir=dst.parent, delete=False) as f:
            tmp = Path(f.name)
        subprocess.run(
            [
                "c++",
                "-O3",
                "-march=native",
                "-std=c++17",
                "-shared",
                "-fPIC",
                "-x",
                "c++",
                "-",
                "-o",
                tmp,
            ],
            input=code,
            text=True,
            check=True,
        )
        tmp.replace(dst)
    f = ctypes.CDLL(str(dst.resolve())).curved
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    f.argtypes = [a] * 6 + [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        a,
        ctypes.POINTER(ctypes.c_int),
        a,
    ]
    f.restype = ctypes.c_int
    return f


def enumerate_tree(r, z, G, room, motion, quad, limit, radius, trust):
    arrays = (r, z, G.T, room, motion, quad)
    shapes = ((N, N), (N,), (N, 85), (85,), (N + 1, 2), (30, 5))
    if any(a.shape != s or not np.isfinite(a).all() for a, s in zip(arrays, shapes, strict=True)):
        raise ValueError("Invalid joint projection")
    hits = np.empty((CAPACITY, N))
    prefixes = np.empty((PREFIXES, 9))
    counts = (ctypes.c_int * 2)()
    n = native()(
        *[np.ascontiguousarray(x, dtype=float) for x in arrays],
        limit,
        CAPACITY,
        radius,
        trust / SCALE,
        hits,
        counts,
        prefixes,
    )
    return hits[:n], counts[0], counts[1], prefixes[: counts[1]]


def block_change(matrix):
    """Use integer changes of basis within blocks, keeping the core last."""
    shell = matrix[:, :SHELL]
    basis = np.linalg.qr(shell)[0]
    core = matrix[:, SHELL:]
    change = np.zeros((N, N))
    change[:SHELL, :SHELL] = unimodular(shell)
    change[SHELL:, SHELL:] = unimodular(core - basis @ (basis.T @ core))
    return change


class Released(Curved):
    def __init__(self, branch: int, spread: float, core_weight: float, trust: float = 900):
        super().__init__(branch, spread, trust)
        weight = self.w.copy()
        weight[self.fixed_pairs + FIXED] *= core_weight
        normals = self.a[:, 45:47] * weight[:, None]
        q = np.linalg.qr(normals)[0]
        projection = np.eye(41) - q @ q.T
        self.weighted = projection * weight
        self.fit = np.vstack((self.weighted @ self.a[:, :45], self.fit_scale))
        self.offset = projection @ (self.mean * weight / self.w)
        self.last_angle = None
        self.pad[0] += 0.004

    def raw_frame(self, angle: int):
        """The signed orientation alone determines this origin, never archived centers."""
        p = self.original
        rotation = rotations(angle)[0]
        raw = np.empty_like(p)
        raw[:, :2] = (p[:, :2] - p[1, :2]) @ rotation * 1e6
        raw[:, 2] = ((p[:, 2] + angle * 1e-6 + np.pi) % (2 * np.pi) - np.pi) * 1e6
        base = np.rint(raw)
        # Use the nearest integer difference to the second flat contact.
        base[8, 2] = base[9, 2] + np.rint(raw[8, 2] - raw[9, 2])
        turn = np.eye(3)
        turn[:2, :2] = rotation
        delta = ((base - raw) @ turn.T).ravel()
        mat = (turn @ MOVE.reshape(15, 3, N)).reshape(45, N)
        base[:, :2] += np.rint(p[1, :2] @ rotation * 1e6)
        return base, delta, mat

    def explore(self, angle, target, radius, limit, count, reuse):
        base, x, mat = self.raw_frame(angle)
        b = self.fit @ mat
        if self.last_angle is None or abs(self.last_angle - angle) > reuse:
            self.transform = block_change(b)
            self.last_angle = angle
        u = self.transform
        q, r = np.linalg.qr(b @ u)
        shift = mat @ u
        jac = np.linalg.solve(r.T, (self.a[:, :45] @ shift).T).T
        grad = np.vstack([jac[:30], self.dual @ jac[30:]])
        modes = self.modes.T / SCALE
        derivative = np.linalg.solve(r.T, (modes @ shift).T)
        core_change = u[SHELL:, SHELL:]
        core_base = base.ravel()[CORE_COLS].copy()
        core_base[:8] -= np.tile(base[1, :2], 4)
        for tilt, (step, cost) in enumerate(self.angles(base, count)):
            origin = x.copy()
            origin[11] += step
            rhs = self.b - self.a[:, :45] @ origin
            rhs[0] -= cost
            rhs[30:] += (target - self.model.state.radius) * 1e6
            y = np.r_[self.weighted @ rhs - self.offset, -self.fit_scale @ origin]
            goal = y @ q
            residual = rhs - jac @ goal
            room = np.r_[residual[:30] + self.pad, self.dual @ residual[30:] + 0.00065]
            motion = np.vstack((derivative, modes @ origin + goal @ derivative))
            hits, n, total, prefix = enumerate_tree(
                r, goal, grad, room, motion, self.quad, limit, radius, self.trust
            )
            cores = np.rint(core_base + prefix @ core_change.T).astype(np.int64)
            poses = (base.ravel() + hits @ u.T @ MOVE.T).reshape(-1, 15, 3)
            poses[:, 3, 2] += step
            yield tilt, n, total, cores, poses / 1e6
