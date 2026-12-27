"""Branch on integer coordinates and certify infeasible boxes using nonnegative sums."""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from bounds26 import LEADER, ROOT, F, system
from box import digest
from proof import save, timing
from run34 import SLOPES, extra
from scipy.optimize._highspy._core import _Highs
from scipy.sparse import csr_matrix

HERE = Path("experiments/r41a")
OLD = Path("solutions/round15_official.json")
NEW = Path("solutions/round40_official.json")
CUTS = ROOT / "r26a_0/cuts.json"
SUPPORT = [0, 1, 15, 16]


def model(target: str, verify: bool = False):
    a, b, k = system(0, target, replay=verify)
    u, v = extra(0)
    return np.vstack((a, u)), np.r_[b, v], np.minimum(k, 7)


def begin(folder: Path, budget: int, method: str, hypothesis: str, **fields):
    folder.mkdir()
    sources = [
        OLD,
        NEW,
        CUTS,
        SLOPES,
        Path("experiments/r26/bounds26.py"),
        Path("experiments/r17c/proof.py"),
        Path("experiments/r34/run34.py"),
        *sorted(HERE.glob("*.py")),
    ]
    save(
        folder / "manifest.json",
        {
            "created_utc": now_utc(),
            "method": method,
            "hypothesis": hypothesis,
            "target": LEADER,
            "budget_cpu_s": budget,
            "sources": {str(p): digest(p) for p in sources},
            "threads": 1,
            **fields,
        },
    )


class Relaxation:
    """HiGHS proposes a cut. Only integer arithmetic accepts it."""

    def __init__(self, a, b):
        self.a, self.b = a, b
        self.n = a.shape[1]
        n = self.n
        h = self.h = _Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("presolve", "off")
        h.setOptionValue("threads", 1)
        h.setOptionValue("solver", "simplex")
        h.addVars(n + 1, np.full(n + 1, -100.0), np.full(n + 1, 100.0))
        h.changeColCost(n, 1.0)
        mat = csr_matrix(np.column_stack((a / F, -np.ones(len(b)))))
        h.addRows(
            len(b), np.full(len(b), -np.inf), b / F, mat.nnz, mat.indptr, mat.indices, mat.data
        )
        self.ids = np.arange(n, dtype=np.int32)
        self.nodes = 0
        self.timeout = 0
        self.scale = 10**6
        assert (self.scale + len(b)) * int(np.max(abs(b) + 7 * abs(a).sum(axis=1))) < 2**63

    def optimum(self, lo, hi):
        self.h.changeColsBounds(self.n, self.ids, lo, hi)
        self.h.run()
        sol = self.h.getSolution()
        self.nodes += 1
        x = np.array(sol.col_value)
        if x[-1] > 0:
            w = np.rint(np.maximum(-np.array(sol.row_dual), 0) * self.scale).astype(np.int64)
            if w.sum() <= self.scale + len(self.b):
                d = w @ self.a
                if int(np.minimum(d * lo, d * hi).sum()) > int(w @ self.b):
                    return x, w
        return x, None

    def solve(self, lo, hi, deadline):
        if self.nodes % 128 == 0 and timing() > deadline:
            raise TimeoutError
        x, w = self.optimum(lo, hi)
        if w is not None:
            return None
        frac = abs(x[:-1] - np.rint(x[:-1]))
        if max(frac) < 1e-7:
            v = np.rint(x[:-1]).astype(np.int64)
            if (self.a @ v <= self.b).all():
                return v
            if np.array_equal(lo, hi):
                return None
            j = np.argmax(hi - lo)
            pivot = (hi[j] + lo[j]) // 2
        else:
            j = frac.argmax()
            pivot = int(np.floor(x[j]))
        assert lo[j] <= pivot < hi[j]
        left = hi.copy()
        left[j] = pivot
        v = self.solve(lo, left, deadline)
        if v is not None:
            return v
        right = lo.copy()
        right[j] = pivot + 1
        return self.solve(right, hi, deadline)


def enumerate_joint():
    start, cpu = time.perf_counter(), timing()
    out = ROOT / "r41a_joint"
    begin(
        out,
        70,
        "Conditional support scan with verified dual cuts",
        "Two independent radial triples substantially overcount the possible support combinations.",
        fixed=[5, 6, 7, 33, 34],
        window=7,
    )
    a, b, k = model(LEADER)
    k[[5, 6, 7, 33, 34]] = 0
    ref = np.array([[r[i] for i in ("x", "y", "theta")] for r in json.loads(OLD.read_bytes())])
    xy = np.rint(1e6 * ref[:, :2]).astype(np.int64)
    positions = []
    for body in [0, 5]:
        good = []
        for dx in range(-7, 8):
            for dy in range(-7, 8):
                p = xy[body] + [dx, dy]
                u = p - xy[2]
                v = xy[11] - xy[2]
                uu, vv, uv = int(u @ u), int(v @ v), int(u @ v)
                assert 0 < uv < min(uu, vv)
                d = int(u[0] * v[1] - u[1] * v[0])
                # Rational comparison of squared circumradii. This filters centers only.
                if uu * vv * (uu + vv - 2 * uv) * 10**20 <= 4 * d * d * 19485269238856113**2:
                    good.append((dx, dy))
        positions.append(good)
    engine = Relaxation(a, b)
    result = {
        "individual": list(map(len, positions)),
        "pairs": len(positions[0]) * len(positions[1]),
    }
    ok = []
    failed = 0
    for u in positions[0]:
        for v in positions[1]:
            lo, hi = -k, k.copy()
            lo[SUPPORT] = hi[SUPPORT] = [*u, *v]
            _, proof = engine.optimum(lo, hi)
            if proof is None:
                ok.append([*u, *v])
            else:
                failed += 1
    result.update(rejected=failed, unresolved=len(ok))
    print(result, flush=True)
    save(out / "pairs.json", ok)
    closed, nodes = 0, engine.nodes
    for pair in ok:
        lo, hi = -k, k.copy()
        lo[SUPPORT] = hi[SUPPORT] = pair
        try:
            witness = engine.solve(lo, hi, cpu + 68)
        except TimeoutError:
            break
        if witness is not None:
            result["witness"] = witness.tolist()
            break
        closed += 1
    result.update(
        closed=closed,
        nodes=engine.nodes - nodes,
        cpu_s=timing() - cpu,
        wall_s=time.perf_counter() - start,
    )
    save(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    enumerate_joint()
