"""Differentiate the translation-inclusive shell volume by the active support triangle."""

import argparse
import json
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from marginal45 import Polygon
from paired import FIXED, RUNS, rotations, write_report
from pilot41 import SUPPORT, Shell, input_bank
from support46 import CONTROL, FIX, FREE, HERE, SCALE, TEMPLATE, declare, topology
from volume40 import curvature

P = 30
OUTPUT = RUNS / "r46b_partition"


def slack(g: Shell, keys: np.ndarray, target: float):
    """Fixed translation bounds and remaining weighted slack at the reference origin."""
    turn = rotations(keys[:, 0].astype(float))
    p = g.original
    ids = [2, 8, 11, 9]
    theta = ((p[:, 2] + keys[:, 0, None] / SCALE + np.pi) % (2 * np.pi) - np.pi) * SCALE
    delta = np.zeros((len(keys), 15, 3))
    delta[:, ids, :2] = keys[:, 1:9].reshape(-1, 4, 2) @ turn.transpose(0, 2, 1)
    delta[:, ids, :2] -= (p[ids, :2] - p[1, :2]) * SCALE
    delta[:, 9, 2] = keys[:, 9] - theta[:, 9]
    delta[:, 8, 2] = np.rint(theta[:, 8]) - theta[:, 8]
    difference = theta[:, 3] - theta[:, 0]
    penalty = np.array([g.penalties[-1], g.penalties[1]])
    angle, price = penalty[(difference > 0).astype(int), keys[:, 10]].T
    delta[:, 3, 2] = angle - difference
    rhs = g.b - delta.reshape(len(keys), 45) @ g.a[:, :45].T
    rhs[:, 0] -= price
    rhs[:, 30:] += (target - g.model.state.radius) * SCALE
    active = np.setdiff1d(np.arange(41), FIXED + g.fixed_pairs)
    return rhs[:, FIXED], rhs[:, active] @ g.w[active]


class Triangles:
    def __init__(self, g: Shell, branch: int):
        self.g = g
        self.w = g.w[30:]
        self.normals = n = g.a[30:, 45:47]
        self.free = self.w[FREE, None] * n[FREE]
        self.polygon = Polygon(n[FIX], self.free)
        self.c = self.polygon.c
        self.rate = self.w[FREE].sum()
        self.rows = np.array(topology(g)["triples"])
        self.pairs = np.array(list(combinations(range(5), 2)))
        self.factor = np.zeros((15, len(self.rows)))
        for col, row in enumerate(self.rows):
            fixed = np.flatnonzero(np.isin(FIX, row))
            free = FREE[np.isin(FREE, row)]
            block = np.column_stack((n[row], np.ones(3)))
            det = abs(np.linalg.det(block)) * np.prod(self.w[free])
            if len(fixed) == 2:
                j = next(i for i, pair in enumerate(self.pairs) if np.array_equal(fixed, pair))
                self.factor[j, col] = det / abs(np.linalg.det(n[FIX[fixed]]))
            else:
                assert len(fixed) == 1
                self.factor[10 + fixed[0], col] = det / np.linalg.norm(n[FIX[fixed[0]]])
        self.inv = np.linalg.inv(n[FIX[self.pairs]])
        self.tangent = np.array([[-q[1], q[0]] for q in n]) * -1
        self.active = np.setdiff1d(np.arange(41), FIXED + g.fixed_pairs)
        w = self.g.w[self.active, None] * self.g.a[self.active, :45]
        from volume40 import EMBED

        soft = np.linalg.cholesky(curvature(g, branch)).T @ g.modes.T / 400
        inv = EMBED @ np.linalg.pinv(np.vstack([w - w.mean(axis=0), soft]) @ EMBED)
        self.transfer = np.einsum("ij,ijk->ik", self.tangent, inv.reshape(15, 3, 32)[TEMPLATE, :2])

    def density(self, h: np.ndarray, b: np.ndarray):
        """Return density by vertex or edge in units of p times the volume constant."""
        v = np.einsum("ijk,bik->bij", self.inv, h[:, self.pairs])
        feasible = ((v @ self.g.N.T) <= h[:, None, :] + 1e-9).all(axis=2)
        s = np.maximum(0, b[:, None] + v @ self.c) ** (P - 1)
        s[~feasible] = 0
        edge = np.zeros((len(h), 5))
        for i, (proj, _, dot, hi, lo, slope, _, _) in enumerate(self.polygon.edge):
            x = h[:, i, None] * proj
            rhs = h - x @ self.g.N.T
            upper = (rhs[:, hi] / dot[hi]).min(axis=1)
            lower = np.full_like(upper, -np.inf)
            if lo.any():
                lower = (rhs[:, lo] / dot[lo]).max(axis=1)
            top = np.maximum(0, b + x @ self.c + slope * upper)
            bottom = np.maximum(0, b + x @ self.c + slope * lower)
            edge[:, i] = np.maximum(0, top ** (P - 1) - bottom ** (P - 1)) / slope
        return np.column_stack((s, edge))

    def volume(self, h: np.ndarray, b: np.ndarray):
        t = self.g.translations(h)[0]
        budget = np.maximum(1e-8, b + t @ self.c)
        a, z, _ = self.polygon.integrate(h - t @ self.g.N.T, budget)
        return (1 + a + z) * budget**P

    def check(self, h: np.ndarray, b: np.ndarray):
        step = 1e-7
        left = self.volume(h - step, b - step * self.rate)
        right = self.volume(h + step, b + step * self.rate)
        pred = self.density(h, b) @ self.factor.sum(axis=1)
        ratio = (right - left) / (2 * step * P * pred)
        return float(abs(ratio - 1).max())


def run(out: Path):
    review = json.loads((CONTROL / "result.json").read_bytes())
    declare(
        out,
        "Support-resolved density of the linearized shell with two soft modes",
        "Two fixed walls account for more than half the integrated radius density.",
        [
            CONTROL / "result.json",
            HERE / "partition46.py",
            HERE.parent / "r45b/marginal45.py",
            input_bank(0),
            input_bank(1),
        ],
        72,
        tilt=0,
        threshold=SUPPORT,
    )
    start, cpu = time.monotonic(), time.process_time()
    records = []
    for k in (0, 1):
        g = Shell(k)
        m = Triangles(g, k)
        first = np.isin(m.rows, FIX).sum(axis=1) == 2
        controls = []
        for ref in review["cases"]:
            if ref["branch"] != k:
                continue
            key = np.array([ref["key"] + [ref["tilt"]]])
            h, b = slack(g, key, ref["score"])
            p = (m.density(h, b) @ m.factor)[0]
            match = int(np.flatnonzero((m.rows == ref["rows"]).all(axis=1))[0])
            controls.append(
                {
                    "path": ref["path"],
                    "active": match,
                    "prob": float(p[match] / p.sum()),
                    "rank": int((p > p[match]).sum()) + 1,
                    "derivative_error": m.check(h, b),
                }
            )
        print(k, "controls", controls, flush=True)
        bank = np.load(input_bank(k))
        bank[:, 10] = 0
        segments = []
        for start_row in range(0, len(bank), 4096):
            if time.process_time() - cpu > 65:
                break
            block = bank[start_row : start_row + 4096]
            h, b = slack(g, block, SUPPORT)
            if not start_row:
                err = m.check(h, b)
            segments.append(m.density(h, b))
        if not segments:
            break
        d = np.vstack(segments)
        volume = d.sum(axis=0) @ m.factor
        volume /= volume.sum()
        share = d @ m.factor[:, first].sum(axis=1) / (d @ m.factor.sum(axis=1))
        record = {
            "branch": k,
            "rows": len(d),
            "controls": controls,
            "finite_difference_error": err,
            "two_fixed_share": float(volume[first].sum()),
            "share_quantiles": np.quantile(share, [0, 0.1, 0.5, 0.9, 1]).tolist(),
            "counts_by_triple": (
                d.astype(bool).astype(np.int32).sum(axis=0) @ (m.factor > 0)
            ).tolist(),
            "density_share": volume.tolist(),
            "triples": m.rows.tolist(),
            "derivatives": m.rate,
            "tangent_mode_norm": np.linalg.norm(m.transfer[:, 30:], axis=1).tolist(),
        }
        print(k, len(d), err, record["two_fixed_share"], record["share_quantiles"], flush=True)
        records.append(record)
    write_report(
        out / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUTPUT)
    run(parser.parse_args().out)
