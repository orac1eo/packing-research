"""Give each tilt its own lattice-phase score after mean curvature correction."""

import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from curved import DATA, tensor
from paired import RUNS, Paired, sha256_file, write_report
from project import unimodular
from volume40 import ROOT, evaluate, rotation31, tangent

HERE = Path("experiments/r41")
OUT = RUNS / "r41c_priorities"
BASE = Path("solutions/round40_official.json")
BEST = 2.9485269315990124
SUPPORT = 2.9485269238856113


def input_bank(k):
    return ROOT / f"volume{k}.npy"


def harmonics(g, branch, rows, inv, h):
    """Mean of the fitted contact loss per unit of available weighted slack."""
    import json

    sample = json.loads(DATA.read_bytes())["charts"][branch]["sample"]
    x, y = np.array([v["t"] for v in sample]).T / 400
    costs = np.array([v["slack"] for v in sample])[:, rows] * g.w[rows]
    q = np.linalg.lstsq(np.column_stack((x * x, 2 * x * y, y * y)), costs, rcond=None)[0]
    np.testing.assert_allclose(
        q[:, :24].T, tensor(branch, 1000)[rows[:24], :3] * g.w[rows[:24], None]
    )
    cov = np.linalg.inv(h) / 62
    mean = np.array([cov[0, 0], 2 * cov[0, 1], cov[1, 1]]) @ q
    return inv[:, :30] @ (mean - mean.mean())


def tilt_inputs(g, k, pool, rows, inv):
    penalties = g.penalties
    try:
        result = []
        for i in (0, 2, 4):
            g.penalties = {sign: options[i : i + 2] for sign, options in penalties.items()}
            result.extend(evaluate(g, k, pool, rows, inv))
        return result
    finally:
        g.penalties = penalties


def variances(basis, rot):
    gram = np.einsum("ijk,ljk->ilj", basis, basis)
    return (rot[:, :, None] * rot[:, None, :]).reshape(-1, 9) @ gram.reshape(9, 31)


def scores(g, k, pool):
    rows, inv, constant, h = tangent(g, k)
    shift = harmonics(g, k, rows, inv, h)
    dual = inv.copy()
    dual[:, 30:] *= np.sqrt(16 / 0.22)
    r = rotation31(0)
    fixed = (r + rotation31(np.pi * 1e6)) / 2
    parts = np.stack((fixed, r - fixed, rotation31(np.pi * 5e5) - fixed))
    merit = np.empty((len(pool), 6))
    volume = np.empty_like(merit)
    order = np.argsort(pool[:, 0], kind="stable")
    for start in range(0, len(pool), 6000):
        ids = order[start : start + 6000]
        a = pool[ids, 0].astype(float)
        data = tilt_inputs(g, k, pool[ids], rows, inv)
        i = 0
        while i < len(ids):
            stop = int(np.searchsorted(a, a[i] + 3200))
            u = unimodular((rotation31((a[i] + a[stop - 1]) / 2).T @ dual).T).T
            z = u @ parts.transpose(0, 2, 1)
            w = z @ inv
            t = a[i:stop] * 1e-6
            rot = np.column_stack((np.ones_like(t), np.cos(t), np.sin(t)))
            delta = rot @ (z @ shift)
            hard = variances(w[:, :, :30], rot)
            soft = variances(w[:, :, 30:], rot)
            selected = ids[i:stop]
            for j, (center, slack) in enumerate(data):
                b = np.maximum(1e-8, slack[i:stop, None])
                phase = (center[i:stop] @ u.T - b * delta) * 2 * np.pi
                var = hard * b * b / (31 * 32) + soft * b / 62
                amp = np.exp(-2 * np.pi**2 * np.maximum(var, 0))
                density = 1 + 2 * amp * np.cos(phase) + 2 * amp**4 * np.cos(2 * phase)
                volume[selected, j] = constant + 30 * np.log(b[:, 0])
                merit[selected, j] = volume[selected, j] + np.log(np.maximum(density, 1e-6)).sum(
                    axis=1
                )
            i = stop
    return volume, merit


def main():
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    files = [
        BASE,
        HERE / "priority41.py",
        Path("experiments/r40/volume40.py"),
        DATA,
        input_bank(0),
        input_bank(1),
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 200,
            "method": "Six separate signed tilt schedules",
            "hypothesis": "Nonleading tilts account for appreciable conditional shell volume.",
            "inputs": {str(p): sha256_file(p) for p in files},
            "target": SUPPORT,
            "cores": 180000,
            "window": 3200,
        },
    )
    report = []
    for k in (1, 0):
        pool = np.load(input_bank(k))
        g = Paired(k)
        volume, merit = scores(g, k, pool)
        rank = np.argsort(-merit.ravel(), kind="stable")
        where = np.argsort(rank).reshape(merit.shape)
        control = 36919 if k else 1774
        path = OUT / f"tasks{k}.npy"
        np.save(path, rank.astype(np.int32))
        record = {
            "branch": k,
            "control_ranks": (where[control - 1] + 1).tolist(),
            "volume": np.exp(volume).sum(axis=0).tolist(),
            "phase_mass": np.exp(merit).sum(axis=0).tolist(),
            "top_100k": np.bincount(rank[:100000] % 6, minlength=6).tolist(),
            "sha256": sha256_file(path),
        }
        report.append(record)
        print(record, time.process_time() - cpu, flush=True)
    write_report(
        OUT / "result.json",
        {
            "records": report,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
