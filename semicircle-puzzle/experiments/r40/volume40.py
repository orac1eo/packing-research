"""Estimate fixed-translation shell volumes and phase modulation on the integer grid."""

import json
import math
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from curved import DATA, SCALE
from extend import ALTERNATE
from paired import (
    BANK,
    CORE,
    FIXED,
    INITIAL,
    LEADER,
    OLD,
    RUNS,
    SOURCE,
    A,
    B,
    Paired,
    canonical,
    printed,
    read_state,
    rotations,
    sha256_file,
    write_report,
)
from pose import FREE
from project import unimodular
from slices import LIFT

ROOT = RUNS / "r40b_corrected"
HISTORY = RUNS / "r30c_history/result.json"
EMBED = np.eye(45)[:, FREE] @ LIFT
EPS = 1e-6


def curvature(g, branch):
    sample = json.loads(DATA.read_bytes())["charts"][branch]["sample"]
    x, y = np.array([v["t"] for v in sample]).T / SCALE
    cost = np.array([v["slack"] for v in sample]) @ g.w
    a, b, c = np.linalg.lstsq(np.column_stack([x * x, 2 * x * y, y * y]), cost, rcond=None)[0]
    return np.array([[a, b], [b, c]])


def tangent(g, branch):
    rows = np.setdiff1d(np.arange(41), g.fixed_pairs + FIXED)
    matrix = g.w[rows, None] * g.a[rows, :45]
    matrix -= matrix.mean(axis=0)
    energy = curvature(g, branch)
    soft = np.linalg.cholesky(energy).T @ g.modes.T / SCALE
    mapping = np.vstack([matrix, soft]) @ EMBED
    inv = np.linalg.pinv(mapping)
    log_jac = np.log(np.linalg.svd(mapping, compute_uv=False)).sum()
    log_factor = math.log(np.pi * np.sqrt(30)) - math.lgamma(31) - log_jac
    return rows, inv, log_factor, energy


def rotation31(angle):
    rot = np.eye(3)
    rot[:2, :2] = rotations(angle)[0]
    return (
        EMBED.T
        @ (rot @ EMBED.reshape(15, 3, 31)).reshape(45, 31)
        / np.sum(EMBED**2, axis=0)[:, None]
    )


def evaluate(g, branch, pool, rows, inv):
    angle = pool[:, 0].astype(float)
    turn = rotations(angle)
    p = g.original
    raw = (p[:, :2] - p[1, :2]) * 1e6
    theta = ((p[:, 2] + angle[:, None] * EPS + np.pi) % (2 * np.pi) - np.pi) * 1e6
    disp = np.zeros((len(pool), 15, 3))
    disp[:, CORE, :2] = pool[:, 1:9].reshape(-1, 4, 2) @ turn.transpose(0, 2, 1) - raw[CORE]
    disp[:, 9, 2] = pool[:, 9] - theta[:, 9]
    disp[:, 8, 2] = np.rint(theta[:, 8]) - theta[:, 8]
    delta = theta[:, 3] - theta[:, 0]
    options = np.where(
        (delta > 0)[:, None, None], np.array(g.penalties[1][:2]), np.array(g.penalties[-1][:2])
    )
    values = []
    for opt in options.transpose(1, 0, 2):
        disp[:, 3, 2] = opt[:, 0] - delta
        x = disp.reshape(-1, 45)
        rhs = g.b - x @ g.a[:, :45].T
        rhs[:, 0] -= opt[:, 1]
        rhs[:, 30:] += (LEADER - g.model.state.radius) * 1e6
        shifts, _ = g.translations(rhs[:, FIXED])
        slack = (rhs - shifts @ g.a[:, 45:47].T) * g.w
        budget = slack[:, rows].sum(axis=1)
        budget[rhs[:, g.fixed_pairs].min(axis=1) < -0.00035] = -1
        centered = slack[:, rows] - slack[:, rows].mean(axis=1, keepdims=True)
        e = np.linalg.cholesky(curvature(g, branch))
        displacement = np.hstack([centered, -(x @ g.modes) @ e / SCALE]) @ inv.T
        pose = disp + (displacement @ EMBED.T).reshape(-1, 15, 3)
        pose[:, :, :2] = (pose[:, :, :2] + raw) @ turn
        pose[:, :, 2] += theta
        center = pose.reshape(-1, 45)[:, FREE][:, FREE != 11]
        values.append((center, budget))
    return values


def score(g, branch, pool):
    rows, inv, constant, h = tangent(g, branch)
    order = np.argsort(pool[:, 0], kind="stable")
    angles = pool[order, 0]
    logvol = np.full((len(pool), 2), -np.inf)
    correction = np.zeros_like(logvol)
    dual = inv.copy()
    dual[:, 30:] *= np.sqrt(16 / 0.22)
    for start in range(0, len(pool), 6000):
        ids = order[start : start + 6000]
        data = evaluate(g, branch, pool[ids], rows, inv)
        for j, (_, s) in enumerate(data):
            logvol[ids, j] = constant + 30 * np.log(np.maximum(1e-8, s))
        # Reuse the dual basis in short angle windows. Rotate each dual
        # vector back separately to avoid aliasing in the soft directions.
        a = angles[start : start + len(ids)]
        i = 0
        while i < len(ids):
            stop = int(np.searchsorted(a, a[i] + 2700))
            R = rotation31((int(a[i]) + int(a[stop - 1])) / 2)
            u = unimodular((R.T @ dual).T).T
            # Split the rotation into its constant angular block and two
            # linear coordinate blocks. Evaluate exact variances in batches.
            basis = np.stack([rotation31(t) for t in (0, np.pi * 5e5, np.pi * 1e6)])
            r0 = (basis[0] + basis[2]) / 2
            w = np.stack([u @ r0.T @ inv, u @ (basis[0] - r0).T @ inv, u @ (basis[1] - r0).T @ inv])
            theta = a[i:stop] * EPS
            rot = np.column_stack([np.ones_like(theta), np.cos(theta), np.sin(theta)])

            def quadratic(arr, rot=rot):
                gram = np.einsum("ijk,ljk->ilj", arr, arr)
                return (rot[:, :, None] * rot[:, None, :]).reshape(-1, 9) @ gram.reshape(9, 31)

            hard = quadratic(w[:, :, :30])
            soft = quadratic(w[:, :, 30:])
            for j, (center, s) in enumerate(data):
                b = np.maximum(0.01, s[i:stop, None])
                var = hard * b * b / (31 * 32) + soft * b / 62
                amp = np.exp(-2 * np.pi**2 * np.maximum(0, var))
                phi = 2 * np.pi * (center[i:stop] @ u.T)
                density = 1 + 2 * amp * np.cos(phi) + 2 * amp**4 * np.cos(2 * phi)
                correction[ids[i:stop], j] = np.log(np.maximum(1e-6, density)).sum(axis=1)
            i = stop
    return logvol, correction, constant, h


def main():
    ROOT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    files = [
        OLD,
        BANK,
        ALTERNATE,
        INITIAL,
        SOURCE,
        A,
        B,
        DATA,
        HISTORY,
        Path(__file__).relative_to(Path.cwd()),
    ]
    write_report(
        ROOT / "manifest.json",
        {
            "started": now_utc(),
            "method": "Slack simplex volume and integer phases",
            "hypothesis": "Periodic phase corrections improve the rank of the known solutions.",
            "budget_cpu_s": 240,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    models = [Paired(k) for k in range(2)]
    original = canonical(read_state(INITIAL), False).placements
    historical = printed(original, np.vstack([np.load(OLD), np.load(ALTERNATE)]))
    other = printed(models[0].original, np.load(BANK))
    source = np.load(SOURCE)
    pool, back = np.unique(np.vstack([historical, other, source]), axis=0, return_inverse=True)
    back = back.ravel()
    old = np.zeros(len(pool), bool)
    old[back[-len(source) :]] = True
    ids = np.array([back[r["bank"]] for r in json.loads(HISTORY.read_bytes())["cases"]])
    records = []
    for k, g in enumerate(models):
        lv, bonus, constant, h = score(g, k, pool)
        result = {"branch": k, "log_factor": constant, "curvature": h.tolist(), "schedules": []}
        for name, v in [("volume", lv), ("periodic", lv + bonus)]:
            mass = np.logaddexp(v[:, 0], v[:, 1])
            rank = np.argsort(-mass, kind="stable")
            positions = np.argsort(rank)
            seq = np.column_stack([pool[rank], np.argmax(v[rank], axis=1), old[rank]]).astype(
                np.int32
            )
            path = ROOT / f"{name}{k}.npy"
            np.save(path, seq[:180000])
            result["schedules"].append(
                {
                    "name": name,
                    "ranks": (positions[ids] + 1).tolist(),
                    "alt_rank": int(positions[back[-len(source) + 2044]] + 1),
                    "outside_100k": int(sum(~old[rank[:100000]])),
                    "mass": float(np.exp(mass).sum()),
                    "outside_mass": float(np.exp(mass[~old]).sum()),
                    "sha256": sha256_file(path),
                }
            )
        records.append(result)
        print(result, time.process_time() - cpu, flush=True)
    write_report(
        ROOT / "result.json",
        {
            "records": records,
            "size": len(pool),
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    main()
