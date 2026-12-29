"""Release one or several opposed pairs by exchanging their poses with an aligned donor."""

import argparse
import json
import sys
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from r7_strict import constraints
from r45a.align45 import RUNS, apply, manifest, moments, save, wrap
from r45a.exchange45 import EYE, RADIUS, cut_loss, exchange, fingerprint, layout, masks
from r46a.align46 import ALIGN, FILES, HERE, SEEDS, SOURCE, sources

from semipack.fast import soft_relax_c
from semipack.model import pack

BUDGET = 480
MODES = ("single", "collective")
DATA = ALIGN / "alignments.json"
STEPS = 12
MAXITER = 105
SCHEDULE = (6.0, 70.0, 1200.0)


def angles(t: np.ndarray, opposed: np.ndarray) -> np.ndarray:
    """Departure of the relative normals from exact opposition, in radians."""
    i, j = opposed.T
    return wrap(t[j] - t[i] - np.pi)


def windows(a: np.ndarray, b: np.ndarray, opposed: np.ndarray) -> list:
    """Match the seven other labels on both arms, using low combined crossing energy."""
    ordinary = sorted(set(range(15)) - set(opposed.ravel()))
    shared = np.r_[0, masks(ordinary)]
    active = np.flatnonzero(abs(angles(b[:, 2], opposed)) > 0.08)
    bits = (1 << opposed).sum(axis=1)
    data = []
    codes = np.arange(16)[:, None] >> np.arange(4) & 1
    full = (codes @ bits)[:, None] | shared
    loss = cut_loss(a, b, full.ravel()).reshape(full.shape)
    for k in range(2, len(active) + 1):
        for group in combinations(active, k):
            group_code = int(sum(1 << q for q in group))
            for q in group:
                one = 1 << int(q)
                energy = loss[one] + loss[group_code]
                good = np.argsort(energy, kind="stable")
                for rank in (0, 1, 4, 12, 35):
                    idx = good[rank]
                    data.append((int(full[one, idx]), int(full[group_code, idx]), rank))
    return data


def proposal(
    a: np.ndarray, b: np.ndarray, code: int, opposed: np.ndarray, fraction: float
) -> np.ndarray:
    """Use donor normals and interpolate their centroid locations on exchanged pairs."""
    z = exchange(a, b, code)
    selected = opposed[((code >> opposed[:, 0]) & 1).astype(bool)].ravel()
    if fraction != 1:
        shift = (1 - fraction) * (moments(a[selected])[0] - moments(z[selected])[0])
        z[selected, :2] += np.column_stack([shift.real, shift.imag])
    return z


def project(z: np.ndarray, opposed: np.ndarray, shared: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Bias the relative-angle gaps during an initial projection and then release them."""
    x = pack(z[:, :2], wrap(z[:, 2]), RADIUS)
    target = angles(z[:, 2], opposed)
    mat = EYE[30 + opposed[:, 1]] - EYE[30 + opposed[:, 0]]
    for step in range(STEPS):
        gap, jac = constraints(x, 0.0)
        mask = gap < 0
        mask[shared] = True
        a = jac[mask, :-1]
        residual = wrap(angles(x[30:45], opposed) - target)
        strength = 0.4 if step < 7 else 0.06
        damping = 0.03 if step < 7 else 0.006
        h = a.T @ a + strength * (mat.T @ mat) + damping * EYE
        b = -a.T @ gap[mask] - strength * (mat.T @ residual)
        d = np.linalg.solve(h, b)
        x[:-1] += d * min(0.82, 0.35 / max(abs(d).max(), 1e-8))
    return x, angles(x[30:45], opposed)


def tasks(seed: int, fits: list[dict], base: np.ndarray, poses: dict, opposed: np.ndarray):
    rng = np.random.default_rng(seed)
    bands = [[], [], []]
    for idx, p in poses.items():
        rec = fits[idx]
        band = 0 if rec["shared_pairs"] >= 26 else 1 if rec["shared_pairs"] >= 24 else 2
        group = windows(base, p, opposed)
        bands[band].extend((idx, *row) for row in group)
    assert all(bands)
    while True:
        for group in bands:
            rng.shuffle(group)
        for i in range(max(map(len, bands))):
            for j in (0, 1, 2):
                if i < len(bands[j]):
                    idx, one, many, rank = bands[j][i]
                    fraction = float(rng.choice([1, 1, 0.5, 0.0]))
                    yield idx, one, many, rank, fraction


def summary(stats: list) -> dict:
    data = np.array(stats)
    result = {}
    for j, name in enumerate(MODES):
        radius, dist, count = data[:, j].T
        far = dist > 0.08
        result[name] = {
            "median_proxy": float(np.median(radius)),
            "distance_gt_0.08": int(far.sum()),
            "lowest_proxy_distance_gt_0.08": float(radius[far].min()) if far.any() else None,
            "median_pairs_over_0.08_radians": float(np.median(count)),
        }
    result["collective_lower_proxy"] = int((data[:, 1, 0] < data[:, 0, 0]).sum())
    result["collective_more_nonparallel"] = int((data[:, 1, 2] > data[:, 0, 2]).sum())
    return result


def run(seed: int, out: Path, limit: int | None) -> None:
    which = SEEDS.index(seed)
    manifest(
        out,
        "Exchange one or several opposed pairs and constrain relative angles during projection",
        "Collective exchange reaches a third numerical family within 0.0005 of the strict record.",
        seed,
        [
            *FILES,
            DATA,
            HERE / "align46.py",
            HERE / "exchange46.py",
            SOURCE / "exchange45.py",
            Path("experiments/r7_strict.py"),
        ],
        budget_s=BUDGET,
        modes=MODES,
        donors=30 + which,
        minimum_shared_pairs=20,
        min_nonparallel_radians=0.08,
        projection_steps=STEPS,
        maxiter=MAXITER,
        schedule=SCHEDULE,
        limit=limit,
    )
    wall, cpu = time.monotonic(), time.process_time()
    sys.stdout = (out / "stdout.log").open("x", buffering=1)
    sys.stderr = (out / "stderr.log").open("x", buffering=1)
    base, refs, opposed = sources()
    features = np.array([fingerprint(x) for x in [base, *refs.values()]])
    fits = json.loads(DATA.read_text())["fits"]
    poses = {
        j: apply(refs[r["donor"]], r["sign"], r["angle"], r["perm"])
        for j, r in enumerate(fits)
        if r["shared_pairs"] >= 20 and (len(r["donor"]) > 1) == bool(which)
    }
    states, stats = [], []
    with (out / "history.tsv").open("x") as log:
        fields = "trial fit mask rank fraction mode initially_open projected_open proxy nearest distance nfev"
        print(fields.replace(" ", "\t"), file=log)
        for i, task in enumerate(tasks(seed, fits, base, poses, opposed)):
            if i == limit or time.monotonic() - wall >= BUDGET - 7:
                break
            index, one, many, rank, fraction = task
            pair, score = [], []
            for name, code in zip(MODES, (one, many), strict=True):
                z = proposal(base, poses[index], code, opposed, fraction)
                n = int((abs(angles(z[:, 2], opposed)) > 0.08).sum())
                assert n == 1 if name == "single" else n >= 2
                y, gap = project(z, opposed, fits[index]["shared"])
                opened = int((abs(gap) > 0.08).sum())
                x, nf = soft_relax_c(y, SCHEDULE, MAXITER, 0.0)
                distances = abs(features - fingerprint(layout(x))).max(axis=1)
                nearest = ["h", *refs][distances.argmin()]
                d = float(distances.min())
                print(
                    i,
                    index,
                    code,
                    rank,
                    fraction,
                    name,
                    n,
                    opened,
                    x[-1],
                    nearest,
                    d,
                    nf,
                    sep="\t",
                    file=log,
                )
                pair.append(x)
                score.append([x[-1], d, opened])
            states.append(pair)
            stats.append(score)
            if (i + 1) % 128 == 0:
                print(i + 1, time.monotonic() - wall, summary(stats))
                log.flush()
                np.save(out / "states.npy", np.array(states))
    np.save(out / "states.npy", np.array(states))
    result = {
        "pairs": len(states),
        "comparison": summary(stats),
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.monotonic() - wall,
    }
    save(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=SEEDS)
    parser.add_argument("--suffix", default="")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    run(args.seed, RUNS / f"r46a_s{args.seed}{args.suffix}", args.limit)
