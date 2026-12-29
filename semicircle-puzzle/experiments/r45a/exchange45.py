"""Paired subset swaps with temporary shared-contact equations or free inequalities."""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from r7_strict import constraints
from r45a.align45 import HERE, INPUTS, OUT, RUNS, apply, manifest, moments, references, save, wrap
from scipy.spatial.distance import pdist

from semipack.fast import pair_clearance_c, soft_relax_c
from semipack.model import pack, unpack

SEEDS = (4501, 4502)
ALIGN = OUT / "alignments.json"
PILOTS = [RUNS / f"r45a_s{s}" for s in SEEDS]
WALL = 300
STEPS = 12
SCHEDULE = (8.0, 85.0, 1150.0)
MAXITER = 112
RADIUS = 2.948680774624
MODES = ("free", "fixed")
EYE = np.eye(45)


def layout(x: np.ndarray) -> np.ndarray:
    p, t, _ = unpack(x)
    return np.column_stack([p, wrap(t)])


def fingerprint(z: np.ndarray) -> np.ndarray:
    g, _ = moments(z)
    return np.r_[np.sort(pdist(z[:, :2])), np.sort(pdist(np.column_stack((g.real, g.imag))))]


def project(x: np.ndarray, shared: list[int], fixed: bool) -> tuple[np.ndarray, float]:
    """Damped Gauss-Newton at prescribed radius, common contacts active on both sides if fixed."""
    y = x.copy()
    for k in range(STEPS):
        gap, jac = constraints(y, 0.0)
        active = gap < 0
        if fixed:
            active[shared] = True
        # The final column is the radius, held constant during this preliminary projection.
        a = jac[active, :-1]
        reg = 0.006 if k >= 5 else 0.05
        delta = np.linalg.solve(a.T @ a + reg * EYE, -a.T @ gap[active])
        y[:-1] += delta * min(0.82, 0.32 / max(abs(delta).max(), 1e-9))
    residual = np.sqrt(np.mean(constraints(y, 0.0)[0][shared] ** 2))
    return y, float(residual)


def masks(changed: list[int]) -> np.ndarray:
    """Nonempty subsets of changed bodies, coded in the 15-bit label space."""
    ids = np.arange(1, 1 << len(changed), dtype=np.int32)
    return ((ids[:, None] >> np.arange(len(changed))) & 1) @ (1 << np.array(changed))


def cut_loss(a: np.ndarray, b: np.ndarray, codes: np.ndarray) -> np.ndarray:
    """Squared crossing penalties for a donor subset in otherwise unchanged parents."""
    z = np.vstack((b, a))
    gaps = np.zeros((30, 30))
    gaps[np.triu_indices(30, 1)] = pair_clearance_c(z[:, :2], z[:, 2])[0]
    cost = np.minimum(gaps[:15, 15:], 0.0) ** 2
    selection = ((codes[:, None] >> np.arange(15)) & 1).astype(float)
    return ((selection @ cost) * (1.0 - selection)).sum(axis=1)


def high_quality(index: int, row: dict, a: np.ndarray, b: np.ndarray) -> list[tuple]:
    """Sample the least conflicting masks for each nontrivial subset size, both directions."""
    codes = masks(row["changed"])
    sizes = np.array([int(i).bit_count() for i in codes])
    result = []
    for sign in (False, True):
        candidates = codes if not sign else codes ^ 32767
        loss = cut_loss(a, b, candidates)
        for k in range(2, len(row["changed"])):
            ids = np.flatnonzero((sizes == k) & (candidates < 32767))
            if len(ids):
                chosen = ids[np.argsort(loss[ids])[:4]]
                result.extend((index, int(candidates[j]), "ranked") for j in chosen)
    return result


def tasks(target: str, fits: list[dict], poses: dict, seed: int):
    """Interleave exhaustive strongest maps and lower-overlap cuts on other assignments."""
    rng = np.random.default_rng(seed)
    primary, ranked = [], []
    chosen = set()
    for index, rec in enumerate(fits):
        if rec["target"] != target:
            continue
        if rec["donor"] not in chosen or rec["shared_pairs"] == 28:
            chosen.add(rec["donor"])
            primary.extend((index, int(k), "direct") for k in masks(rec["changed"]))
        if rec["shared_pairs"] >= 24:
            ranked.extend(high_quality(index, rec, *poses[index]))
    rng.shuffle(primary)
    rng.shuffle(ranked)
    seen = set()
    for i in range(max(len(primary), len(ranked))):
        for group in (primary, ranked):
            if i < len(group) and group[i][:2] not in seen:
                seen.add(group[i][:2])
                yield group[i]
        if i % 2 == 0:
            j = int(rng.integers(len(ranked)))
            yield (*ranked[j][:2], "spin")
    # If the primary list is exhausted, extend the perturbations to other partial assignments.
    choices = list(poses.keys())
    while True:
        j = int(rng.choice(choices))
        select = rng.choice(fits[j]["changed"], size=3, replace=False)
        yield (j, int(sum(1 << select)), "spin")


def exchange(a: np.ndarray, b: np.ndarray, mask: int) -> np.ndarray:
    choose_b = (mask >> np.arange(15)) & 1
    return np.where(choose_b[:, None], b, a)


def spin(z: np.ndarray, changed: list[int], seed: int, trial: int) -> np.ndarray:
    """Turn one to three bodies about their individual area centroids."""
    rng = np.random.default_rng([seed, trial])
    k = int(rng.integers(1, 4))
    ids = rng.choice(changed, k, replace=False)
    q = z.copy()
    before = moments(q[ids])[0]
    q[ids, 2] += rng.uniform(-np.pi, np.pi, k)
    shift = before - moments(q[ids])[0]
    q[ids, :2] += np.column_stack([shift.real, shift.imag])
    return q


def summary(data: list) -> dict:
    a = np.array(data)
    result = {}
    for j, mode in enumerate(MODES):
        r, d, err = a[:, j].T
        result[mode] = {
            "median_shared_rms": float(np.median(err)),
            "median_proxy": float(np.median(r)),
            "distance_gt_0.1": int((d > 0.1).sum()),
            "lowest_proxy_distance_gt_0.1": float(r[d > 0.1].min()) if (d > 0.1).any() else None,
        }
    result["fixed_smaller_shared_rms"] = int((a[:, 1, 2] < a[:, 0, 2]).sum())
    result["fixed_smaller_proxy"] = int((a[:, 1, 0] < a[:, 0, 0]).sum())
    return result


def run(seed: int, out: Path, limit: int | None) -> None:
    target = "ab"[SEEDS.index(seed)]
    manifest(
        out,
        "Subset exchange, damped projection with shared equations or free inequalities, free L-BFGS",
        "Temporarily enforcing contacts shared by both parents gives an additional graph below the round 44 radius.",
        seed,
        [HERE / "exchange45.py", *INPUTS, ALIGN, Path("experiments/r7_strict.py")],
        budget_s=WALL,
        anchor=target,
        schedule=SCHEDULE,
        steps=STEPS,
        fixed_container=RADIUS,
        maxiter=MAXITER,
        limit=limit,
        treatments=MODES,
    )
    wall, cpu = time.monotonic(), time.process_time()
    sys.stdout = (out / "stdout.log").open("x", buffering=1)
    sys.stderr = (out / "stderr.log").open("x", buffering=1)
    refs = references()
    features = np.array([fingerprint(z) for z in refs.values()])
    fits = json.loads(ALIGN.read_text())["fits"]
    poses = {
        j: (refs[target], apply(refs[r["donor"]], r["sign"], r["angle"], r["perm"]))
        for j, r in enumerate(fits)
        if r["target"] == target
    }
    states, stats = [], []
    with (out / "history.tsv").open("x") as log:
        print(
            "trial fit mask kind mode shared_rms proxy nearest distance nfev".replace(" ", "\t"),
            file=log,
        )
        for i, (j, code, kind) in enumerate(tasks(target, fits, poses, seed)):
            if i == limit or time.monotonic() - wall >= WALL - 6:
                break
            z = exchange(*poses[j], code)
            if kind == "spin":
                z = spin(z, fits[j]["changed"], seed, i)
            x = pack(z[:, :2], wrap(z[:, 2]), RADIUS)
            pair, stat = [], []
            for mode in MODES:
                y, err = project(x, fits[j]["shared"], mode == "fixed")
                relaxed, nfev = soft_relax_c(y, SCHEDULE, MAXITER, 0.0)
                distances = abs(features - fingerprint(layout(relaxed))).max(axis=1)
                nearest = list(refs)[distances.argmin()]
                proxy, d = float(relaxed[-1]), float(distances.min())
                print(i, j, code, kind, mode, err, proxy, nearest, d, nfev, sep="\t", file=log)
                pair.append(relaxed)
                stat.append([proxy, d, err])
            states.append(pair)
            stats.append(stat)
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
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=SEEDS)
    ap.add_argument("--suffix", default="")
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    run(args.seed, RUNS / f"r45a_s{args.seed}{args.suffix}", args.limit)
