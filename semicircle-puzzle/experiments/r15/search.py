"""Compare integer searches at the original and a restored soft-mode reference."""

import argparse
import json
import time
from collections import Counter
from pathlib import Path

from r5_area import THREAD_ENV, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r12_search import INITIAL, dual_bounds, make_model
from r13c_stress import constraints, stresses
from r14a import mode_basis, restore
from run import Geometry, assign, np, reconstruct, sha256_file

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import round_placements, serialize
from semipack.official import score_file

ROOT = Path("experiments/runs")
POOL = ROOT / "r15a_bank/pool.npy"
BASE = Path("solutions/round14_official.json")
SEEDS = (1501, 1502, 1503, 1511, 1512, 1513)
OFFSETS = np.array([(i, j) for i in range(-2, 3) for j in range(-2, 3)])


class Reference(Geometry):
    def __init__(self, shift):
        initial = make_model()
        self.model = initial
        if any(shift):
            self.model, _ = restore(initial, mode_basis(), np.array([*shift, 0, 0]) * 1e-6)
            if self.model is None:
                raise RuntimeError("Newton restoration failed")
        self.a, scale = constraints(self.model, np.zeros(45))
        self.w = stresses(self.a)
        self.b = np.r_[self.model.limit / scale, -self.model.wall_error]
        self.modes = mode_basis()[:-1, [0, 1, 3]]
        self.modes[:, 2] = 1.25 * (np.eye(45)[11] - np.eye(45)[2])
        self.dual = dual_bounds(self.model)
        center = np.linalg.qr(self.w[:, None] * self.a[:, 45:47])[0]
        self.eliminate = np.eye(41) - center @ center.T
        self.original = initial.state.placements

    def fixed(self, anchor):
        # The bank's integer offsets refer to the unperturbed grid.
        p = self.model.state.placements
        t = self.original[1, 2] - anchor[0] * 1e-6
        c, s = np.cos(t), np.sin(t)
        R = np.array([[c, -s], [s, c]])

        def rotated(rows):
            out = np.empty_like(rows)
            out[:, :2] = (rows[:, :2] - rows[1, :2]) @ R * 1e6
            out[:, 2] = ((rows[:, 2] - t + np.pi) % (2 * np.pi) - np.pi) * 1e6
            return out

        raw = rotated(p)
        base = np.rint(raw)
        ref = np.rint(rotated(self.original))
        ids = [2, 8, 11, 9]
        base[ids, :2] = ref[ids, :2] + OFFSETS[anchor[2:6].astype(int)]
        base[9, 2] = ref[9, 2] + anchor[6]
        delta = base - raw
        delta[:, :2] = delta[:, :2] @ R.T
        base[:, :2] += np.rint(p[1, :2] @ R * 1e6)
        turn = np.eye(3)
        turn[:2, :2] = R
        from pose import FREE

        return base, delta.ravel(), np.kron(np.eye(15), turn)[:, FREE]


def corrections(g, anchor, cfg, cutoff):
    spread, mean, radius, limit = cfg["scale"]
    base, U, T, z, e, J = g.system(g.fixed(anchor), cfg["target"], spread, mean)
    hit, n = assign(T, z, e, J, g.dual, radius, cutoff, limit)
    return base, U, hit, n


def search(out, cfg, best):
    start, cpu = time.perf_counter(), time.process_time()
    g = Reference(cfg["shift"])
    pool = np.load(POOL)
    counts = Counter()
    reference = g.model.state.radius
    with (out / "grid.jsonl").open("w") as log:
        for idx in range(cfg["slice"], len(pool), 3):
            if time.perf_counter() - start > 419.5:
                break
            cutoff = (best - reference) * 1e6 - cfg["target"] + 0.0005
            b, U, hits, n = corrections(g, pool[idx], cfg, cutoff)
            counts.update(
                anchors=1, nodes=n, limited=int(n >= cfg["scale"][-1]), predicted=len(hits)
            )
            for h in hits[np.argsort(hits[:, 0])]:
                pred = reference + (cfg["target"] + h[0]) * 1e-6
                if pred > best + 5e-10:
                    break
                trial = reconstruct(b, U, h[1:])
                if np.max(abs(trial[:, 2])) > np.pi:
                    counts["angle_rejected"] += 1
                    continue
                areas = ContactPatches(trial, g.model.pairs, 1e-7).areas(trial)
                if max(areas) > 1e-6:
                    counts["area_rejected"] += 1
                    counts[f"worst_{np.argmax(areas)}"] += 1
                    continue
                if min_enclosing_circle(trial[:, :2], trial[:, 2])[2] >= best - 1e-12:
                    counts["radius_rejected"] += 1
                    continue
                details = {
                    "anchor": idx,
                    "cutoff": cutoff,
                    "q": h[1:].astype(int).tolist(),
                    "predicted": pred,
                    "max_area": float(max(areas)),
                    "largest_move": float(max(abs(U @ h[1:]))),
                }
                best = checkpoint(out, trial, best, counts, log, details)
                print(out.name, idx, best, flush=True)
            if counts["anchors"] % 500 == 1:
                write_report(
                    out / "progress.json",
                    {"best": best, "counts": counts, "wall_s": time.perf_counter() - start},
                )
    return {
        "best_official_radius": best,
        "reference_radius": reference,
        "counts": counts,
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
    }


def replay(out):
    cfg = json.loads((out / "manifest.json").read_text())["config"]
    if sha256_file(POOL) != cfg["pool_sha256"] or sha256_file(INITIAL) != cfg["initial_sha256"]:
        raise ValueError("Input checksum mismatch")
    pool = np.load(POOL)
    g = Reference(cfg["shift"])
    retained = BASE
    records = (out / "grid.jsonl").read_text().splitlines()
    for line in records:
        rec = json.loads(line)
        b, U, hits, _ = corrections(g, pool[rec["anchor"]], cfg, rec["cutoff"])
        if not np.any(np.all(hits[:, 1:] == rec["q"], axis=1)):
            raise ValueError("Integer correction missing")
        poses = reconstruct(b, U, rec["q"])
        rows = [dict(zip(("x", "y", "theta"), map(float, p), strict=True)) for p in poses]
        path = out / "incumbents" / rec["file"]
        if (
            serialize(round_placements(rows)) != path.read_text()
            or sha256_file(path) != rec["sha256"]
        ):
            raise ValueError("Could not reproduce candidate")
        if rec["valid"]:
            retained = path
    if retained.read_bytes() != (out / "candidate.json").read_bytes():
        raise ValueError("Retained file mismatch")
    print(out.name, len(records), "reproduced")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=SEEDS)
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    arm = "b" if args.seed < 1510 else "c"
    out = ROOT / (args.run_id or f"r15{arm}_s{args.seed}")
    if args.replay:
        replay(out)
        return
    cfg = {
        "seed": args.seed,
        "slice": args.seed % 10 - 1,
        "budget_s": 420,
        "threads": THREAD_ENV,
        "pool_sha256": sha256_file(POOL),
        "initial_sha256": sha256_file(INITIAL),
        "shift": [0, 0] if arm == "b" else [550, 250],
        "scale": [185, 0.009, 0.074, 70000],
        "target": 0.371,
    }
    files = [
        Path("experiments") / n
        for n in (
            "r15/search.py",
            "r15/bank.py",
            "r15/profile.cpp",
            "r14b/pose.py",
            "r14b/run.py",
            "r14b/assign.cpp",
            "r14b/solver.py",
            "r13c_stress.py",
            "r13c_stress.json",
            "r14a.py",
            "r12_search.py",
            "r7_contacts.py",
            "r6_area.py",
            "r5_area.py",
        )
    ]
    hypothesis = (
        "Center elimination improves the integer frontier"
        if arm == "b"
        else "Moving the reference along two soft directions reduces nonlinear error"
    )
    begin(
        out, BASE, cfg, "Stratified integer corrections with a profiled center", hypothesis, files
    )
    best = score_file(BASE).score
    report = search(out, cfg, best) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(report, flush=True)


if __name__ == "__main__":
    main()
