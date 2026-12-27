"""Record where each gate first cuts a known path through the released tree."""

import json
import time
from pathlib import Path
from unittest.mock import patch

import numpy as np
import release39 as engine
from _ledger import now_utc
from control import INPUTS, rel
from grid36 import BEST, LEADER
from paired import RUNS, A, B, sha256_file, write_report

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle

OUT = RUNS / "r40a_trace"
SOURCE = Path("experiments/r40a/trace40.py")
RADIUS = 0.082
LIMIT = 130000


def capture(g, angle, target):
    """Obtain the exact kernel inputs and outputs from a fresh R39 search."""
    with patch.object(engine, "enumerate_tree", wraps=engine.enumerate_tree) as solve:
        results = list(g.explore(angle, target, RADIUS, LIMIT, 2, 1100))
    return [(call.args, grid) for call, grid in zip(solve.call_args_list, results, strict=True)]


def rows(g, index: int) -> list[int]:
    if index < 30:
        return g.model.edges[index].tolist()
    return g.model.wall_ids[g.dual[index - 30] > 1e-12].tolist()


def trace(args, z, omit=()):
    """Replay one integer path, retaining the first cut and full-position deficits."""
    r, goal, grad, room, motion, quad, _, radius, trust = args
    delta = r @ z - goal
    slack = room.copy()
    slack[:30] += quad[:, 4]
    slack[list(omit)] = np.inf
    remaining = radius**2
    modes = motion[-1].copy()
    first = None
    for k in reversed(range(len(delta))):
        remaining -= delta[k] ** 2
        slack -= delta[k] * grad[:, k]
        modes += delta[k] * motion[k]
        if first is not None:
            continue
        reason, row = None, None
        var = np.sum(grad[:, :k] ** 2, axis=1)
        failed = np.flatnonzero((slack < 0) & (slack**2 > remaining * var))
        if remaining < 0:
            reason = "residual"
        elif len(failed):
            reason = "pair" if failed[0] < 30 else "wall"
            row = int(failed[0])
        else:
            negative = np.flatnonzero(slack[:40] < 0)
            if len(negative) > 1:
                w = -slack[negative] / np.maximum(1e-16, var[negative])
                norm = np.linalg.norm(w @ grad[negative, :k])
                if (w @ slack[negative]) ** 2 > remaining * norm**2 * (1 + 1e-11) + 1e-26:
                    reason = "joint"
            reach = np.sqrt(remaining) * np.linalg.norm(motion[:k], 2) if k else 0
            if not reason and np.linalg.norm(modes) > reach + trust / engine.SCALE:
                reason = "trust"
            if not reason and k <= 8:
                for j, (a, b, c, h, pad) in enumerate(quad):
                    hz = np.array([[a, b], [b, c]]) @ modes
                    deficit = hz @ modes + pad - slack[j] - h * reach**2
                    if deficit > np.sqrt(remaining * var[j]) + 2 * reach * np.linalg.norm(hz):
                        reason, row = "curvature", j
                        break
        if reason:
            first = {"remaining_variables": k, "reason": reason, "row": row}
    x, y = modes
    slack[:30] -= quad[:, 4] + quad[:, :3] @ [x * x, 2 * x * y, y * y]
    return first, slack, float(np.linalg.norm(delta))


def encode(g, angle, tilt, p):
    """Invert the integer lift on a given tilt, modulo common translation and angle 8."""
    base, _, _ = g.raw_frame(angle)
    base[3, 2] += g.angles(base, 2)[tilt][0]
    offset = rel(p) - rel(base * 1e-6)
    adjustment = int(offset[8, 2] - offset[9, 2])
    offset[8, 2] = offset[9, 2]
    lift = engine.MOVE @ g.transform
    z = np.rint(np.linalg.lstsq(lift, offset.ravel(), rcond=None)[0])
    if not np.array_equal(lift @ z, offset.ravel()):
        return None
    return z, adjustment


def analyze(g, angle, tilt, p, args, reference):
    z, offset8 = encode(g, angle, tilt, p)
    first, slack, residual = trace(args, z)
    if first and first["row"] is not None:
        first["bodies"] = rows(g, first["row"])
    violated = np.flatnonzero(slack < 0)
    wall = np.arange(30, 85)
    worst = int(wall[np.argmin(slack[wall])])
    detail = []
    for j in sorted({worst, *violated.tolist()}):
        bodies = rows(g, j)
        item = {"row": j, "bodies": bodies, "slack": slack[j]}
        if j >= 30:
            item["direct_radius"] = min_enclosing_circle(p[bodies, :2], p[bodies, 2])[2]
        detail.append(item)
    return {
        "tilt": tilt,
        "matches_control": bool(np.array_equal(rel(reference), rel(p))),
        "angle8_adjustment": offset8,
        "first": first,
        "without_worst": trace(args, z, [worst])[0],
        "without_walls": trace(args, z, wall)[0],
        "without_pairs": trace(args, z, np.arange(30))[0],
        "without_violated": trace(args, z, violated)[0],
        "residual": residual,
        "walls_and_violations": detail,
        "max_area": max(ContactPatches(p, g.model.pairs, 1e-5).areas(p)),
        "direct_radius": min_enclosing_circle(p[:, :2], p[:, 2])[2],
    }


def main():
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    files = [
        SOURCE,
        engine.DRIVER,
        engine.CPP,
        A,
        B,
        RUNS / "r37a_corrected/result.json",
        *[case[2] for case in INPUTS],
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 120,
            "method": "Inverse integer path replay with contact ablations",
            "hypothesis": "A wall triple cuts the accepted path at the leading radius before any pair does.",
            "targets": [BEST - 1e-10, LEADER + 3e-10, LEADER],
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    trials = []
    for branch, _, path, score in INPUTS:
        g = engine.Released(branch, 310, 0.76, 880)
        p = np.array([[r[j] for j in ("x", "y", "theta")] for r in json.loads(path.read_bytes())])
        angle = int(np.rint(p[1, 2] * 1e6))
        relaxed = capture(g, angle, score + 1e-9)
        for target in (score + 1e-9, BEST - 1e-10, LEADER + 3e-10, LEADER):
            tightened = capture(g, angle, target)
            for (args, (tilt, n, _, _, survivors)), (_, (_, _, _, _, poses)) in zip(
                tightened, relaxed, strict=True
            ):
                controls = [pose for pose in poses if not np.all(rel(pose) == rel(p))]
                if encode(g, angle, tilt, p) is not None:
                    controls = [
                        q
                        for q in controls
                        if not np.array_equal(
                            encode(g, angle, tilt, q)[0], encode(g, angle, tilt, p)[0]
                        )
                    ]
                    controls.append(p)
                assert len(controls) == len(poses)
                for q in controls:
                    record = analyze(g, angle, tilt, q, args, p)
                    found = any(
                        np.array_equal(encode(g, angle, tilt, s)[0], encode(g, angle, tilt, q)[0])
                        for s in survivors
                    )
                    assert found == (record["first"] is None) and n < LIMIT
                    record.update(branch=branch, target=target)
                    trials.append(record)
                    if record["matches_control"]:
                        print(
                            branch,
                            target,
                            record["first"],
                            record["walls_and_violations"],
                            record["without_walls"],
                            flush=True,
                        )
    write_report(
        OUT / "result.json",
        {
            "records": trials,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
