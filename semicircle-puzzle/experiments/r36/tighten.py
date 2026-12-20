"""Tighten strict witnesses with small linear programs, then verify their decimals."""

import json
import time
from decimal import ROUND_CEILING, Decimal
from pathlib import Path

import numpy as np
from _ledger import now_utc
from r5_area import write_report
from r8_joint import walls
from r12_certificate import propose, verify
from r12_strict import CLEARANCE, MICRO, PAIRS, centered, contacts, strict_slopes
from scipy.optimize import linprog
from switch import OUT, SOURCE

from semipack.geometry import pair_clearance
from semipack.io import sha256_file

DEST = OUT.parent / "r36a_strict"


def tighten(p):
    p[:, :2] *= 1 - 2.49e-9
    state = centered(p)
    trust = 0.06
    history = []
    for _ in range(70):
        z = state.placements
        pairs, left, right, limit = strict_slopes(z, contacts(z, 1e-4))
        rows = np.zeros((pairs.count, 48))
        for k, (i, j) in enumerate(zip(*pairs, strict=True)):
            rows[k, 3 * i : 3 * i + 3] = left[k]
            rows[k, 3 * j : 3 * j + 3] = right[k]
        rho, wall = walls(state)
        bounds = [(-trust, trust)] * 45 + [(0, 0), (0, 0), (None, None)]
        bounds[11] = (0, 0)
        step = linprog(
            np.eye(48)[-1],
            A_ub=np.vstack((rows, wall)),
            b_ub=np.r_[limit + (CLEARANCE - 2e-12) / MICRO, (state.radius - rho) / MICRO],
            bounds=bounds,
            options={"primal_feasibility_tolerance": 1e-9},
        )
        if not step.success:
            break
        trial = centered(z + MICRO * step.x[:45].reshape(15, 3))
        p = trial.placements
        gap = min(pair_clearance(p[:, :2], p[:, 2], PAIRS))
        history.append([trial.radius, gap, trust])
        if gap > 1e-12 and trial.radius < state.radius:
            state = trial
        else:
            trust *= 0.5
        if trust < 1e-6:
            break
    return state, history


def main():
    start, cpu = time.perf_counter(), time.process_time()
    DEST.mkdir()
    sources = [SOURCE, OUT / "continuous.json"]
    write_report(
        DEST / "manifest.json",
        {
            "hypothesis": "Both strict branches can be contracted.",
            "budget_cpu_s": 30,
            "method": "Contact LP and rational axes",
            "started": now_utc(),
            "inputs": {str(p): sha256_file(p) for p in [*sources, Path(__file__)]},
        },
    )
    result = {}
    for key, path in zip("ab", sources, strict=True):
        z = np.array([[r[k] for k in ("x", "y", "theta")] for r in json.loads(path.read_bytes())])
        state, history = tighten(z)
        rows = [dict(zip(("x", "y", "theta"), r, strict=True)) for r in state.placements]
        raw = (json.dumps(rows, indent=2) + "\n").encode()
        radius = str(
            Decimal(state.radius + 1e-13).quantize(Decimal("1e-12"), rounding=ROUND_CEILING)
        )
        proof = propose(raw, radius, ["0", "0"])
        proof["gap_units_1e-15"] = verify(raw, proof)
        (DEST / f"{key}.json").write_bytes(raw)
        write_report(DEST / f"certificate_{key}.json", proof)
        write_report(DEST / f"steps_{key}.json", history)
        result[key] = {k: v for k, v in proof.items() if k != "axes"}
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - start)
    write_report(DEST / "result.json", result)
    print(result)


if __name__ == "__main__":
    main()
