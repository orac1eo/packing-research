"""Analyze ideal slack budget and free motion of archived incumbents."""

import json
from pathlib import Path

from pose import FREE
from project import MOVING, PAIRS, Profile, np

g = Profile(320, 0.54, 0.007, 825)
pool = np.load("experiments/runs/r15a_bank/pool.npy")
for d in sorted(Path("experiments/runs").glob("r15[bc]*")):
    for item in (d / "grid.jsonl").read_text().splitlines():
        rec = json.loads(item)
        if not rec["valid"]:
            continue
        idx = rec["anchor"]
        anchor = pool[idx]
        y = (
            np.array(
                [list(p.values()) for p in json.loads((d / "incumbents" / rec["file"]).read_text())]
            )
            * 1e6
        )
        base, x, D = g.fixed(anchor)
        y[:, :2] += base[1, :2] - y[1, :2]
        k = np.rint(y - base).ravel()[FREE]
        v = x + D @ k
        rhs = g.b - g.a[:, :45] @ x
        rhs[30:] += (rec["score"] - g.model.state.radius) * 1e6
        B = g.fit @ D
        Q = np.linalg.qr(B)[0]
        delta = (
            g.fit @ v - np.r_[g.eliminate @ (g.w * (rhs + g.a[:, :45] @ x) - g.mean), np.zeros(3)]
        )
        u = g.modes.T @ v
        S = rhs - g.a[:, :45] @ D @ k
        n = g.a[30:, 45:47]
        from itertools import combinations

        feasible = []
        for c in combinations(range(11), 2):
            shift = np.linalg.solve(n[list(c)], S[30:][list(c)])
            if max(n @ shift - S[30:]) < 0.01:
                feasible.append(shift)
        S[30:] -= n @ np.mean(feasible, axis=0)
        print(
            idx,
            round(rec["score"], 12),
            round(anchor[1], 5),
            np.round(u, 3),
            round(np.linalg.norm(Q.T @ delta), 5),
        )
        print("weighted", np.round(g.w * S * 1000, 1))
        print("free", sum((g.w * S)[np.r_[PAIRS, 30 + MOVING]]))
print(
    "angle 3-0",
    np.remainder(g.model.state.placements[3, 2] - g.model.state.placements[0, 2], 2 * np.pi) * 1e6,
)
