# Reproducing the shell ranking and exact radius comparison

Run from the puzzle directory. The equality proof only needs Python.
It checks both grids, including all 15 containment inequalities, with
rational arithmetic. This read-only replay works in the archived tree.

```sh
python3 -I -c 'import runpy; m=runpy.run_path("experiments/r40/equality40.py"); a,b=map(m["certify"],m["FILES"]); assert a["rho_squared"]==b["rho_squared"]; print(a,b)'
.venv/bin/semipack validate solutions/round40_official.json
.venv/bin/semipack preflight --online solutions/round40_official.json
.venv/bin/python experiments/verify_final.py
```

For solver replay use the locked environment and the
[geometry package](../r14b/README.md). See the
[independent trace](../r40a/README.md) for arm A. For a single pilot,
use the archived schedules and pass `--out` with a new path.
For full regeneration use a disposable checkout with the r40b, r40c
and r40d output directories moved aside. The scripts for the final
checks read the saved r40c grid log and the retained solutions.
Keep those inputs when replaying the diagnostics alone.

```sh
export PYTHONPATH=experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r40/volume40.py
for seed in 4001 4002 4003 4004 4005 4006
do
    .venv/bin/python experiments/r40/pilot40.py "$seed" &
done
wait
for seed in 4011 4012 4013 4014
do
    .venv/bin/python experiments/r40/wide40.py "$seed" &
done
wait
.venv/bin/python experiments/r40/recover40.py
.venv/bin/python experiments/r40/confirm40.py
python3 -I experiments/r40/equality40.py
```

The worker deadlines affect prefix lengths. To reproduce the specific
new grid with a fresh basis, use the following command with the same
exports and the archived ranking.

```sh
.venv/bin/python - <<'PY'
import json
import numpy as np
from control import rel
from pilot40 import BEST, ROOT, Shell
from pathlib import Path
from semipack.io import write_candidate
row = np.load(ROOT/"periodic1.npy")[4814, :10]
g = Shell(1, 390, 1150)
g.pad[:] = .0028
g.pad[g.fixed_pairs] = .00035
reference = json.loads(Path("solutions/round40_official.json").read_bytes())
target = rel(np.array([[r[k] for k in ("x", "y", "theta")] for r in reference]))
for _, _, _, trials in g.candidates(row, BEST-1e-10, .069, 100000, 2, 0):
    for pose in trials:
        if np.array_equal(rel(pose), target):
            rows = [dict(zip(("x", "y", "theta"), p, strict=True)) for p in pose]
            print(write_candidate(Path(".cache/reproduced40.json"), rows))
PY
.venv/bin/semipack validate .cache/reproduced40.json
```

The four schedule arrays contain the first 180,000 rows sorted by
descending estimated weight, separately for each model and ranking.
Each row contains the [ten integer core fields](../r39c/README.md),
the estimated better tilt (zero or one) and a flag for membership in
the round 37 shortlist. The pilots try both selected tilts. C uses
14,000-row blocks and D uses 1,500. The angular order within each
block allows reuse of lattice bases. The initial dimension error in
B was corrected before obtaining any scores. Recover its launch hash
with the command below.

```sh
patch --silent -o - experiments/r40/volume40.py < experiments/runs/r40b_volume/launch.patch | sha256sum
```
