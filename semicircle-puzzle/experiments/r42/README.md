# Replaying the rejected grids and conditional covariance experiment

Use a locked environment at the puzzle root. The earlier
[geometry package](../r14b/README.md) is required for shell search.
The [local proof guide](../r42b/README.md) describes the independent
integer solvers. See [the report](../round42_report.md) for budgets.
Commit 216f16e preserves the experiment scripts as executed. Subsequent
formatting changed dictionary literals in expand42.py and recover42.py.

## Read-only verification

The following commands verify the accepted file and recompute the
fixed-center conflicts. The argument to the last program selects
verification of the archived integer tables. Trigonometric inward
rounding follows the [round 17 construction](../r17c/README.md).

```sh
.venv/bin/semipack validate solutions/round40_official.json
.venv/bin/pytest -q tests/test_batch41.py tests/test_repair42.py
PYTHONPATH=experiments/r17c:experiments .venv/bin/python experiments/r42/certify42.py --check
```

The original 66 rejected files, their hashes and the pinned pair errors
are in [the replay index](../runs/r42a_recover/leaves.json).
The pinned CLI should reject the following example.

```sh
.venv/bin/semipack validate experiments/runs/r42a_recover/trial_000.json
```

## Solver replay

These exports also allow a single pilot against the archived schedules
with a unique output name.

```sh
export PYTHONPATH=experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r42/metric42.py 4211 --out experiments/runs/replay42d
```

For a fresh regeneration use a disposable checkout without r42a,
r42c and r42d outputs. Keep the round 41 artifacts. The search
deadlines make prefix lengths machine-dependent. To reproduce just
the proofs and comparisons, keep the archived recovery inputs,
especially trial_000.json and trial_054.json.

```sh
for seed in 4211 4212 4213 4214
do
    .venv/bin/python experiments/r42/metric42.py "$seed" &
done
.venv/bin/python experiments/r42/recover42.py
.venv/bin/python experiments/r42/angles42.py
PYTHONPATH=experiments/r17c:experiments .venv/bin/python experiments/r42/certify42.py
.venv/bin/python experiments/r42/expand42.py
.venv/bin/python experiments/r42/compare42.py
wait
```

The crossover reconstructs the final reduced basis before resuming
the original prefix. It tests both metrics on the same ordered tasks.
The two radii are dimensionless norms of weighted residuals. The
position and angle steps are millionths of length and microradians.
