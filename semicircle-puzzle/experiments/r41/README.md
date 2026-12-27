# Reproducing the batched search

Start at the puzzle root with the locked environment and the
[geometry dependency](../r14b/README.md). See the [proof instructions](../r41a/README.md)
for the standalone local certificate and [report](../round41_report.md)
for outcomes. Commit 8219af8 preserves the exact research sources.
The following commands use archived schedules and new output paths.

```sh
export PYTHONPATH=experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r41/pilot41.py 4101 --out experiments/runs/replay41c
.venv/bin/python experiments/r41/windows41.py 4113 --out experiments/runs/replay41d
.venv/bin/pytest -q tests/test_batch41.py
.venv/bin/semipack validate experiments/runs/r41d_s4113/rejected.json
```

The last command should reject the grid. A worker ranks tasks with
index 6 times the row number plus the zero-based tilt. The branch
identifier selects the volume bank. Within each priority block we sort
by angle, row and tilt before splitting into workers. The archived
`visited.npy` files give exact prefixes. Machine speed affects lengths.

For full regeneration, use a disposable checkout without the r41b, r41c
and r41d outputs. Keep the earlier banks, including the round 37 fit
and round 40 volume lists. With the exports above, run the following.

```sh
.venv/bin/python experiments/r41/profile41.py
.venv/bin/python experiments/r41/bench41.py
.venv/bin/python experiments/r41/priority41.py
for seed in 4101 4102 4103 4104 4105 4106
do
    .venv/bin/python experiments/r41/pilot41.py "$seed" &
done
wait
for seed in 4111 4112 4113 4114
do
    .venv/bin/python experiments/r41/windows41.py "$seed" &
done
wait
export PYTHONPATH=experiments/r41a:experiments/r34a:experiments/r34:experiments/r31b:experiments/r29:experiments/r26:experiments/r25:experiments/r17c:experiments
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r41/tight41.py
```

The last search timed out in the recorded experiment. Only the
completed trees under r41a_proof certify exclusions.
