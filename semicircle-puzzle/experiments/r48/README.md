# Concentrated contact slack

Use the [FLINT package](../r14b/README.md) and the locked environment
from the project root. The [prescribed support study](../r48b/README.md)
is independent. Run the following in a checkout with the arm A, C and D
output directories absent. For individual pilots use `--out` for replay.

```sh
export PYTHONPATH=experiments/r45:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:$PYTHONPATH
export PYTHONPATH=experiments/r46:$PYTHONPATH
export PYTHONPATH=experiments/r47:$PYTHONPATH
export PYTHONPATH=experiments/r48:$PYTHONPATH
.venv/bin/python experiments/r48/check48.py
.venv/bin/python experiments/r48/two48.py
for seed in 4801 4802
do
    .venv/bin/python experiments/r48/caps48.py "$seed" &
done
for seed in 4831 4832
do
    .venv/bin/python experiments/r48/windows48.py "$seed" &
done
wait
.venv/bin/pytest -q tests/test_batch41.py tests/test_support48.py
```

Subtract the five anchored wall rows and six core pair rows. The
30 remaining entries define a vector of weighted slacks. For contact
j use the displacement 0.047 times the difference between its unit
vector and the uniform mean. This preserves the weighted sum. An
increase of one component costs the same amount spread across the
others. The ball moves before the radial projection, with the
original physical inequalities unchanged. A task groups all 30
choices under one basis factorization. Repeated printed vectors are
checked once per task. The replay compares predicted changes of QR
coordinates with measured changes and checks the original constraints
on every historical vector, sorting the permuted wall rows first.

The two-contact test adds two distinct unit directions with coefficient
0.0325 each. For each of the 435 pairs, predict the minimum full radius
required by the [prefix inequalities](../r46/README.md) for the recorded
vector. This is a member test in the residual window only. The direct
search checks all other constraints. Control radii are each archived
pinned score plus 10⁻⁹. Search settings, including starting scores and
priority banks, are saved in each manifest.
