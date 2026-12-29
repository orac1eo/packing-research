# Paired residual displacements and two-fixed supports

Use the locked project environment and [FLINT instructions](../r14b/README.md).
The one-fixed arm has its own [derivation and commands](../r49c/README.md).
The previous round's saved support files are required. For a full replay
use a fresh checkout without these round 49 A, B and D output directories.
The two pilot scripts also accept `--out` for single runs.

```sh
export PYTHONPATH=experiments/r45:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:$PYTHONPATH
export PYTHONPATH=experiments/r46:$PYTHONPATH
export PYTHONPATH=experiments/r47:$PYTHONPATH
export PYTHONPATH=experiments/r48:$PYTHONPATH
export PYTHONPATH=experiments/r49:experiments/r48b:experiments/r46b:$PYTHONPATH
for seed in 4901 4902
do
    .venv/bin/python experiments/r49/pairs49.py "$seed" &
done
for seed in 4911 4912
do
    .venv/bin/python experiments/r49/fixed49.py "$seed" &
done
.venv/bin/python experiments/r49/check49.py
.venv/bin/python experiments/r49/offsets49.py
wait
.venv/bin/python experiments/r49/coverage49.py
.venv/bin/pytest -q tests/test_sections49.py tests/test_support49.py
```

For each pair i and j of the 30 unanchored contact rows, add
0.0325 times the sum of their two unit vectors and subtract 0.065/30
from each movable row. The weighted displacement sums to zero.
Reuse the basis for the 435 centers and check distinct decoded vectors.
The nested configuration retains the inherited R48 method label.
The bundle size, run method, stored pair indices and the code specify
the actual paired experiment. Traversal stops at the wall budget.
The archived complements refer to those particular measured prefixes.
The [report](../round49_report.md) includes the separate offset ablation.
