# Replaying the conditioned search

Use the [locked environment and FLINT](../r14b/README.md), the archived
R48 and R49 task lists and their matching visit files. Coordinates
in the native sweep are in millionths. The radius width of 0.000002
grid step is 2 × 10⁻¹² in physical units. The six rows of each hit
differ only in relative tilt. The batches group by the ordered free
wall pair for B and by the single free wall for A and C.

```sh
export PYTHONPATH=experiments/r45:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:$PYTHONPATH
export PYTHONPATH=experiments/r46:$PYTHONPATH
export PYTHONPATH=experiments/r47:$PYTHONPATH
export PYTHONPATH=experiments/r48:$PYTHONPATH
export PYTHONPATH=experiments/r49:experiments/r48b:experiments/r46b:$PYTHONPATH
export PYTHONPATH=experiments/r50:experiments/r49c:$PYTHONPATH
for seed in 5001 5002 5011 5012 5021 5022
do
    .venv/bin/python experiments/r50/runner50.py "$seed" --out "experiments/runs/replay50_$seed" &
done
wait
.venv/bin/python experiments/r50/check50.py --out experiments/runs/replay50_check
.venv/bin/pytest -q tests/test_bands50.py
```

The check references archived output paths. Use the default pilot
paths instead in a checkout without the pilot outputs to check a
fresh run. The six manifests identify the pre-lint script. A change
from a dictionary constructor to literal syntax is the only difference.
Recover and hash the original source without changing the checkout.

```sh
patch -s -o - experiments/r50/runner50.py < experiments/r50/replay.patch | sha256sum
```

The expected digest is
`8abce0e7970453c612507048ffdf29cca02d3976b0a1c7d858eb5230399a5446`.
See the [report](../round50_report.md) for coverage and caveats.
