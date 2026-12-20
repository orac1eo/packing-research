# Checking the translated boxes

Use the archived [slope certificates](../r34a/README.md) and
[round 26 cuts](../r26/README.md) with a C++17 compiler. Use fresh
output directories. Time-limited replays can cover different prefixes.

```sh
export PYTHONPATH=experiments/r34:experiments/r26:experiments/r25:experiments/r17c:experiments
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r34/run34.py 0 experiments/runs/repeat34control --control
for frame in 345 0 172 229
do
    .venv/bin/python experiments/r34/run34.py "$frame" "experiments/runs/repeat34_$frame"
done
.venv/bin/python experiments/r34/control.py experiments/runs/repeat34prefix
.venv/bin/python experiments/r34/replay.py experiments/runs/repeat34sparse
.venv/bin/pytest -q tests/test_box34.py tests/test_tilt34.py
.venv/bin/python experiments/verify_final.py
```

## Search invariants

For every inequality, subtract the minimum projection of each domain
from its right side. A negative remainder excludes the node. Otherwise
one body may exceed its own minimum by at most that remainder. No row
contains a body twice. In particular its minimum cannot be deleted by
processing the same row. A nonempty domain remains nonempty during
this step. The separate axis-range filter explicitly checks for empty
domains. Given a spread limit S, the maximum of the lower endpoints
minus S and the minimum of the upper endpoints plus S bound every
surviving coordinate. At singleton domains this tests the exact span.

The primary implementation caches the extreme positions in sorted
lists and splits the selected domain into two disjoint halves.
Only rows with a changed body need revisiting. The second implementation
stores active poses as prefixes, tests one child per pose and restores
prefix lengths after rollback. The prefix-mask comparison uses the
round 17 source with mask capacity raised to 1,331 and the maximum
coordinate to five. All methods consume the same integer row format.

Coefficients and right sides have magnitude below 10¹⁵. At most twelve
products with coordinates of magnitude at most eight enter a row.
Even adding one more three-component projection to the slack stays
below 1.21 × 10¹⁷, inside signed 64-bit range. The largest pose count
is 3,375 for relative seven and 2,601 for absolute four. Body 8's
angle was removed by the round 26 certificates and occurs in none of
the new inequalities. The controls are tests of necessary conditions.
