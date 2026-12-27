# Round 43 replay

Run from the puzzle root with the locked environment. The
[report](../round43_report.md) defines the two branch labels, units
and limitations. The [proof guide](../r43b/README.md) gives separate
commands to regenerate the reflection certificates.

## Check stored results

The coverage check compares the two visits in arm A, then verifies
the task permutation for each narrow search and the wide subsets.
The reflection verifiers use the archived integer witnesses.

```sh
.venv/bin/semipack validate solutions/round40_official.json
.venv/bin/python experiments/r43/coverage43.py
PYTHONPATH=experiments/r43b:experiments .venv/bin/python experiments/r43b/verify43.py
PYTHONPATH=experiments/r43b:experiments .venv/bin/python experiments/r43b/replay43.py
.venv/bin/pytest -q tests/test_switch43.py tests/test_batch41.py
```

The full check also regenerates the candidate figure.

```sh
.venv/bin/python experiments/verify_final.py
```

## Repeat a pilot

Install the [local geometry package](../r14b/README.md) and use a
C++17 compiler. Use a new output directory for each replay.

```sh
export PYTHONPATH=experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1

.venv/bin/python experiments/r43/pilot43.py 4311 --out experiments/runs/replay43
```

## Rebuild the numerical searches

Use the same exports in a disposable checkout without the r43a, r43c
and r43d output directories. Retain earlier banks, schedules and
rejected files. A new run can have a different visit count because
of wall and CPU deadlines. Check that both scans reached the
exclusive endpoint 3141593 before interpreting coverage.

```sh
.venv/bin/python experiments/r43/bias43.py 4300
for seed in 4301 4302
do
    .venv/bin/python experiments/r43/bias43.py "$seed" &
done
wait
.venv/bin/python experiments/r43/ablate43.py
for k in 0 1
do
    .venv/bin/python experiments/r43/scan43.py "$k"
    .venv/bin/python experiments/r43/filter43.py "$k"
done
.venv/bin/python experiments/r43/contacts43.py
for seed in 4311 4312 4313 4314
do
    .venv/bin/python experiments/r43/pilot43.py "$seed" &
done
wait
```

In the archived run seed 4312 stopped at 117,120 of 121,740 tasks.
Run the following only if 4312 left a nonempty suffix. This uses a
fresh basis and a 44-second deadline. The coverage check above assumes
the archived split between the main run and the suffix.

```sh
.venv/bin/python experiments/r43/suffix43.py
```

The arm A pilots used the round 42 version of the shared driver.
Arm D added an optional schedule and a configurable fixed pad,
preserving the defaults. The initial arm C filter failed on the
historical annotated banks. Reconstruct the two earlier source
versions for hash checks with the following commands.

```sh
git show ba7f2db:semicircle-puzzle/experiments/r41/pilot41.py | sha256sum
patch --quiet -o - experiments/r43/filter43.py experiments/r43/initial.patch | sha256sum
```
