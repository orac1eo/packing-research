# Rotation windows and complete wall screening

Use the [round 23 exports](../r23/README.md) and the locked
environment from the puzzle directory. The benchmark programs call
the same C++17 compiler and load kernels by source hash. The packed
implementation has a scalar fallback when AVX2 is unavailable.

```sh
export PYTHONPATH="experiments/r26:experiments/r25:$PYTHONPATH"
.venv/bin/python experiments/r27/compare27.py experiments/runs/repeat27a
.venv/bin/python experiments/r27/walls27.py experiments/runs/repeat27b
for seed in 2701 2702 2703 2704
do
    .venv/bin/python experiments/r27/pilot27.py "$seed" --run-id "repeat_$seed"
done
.venv/bin/pytest -q tests/test_round27.py tests/test_walls27.py
```

The first benchmark had the three methods original, window and
separated. The second added packed. Each measurement includes
generating frames, basis reduction, enumeration, the remaining
wall checks and collecting complete outputs. It excludes model
initialization, compilation and disk writes. The measured trial
list is the half-open index interval [1800,2400) of the round 26
schedule for each frame, plus one positive control. The sign
alternates at absolute increments between 300 and 400 microradians.
This interval stresses cache invalidation. Timing on a monotone
scan can differ. The four pilots use a separate randomized order
of contiguous 256-angle blocks.

## Screening

At depth k let e contain the assigned triangular residuals, r the
remaining Euclidean radius, and g one linearized constraint in
residual coordinates. If its remaining slack s is negative and
s² exceeds r² times the squared norm of the free components of g,
Cauchy–Schwarz excludes every extension in the ball. We include
the round 26 numerical allowances. The original joint test
uses the first 40 rows. The reference search then checks the
other 45 at the leaves. The adaptive variant instead tests them
every fourth level and remembers recent conflicts between tests.
The packed variant propagates all 85 slacks at every level and
returns on the first impossible group of four. All versions
recheck the wall inequalities on the reconstructed integer shifts.

An integer unimodular basis change leaves the searched lattice
unchanged. Every rotation still receives a new QR factorization.
The transform is reusable across close angles of the same sign.
Finite precision and early terminations can still affect results.
The benchmark checks multisets of surviving integer grids per trial
and rejects any node or output truncation.
