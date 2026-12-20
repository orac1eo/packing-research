# Relative-coordinate exclusion and free support search

For the [report](../round26_report.md), start in the puzzle directory
with the locked project environment and a C++17 compiler. The replay
uses archived proposal files. It rejects an output directory that
already exists. Frame 0 denotes the accepted round 15 file.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=experiments:experiments/r25:experiments/r17c
for f in 0 172 229 345
do
    .venv/bin/python experiments/r26/prepare.py "$f" --out "experiments/runs/repeat26a_$f"
    .venv/bin/python experiments/r26/close.py "$f" --retry --out "experiments/runs/repeat26b_$f"
done
.venv/bin/python experiments/r26/replay26.py experiments/runs/repeat26replay
```

The primary solver uses the round 17 source with larger static
capacities and up to four terms in a row. The second solver consumes
the relative instances with at most three terms, unchanged. The replay
rechecks every certified polygon corner, regenerates the wall cuts,
rebuilds the dual projections, verifies row hashes, and runs the
prefix-mask solver. Numerical LP choices can change the hashes on
another platform. No LP optimality assumption enters the inequalities.

## Projection rule

Write the integer relaxation as A x ≤ b and the symmetric bounds as
|x| ≤ k. Position increments in x are relative to the increment of
center 1. A row with rounded translation residual r receives an
allowance of 7 times its one-norm when center 1 is eliminated.
For a nonnegative integer multiplier vector m, a desired integer row
v and positive integer L, every feasible point satisfies

    v x ≤ floor((mᵀ b + |mᵀ A − L v| k) / L).

This follows by adding inequalities and bounding the residual on the
whole box. We choose m by rounding LP prices at L = 10⁶. We leave
the rotation coefficient of body 1 in v. Body 8's orientation is
absent from all certified rows and was checked through width seven.
The largest pose options count in the primary program is
29² × 15 = 12,615, below its 12,800 bits. A row contains at most four
blocks of three coefficients bounded by 10¹⁴ in absolute value.
The largest coordinate is 14, so even the cap plus five projections
is below 2.2 × 10¹⁶. The programs use signed 64-bit sums.

## Candidate search

Reset the environment to the [round 23 exports](../r23/README.md).
The C++ kernel extends the simultaneous correction test of round 21
to 40 columns with a 64-bit mask. For each orientation, remove the
position and angle of body 1 and hold two relative angle changes fixed.
The 40 remaining variables include all 14 relative centers. Enumerate
a reduced integer basis with 30 pair constraints and ten wall triples,
then test all triples. Skip anchors crossing the angle endpoint guard.
A finite residual ball and local linear model limit coverage.

```sh
export PYTHONPATH="experiments/r25:$PYTHONPATH"
.venv/bin/python experiments/r26/free26.py 2601 --control --run-id repeat26control
for seed in 2601 2602 2603
do
    .venv/bin/python experiments/r26/free26.py "$seed" --run-id "repeat_$seed"
done
for f in 172 229 345
do
    .venv/bin/python experiments/r26/review26.py "$f" "experiments/runs/repeat26review_$f"
done
.venv/bin/python experiments/verify_final.py
```

The archived positive control used radii 0.065, 0.079 and 0.092.
The final script uses 0.082, 0.100 and 0.116 for the pilots. Timed
search counts depend on the host.

## Archive notes

Local absolute source paths in manifests were made relative to the
puzzle root before publication. The ledger uses the sanitized manifest
digests for diagnostic rows and the original configuration digests
for pilots. The script hashes record execution versions. Later edits
normalized path recording, formatted the proposal driver and separated
the retry in the primary search. The versioned cut files and the
reconstructed integer system hashes identify the replay inputs.
