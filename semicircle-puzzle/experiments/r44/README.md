# Radial cuts and floating wall directions

Run from the puzzle directory after installing the locked environment
and the [geometry dependencies](../r14b/README.md). See the
[report](../round44_report.md) for the comparison, including the
failed pilots and the limits of these numerical searches. The
[independent starts](../r44b/README.md) and [dictionary](../r44c/README.md)
have separate replay commands.

## Check geometry

```sh
.venv/bin/pytest -q tests/test_actions44.py tests/test_batch41.py tests/test_starts44.py tests/test_copies44.py
.venv/bin/semipack validate solutions/round40_official.json
.venv/bin/semipack validate experiments/runs/r44a_refit/candidate.json
.venv/bin/semipack validate experiments/runs/r44c_check4422/reuse_40.json
```

Each two-bit label encodes whether to reflect in A, then B. For
labels (u,v) and (w,t) the relative transformation is
Aᵘ B^(v xor t) Aʷ. If v equals t the possibilities are identity and A.
Otherwise the relative map is one of two reflections or two opposite
rotations. The solver precomputes their signed pair gaps for a
256-point grid on the angle interval [0,π). The transform arguments
in Python are twice the reflection angles. At each node it adds the
minimum available cost of each unassigned body against the assigned
prefix. The omitted future pair costs are nonnegative.

The tests check selected masks against direct transformed geometry
and a single-axis optimum against all anchored subsets. Another
test checks the two changed eigenvalues of the wall metric and its
identity action on the remaining directions.

## Repeat the searches

Use a disposable checkout without the output directories to be
regenerated. Keep prior rounds and the two printed controls from B
and C when running the transfer. For an exact replay of the diversity
selection retain the archived actions and relaxed table. Search and
CPU deadlines can change the number and order of available starts.

```sh
export PYTHONPATH=experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1

for seed in 4401 4402
do
    .venv/bin/python experiments/r44/joint44.py "$seed" &
done
wait
.venv/bin/python experiments/r44/refit44.py
.venv/bin/python experiments/r44/distance44.py
.venv/bin/python experiments/r44/transfer44.py
.venv/bin/python experiments/r44/matched44.py
for seed in 4431 4432 4433 4434
do
    .venv/bin/python experiments/r44/float44.py "$seed" &
done
wait
```

Each pilot records the actual mask or integer task identifiers.
To run only the translation experiment against archived schedules,
choose a fresh directory, for example
`.venv/bin/python experiments/r44/float44.py 4431 --out experiments/runs/replay44`.
The final branch starts from the same round 40 input file in each
pilot and retains it if there is no valid improvement.

For archival checks these commands recover the sources of the two
initial arm A runs, both B pilots and the small clique scan. Manifest
paths are relative to the puzzle directory. The numerical inputs
and as-run source hashes are unchanged.

```sh
patch --quiet -o - experiments/r44/joint44.py experiments/r44/initial.patch | sha256sum
patch --quiet -o - experiments/r44b/starts44.py experiments/r44b/pilot.patch | sha256sum
patch --quiet -o - experiments/r44c/cliques.py experiments/r44c/initial.patch | sha256sum
```
