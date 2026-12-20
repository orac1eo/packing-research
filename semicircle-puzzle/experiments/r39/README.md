# Joint enumeration of relative centers

Run from the puzzle root with the locked environment, a C++17 compiler
and the optional [geometry dependencies](../r14b/README.md).
[Round 38](../r38/README.md) supplies the contact fits, shell
coordinates, data and C++ kernel. Branch 0 denotes the alternate
seed 44 solution and branch 1 the established solution.

## Recheck the archive

```sh
export PYTHONPATH=experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r39/check39.py
.venv/bin/semipack validate solutions/round15_official.json
```

The checker reconstructs visited angle sets from the saved worker
prefix lengths, verifies trial hashes against the saved audits and
replays the twelve leaves at the incumbent angle. Run the regression
tests in a fresh shell with the normal project import path.

```sh
.venv/bin/python -m pytest -q tests/test_release39.py tests/test_multicore39.py
```

## Regenerate

Use the exports above in a disposable checkout with the existing
`experiments/runs/r39*` directories moved aside. The scripts use
fixed orders. A worker deadline can change the final prefix. Keep the
round 37 bank in place. Complete arm C before running the wider pilots.

```sh
.venv/bin/python experiments/r39/control39.py
.venv/bin/python experiments/r39/recheck39.py
for seed in 3901 3902 3903 3904 3905 3906
do
    .venv/bin/python experiments/r39/pilot39.py "$seed" &
done
wait
PYTHONPATH=experiments/r39c:$PYTHONPATH .venv/bin/python experiments/r39c/multi39.py
PYTHONPATH=experiments/r39c:$PYTHONPATH .venv/bin/python experiments/r39c/complete39.py
for seed in 3931 3932
do
    .venv/bin/python experiments/r39/wide39.py "$seed" &
done
.venv/bin/python experiments/r39/witness39.py
wait
.venv/bin/python experiments/r39/trace39.py
.venv/bin/python experiments/r39/check39.py
```

The pilot, wide and witness scripts accept `--out PATH` for an
individual run with the existing input banks. We added this option
to the witness script after the run and replaced three dictionary
constructors with literals. An independent replay matched all
counters, both hashes, scores and recorded coordinates in 25.27 CPU
seconds. Verify the original script digest with

```sh
patch --silent -o - experiments/r39/witness39.py < experiments/runs/r39d_witness/launch.patch | sha256sum
```

See [arm C](../r39c/README.md) for its independent enumeration.

## Reading the counts

Each tree fixes the angle of body 1 and two relative tilt choices.
The first 31 columns span the former shell variables. Nine more
columns move the centers of bodies 2, 8, 11 and 9 relative to 1 and
rotate 8 and 9 together. Lengths and angles use millionths of a unit
and microradians. A block diagonal integer basis change keeps all
core assignments at the top of the reverse triangular traversal.
The C++ specialization records these assignments at entry to depth
30. Its only input source is the archived round 38 search kernel.

* `prefixes` counts entries to the 31-variable search, including
  repeats across tilts. `unlogged` records any entries beyond 256 per
  tree. `capped` records leaf or node limits.
* `distinct_positions` merges equal eight-coordinate vectors across
  tilts at each angle within one branch. `changed_positions` compares
  against the first row at the same angle in the input bank. For D,
  this is itself an alternative from arm C.
* A leaf meets the fitted tests. Final area and enclosing radius
  checks remain necessary. Each failed pilot retains an independently
  validated copy of the incumbent. See the [report](../round39_report.md).
