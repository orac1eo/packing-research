# R48 B — The conditioned support search

The [proposals](../runs/r48b_corrected/result.json) extend R46 B to save
the two-dimensional integer center, the circle center and the radius for
every selected arc hit. Each row gives bank index, relative tilt, three
wall row indices, two integer coordinates relative to body 1, radius and
two circle center coordinates in millionths, log priority, tangent offset
and remaining weighted slack. The score is the power 29 of the remaining
slack times the wall stress and R46 Gaussian tangent density. Six tilts
share each hit. The R40 banks supply the only search keys.

An initial 32-hit allocation overflowed on some arcs. The failed source
is support48.initial.txt and the original manifest and controls remain
in r48b_proposals. Charge its full 125 CPU second allocation since timing
was interrupted. The corrected version repeats overflowing rows with
514 slots. It reached 179200 and 180000 rows before its CPU cutoff.
Both branches kept their first 80000 tasks from 3872878 total hits.

Lock the supporting center by removing its two columns from the R41
integer lift. Fix the translation to the observed circle center. For
each remaining radial wall, impose five supporting half planes at
tangential offsets of 0, ±95 and ±240 steps. The 29-variable kernel
uses the existing R41 recursion specialized in a temporary build with
55 rows and a joint check covering 36 rows. Pair curvature remains
approximate. All eight two-fixed [controls](../runs/r48b_control/result.json)
recovered at windows 0.071 and 0.085. Every conditioned tree was
smaller than its paired full search. The full comparison uses the
original score plus 1e-9. One full tree reached its leaf cap at 0.085.

The [pilot](../runs/r48b_pilot/result.json) uses 0.094 and a partial
norm offset of 17. Each visited row records branch, rank, nodes and
leaves. This test cannot exclude unvisited tasks or missed leaves.
The saved pilot48.initial.txt preserves the exact pilot source before
an explicit check=False for the CLI subprocess. The section48.initial.txt
draft was superseded before the first control test.

The pilot visited 16521 tasks across both branches in 18981731 nodes, with zero caps and zero leaves. There was no candidate. The three completed runs consumed 206.781 process CPU seconds and 324.667 summed elapsed seconds, excluding compiler children and tests. Including the full failed allocation gives 331.781 charged CPU seconds.

## Replay

Run in the project environment with the archived upstream inputs.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r48b:experiments/r46b:experiments/r45b:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
for step in support control pilot
do
    .venv/bin/python experiments/r48b/${step}48.py --out experiments/runs/r48b_replay_${step}
done
.venv/bin/pytest -q -p no:cacheprovider tests/test_support48.py
.venv/bin/ruff check experiments/r48b tests/test_support48.py
```
