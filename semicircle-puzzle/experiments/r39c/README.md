# Round 39, arm C — Alternatives at a common angle

## Experiment

At each of the 115,322 distinct signed orientations in the round 37 paired
shortlist, look for other positions of bodies 2, 8, 11 and 9 relative to
body 1. The two shell models come from the independent round 35 solutions.
The sample only covers orientations already selected by earlier screens.

For each model, the round 24 selector considers the nearest rounded center
and two grid steps on each side of each coordinate. It also varies the
angle of body 9 by up to two microradians. It keeps at most four assignments
below a raw price of 0.192, accounting for fixed contacts and wall
translation. The two branches can use different integer origins. Decode
the offsets **before** deduplicating, then reprice on both models with
round 37's opposite-angle penalty. Define the primary at each angle as
the assignment with the lowest price across both models in this pool.

Of 158,768 unique assignments, 115,077 are primaries. At 31,806 orientations
the selector admitted more than one center pattern. There are 43,690
nonprimaries with at least one changed relative center and one further
assignment changing only the tilt. After excluding the round 37 shortlist,
39,018 changed assignments remain. This test of novelty covers the stored
120,000 rows only. Two assignments can share a center pattern and differ
in the angle of body 9. The observed count of assignments is conditional
on the price and slot cuts.

| Centers moved relative to the primary | New assignments |
|---:|---:|
| 1 | 25,149 |
| 2 | 3,027 |
| 3 | 7,451 |
| 4 | 3,391 |

In [the bank](../runs/r39c_multi/), `second.npy` records these rows
in ascending minimum price. Each row stores the orientation of body 1,
eight relative coordinates in body order 2, 8, 11, 9, then the angle
of body 9. Units are millionths of a length unit and microradians.
`primary.npy` contains matched primary rows and `prices.npy` contains
both prices of each alternative. The bank hash is in
[result.json](../runs/r39c_multi/result.json).

## Completion

Try the cheaper shell for each alternative with round 38's 31-variable
curved search. Process blocks of 4,096 consecutive alternatives in order
of orientation within each block. This lets nearby orientations reuse
the reduced basis. Test two tilts per row with a limit of 100,000 nodes
per tilt, spread 320, trust radius 820 and projection radius 0.066.
The target of 2.948526931499013 is 0.0000000001 below our incumbent.
For a positive control, relax the target to 2.94852712, increase the
projection radius to 0.073 and try the alternatives in price order until
the first success. Test its primary at the same target on the same shell.

The geometric filter measures polygon contact patches and optionally
adjusts the angle of body 8. It also evaluates the enclosing circle.
Retained trial files undergo CLI validation and independent auditing.
These heuristic search cuts do not certify infeasibility.

## Findings

The [completion run](../runs/r39c_complete/result.json) tested 23,424 of
the 39,018 new assignments (11,189 on A and 12,235 on B). No leaf survived
12,272,603 nodes at the competitive target. No traversal reached its node
or output cap. The remaining assignments and the other shell at each
tested assignment are open.

The relaxed search found a matched pair at bank index 1 on shell A.
Holding angles 1 and 9 at 3.036766 and −2.978004 radians respectively,
the alternative moves body 2 one grid step to the left relative to
body 1. All seven other relative coordinates agree.

| Search | Relative x of body 2 at index 1 | Nodes | Patch passes / leaves | Best pinned score |
|---|---:|---:|---:|---:|
| Alternatives, indices 0 and 1 | −2.442651 | 12,254 | 59 / 59 | [2.948527093864488](../runs/r39c_complete/relaxed_1.validation.json) |
| Matched primary, index 1 | −2.442650 | 13,437 | 683 / 711 | [2.9485270551936367](../runs/r39c_complete/primary_1.validation.json) |

All four retained trials pass the pinned validator. All four fail strict
nonoverlap in the independent audit. Their individual hashes are in
[trials.jsonl](../runs/r39c_complete/trials.jsonl). The alternative can
support a valid relaxed completion, though the matched primary performs
better here. One matched control cannot establish a general ranking rule.
The incumbent of 2.948526931599013 remains unchanged.

Enumeration consumed 7.0864 CPU seconds and 7.2252 wall seconds. Completion
and checks consumed 226.7395 CPU seconds and 235.5166 wall seconds.
The total was 233.8259 CPU seconds within the 260-second arm budget.

## Reproduction

In a disposable checkout with the round 38 dependencies and caches
prepared, use the following commands from the puzzle root. Both scripts
require their respective run directories to be absent. Time limits can
affect the final prefix. The selection and traversal use no randomness.

```sh
export PYTHONPATH=experiments/r39c:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r39c/multi39.py
.venv/bin/python experiments/r39c/complete39.py
.venv/bin/pytest -q tests/test_multicore39.py
```

The completion script now spells out the default `check=False` on the CLI
call for lint. To recover the exact launch hash recorded in the manifest,
run `sed '/^            check=False,$/d' experiments/r39c/complete39.py | sha256sum`.
