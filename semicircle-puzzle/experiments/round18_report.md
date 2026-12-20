# Round 18 — A second assignment at each shortlisted orientation

The [closing leaderboard](leaderboard_r18_end.json) at 13:27:58 UTC on
December 20, 2026 showed **rank 2 of 50** at 2.948526931599013, equal
in score to third. The leader had 2.9485269238856113. The difference
was 7.7134017 × 10⁻⁹. The [prior public packing](../solutions/SOURCES.md)
scored 2.948526950912552 locally. The [opening board](leaderboard_r17_end.json)
had the same three leading scores.

We used the independent continuous round 9 B state, the round 15 angle
list and the round 17 quadratic fit. All three runs retained the exact
[round 15 file](../solutions/round15_official.json). The pinned judge
and previous server acceptance agree. The file has positive-area
intersections of the true half disks. Its largest scored polygon overlap
was 9.999051542612476 × 10⁻⁷. Its SHA-256 is
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
There was no new submission.

| Test | CPU seconds | Summed wall seconds | Best valid radius or result |
| --- | ---: | ---: | --- |
| A, recompute core choices | 6.79 | 7.67 | 55,478 eligible alternatives |
| B, three integer searches | 346.90 | 347.51 | 2.948526931599013, unchanged |

## Which choices survived?

At fixed orientation of body 1, we excluded the previously selected
tuple of relative centers for bodies 2, 8, 11 and 9 and the angle of
body 9. In each coordinate we allowed offsets from −2 to 2 about the
nearest grid value. The [kernel](r18/alternate.cpp) ranks the remaining
tuples by the same contact and translation cost as in round 15.
The [test](../tests/test_r18.py) independently enumerates the two
lowest prices at the angle with the cheapest alternative.

Of 200,000 orientations, 55,478 admitted a second price below 0.20.
There were 4,009 below 0.16, 411 below 0.14 and 18 below 0.12.
The minimum was 0.1057981776231175. We took one alternative per
qualifying orientation. The three interleaved slices used the same
parameters (320, 0.54, 0.007, 825) and error radius 0.074 in the
[round 17 method](r17b/README.md).

| Slice | Orientations | Nodes | Relaxed leaves | After correction |
| --- | ---: | ---: | ---: | ---: |
| [1801](runs/r18b_s1801/result.json) | 18,493 | 39,209,618 | 46 | 0 |
| [1802](runs/r18b_s1802/result.json) | 18,493 | 39,139,039 | 124 | 0 |
| [1803](runs/r18b_s1803/result.json) | 18,492 | 39,528,394 | 68 | 0 |
| Total | 55,478 | 117,877,051 | 238 | 0 |

No frame hit the node or output limit. The quadratic and wall screens
eliminated all leaves before nonlinear evaluation. They are heuristic,
so this outcome cannot exclude a better packing in those frames.
Only the [three-step result](round17_report.md) excludes a neighborhood
under exact comparisons. The strict interval remains
**2.834 < R* ≤ 2.948680783872**.

The [declared allocation](round18.md) is complete. A future search
could test orientations outside the bank and change the active contacts.
A separate proof experiment should couple cyclic order across two rings.
The existing fractional obstruction limits a common additive measure
at radius 2.837. See the [argument](../paper/radial.tex).

## Reproduction

Use the project environment with the optional round 14 geometry
dependency. Run from the puzzle directory. The solver reads the
archived pool after the byte comparison.

```bash
uv pip install --target .cache/r14-geometry --cache-dir .cache/uv python-flint==0.8.0
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b
.venv/bin/python experiments/r18/alternate.py --directory experiments/runs/repeat_18a
cmp experiments/runs/repeat_18a/pool.npy experiments/runs/r18a_alternate/pool.npy
for seed in 1801 1802 1803
do
    .venv/bin/python experiments/r18/solve.py "$seed" --run-id "repeat_$seed"
done
.venv/bin/semipack validate solutions/round15_official.json
.venv/bin/python experiments/verify_final.py
```
