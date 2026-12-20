# Round 38 — A quadratic contact test inside the integer search

The [opening](leaderboard_r37_end.json) and [closing](leaderboard_r38_end.json)
snapshots placed the [accepted round 15 file](../solutions/round15_official.json)
second of 50 at **2.948526931599013**, with the same score as third.
First place scored 2.9485269238856113. The public comparator scored
2.948526950912552 locally. No public poses entered the search.
[Clean verification](round15_validation.json) reproduced the pinned
score and positive geometric overlap. Every pilot retained SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
No new submission. The strict bounds remain 2.834 < R* ≤ 2.948680774624.

## How much does curvature change the screen?

We fitted a quadratic form per contact and per branch using six
restored displacements from [round 37](runs/r37a_corrected/result.json).
[Testing](runs/r38a_holdout/result.json) used twelve other directions at
each of three lengths on both graphs. We compared only the 30 pair rows
on unrounded equality solutions. The linear and quadratic tests used
the same padding. Errors below are medians of the maximum absolute
row error, in millionths of length.

| Displacement | Linear error | Quadratic error | Linear passes | Quadratic passes |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 0.008732 | 0.000153 | 0/24 | 24/24 |
| 500 | 0.054569 | 0.000918 | 0/24 | 21/24 |
| 800 | 0.139829 | 0.002290 | 0/24 | 14/24 |

These are deliberately tight equality solutions. The linear approximation
can predict excess on one pair even if the other 29 rows are accurate.
The quadratic model still lost 13 of 72. Neither test establishes a
bound on the true nonlinear problem.

The [matched integer comparison](runs/r38a_compare/result.json)
used 103 cores on each graph, including controls at relaxed cutoffs.
The same two tilts, fit, linear padding and radius 0.080 yielded
30 linear leaves and 16 quadratic leaves. The quadratic search
discarded 16 failed leaves and added two other failures. Both methods
kept all 14 patch passes from the known positive controls. These
counts include multiple leaves at a single core. The comparison tests
the combination of a curvature correction and a displacement limit.
[Separate control searches](runs/r38a_control/result.json) recovered
both printed solutions at three residual radii. Thirty small random
instances agreed with exhaustive enumeration of the fitted inequalities.

## Searches

| Arm | CPU s | Summed wall s | Core visits | Nodes across both graphs |
| --- | ---: | ---: | ---: | ---: |
| A, diagnostics | 20.00 | 27.34 | See controls | Separate calibrations |
| B, leading score plus 1e-10 | 1164.91 | 1428.06 | 106,757 | 101,879,945 |
| C, incumbent minus 1e-10 | 296.47 | 399.05 | 15,570 | 108,509,326 |

Both searches used the [paired bank](runs/r37a_pair/result.json).
B searched two relative tilts at a residual radius of 0.064. C
searched three tilts at 0.073 with a wider displacement scale. The
time-limited prefixes overlap. Neither yielded a complete leaf or
hit an individual tree cap. The conditional exclusions of
[round 37](round37_report.md) apply to frame 9353 only. This round
adds no exact exclusion. See [plan](round38.md), [implementation and
reproduction](r38/README.md) and [ledger](results.tsv).

The next useful comparison is to retain more than one core at a
given rotation, using the measured completion errors of both graphs
to choose among them. The current pairing reuses archived assignments
and does not enumerate all integer choices for the five centers.
