# Round 29 — Four contacts that block a one-body repair

[Opening](leaderboard_r29_start.json) and [closing](leaderboard_r29_end.json)
snapshots place the independent [round 15 solution](../solutions/round15_official.json)
second of 50, tied on score with third at **2.948526931599013**.
The leader scored 2.9485269238856113 and the public control scored
2.948526950912552 locally. The accepted file has true geometric
overlap. All four pilots retained SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
No new submission. The global strict bounds did not change.

## Conditional exclusion

For all four [round 28 rejections](round28_report.md), fix only
bodies 3, 7, 12 and 14 at their printed poses. Every integer change
to the pose of body 13 of at most 1,024 units per component leaves
at least one of these four contacts above the allowed area. Units are
millionths of length or microradians. The remaining ten bodies may
move arbitrarily. A common translation of the five named bodies
preserves the statement in relative coordinates. The proof uses exact
4096-vertex polygons. It does not assert floating-point equivalence.

The [integer certificates](runs/r29b_body/README.md) bound every
signed coordinate by 30 using four inequalities valid over the
width-1,024 box. A second set of cuts and exhaustive integer intervals
over width 64 exclude the four failures. The unchanged pose is
the only one surviving all five contacts of the incumbent within
the same outer box. This result concerns specific input files. It
does not identify a sufficient change to any neighbor.

## A joint test during enumeration

Two nonnegative weighted sums cancel all three pose derivatives
of body 13 at the displaced reference. The sum involving 3, 7,
12 and 14 has positive fitted eigenvalues 0.03734 and 0.12265
in the units of the [price diagnostic](runs/r29a_prices/results.txt).
Its four normalized weights are about 0.0917, 0.1697, 0.3555 and
0.3831. The other combination is indefinite. These values apply to
the local fit. The exact conditional result above uses independent
rational inequalities.

For 202 frames, three tilt branches and two reference geometries,
the [matched test](runs/r29a_final/result.json) gave the following
counts at the leader's radius.

| Screen | Visited nodes | Leaves | Area passes |
| --- | ---: | ---: | ---: |
| Independent allowances | 5,115,703 | 215 | 0 |
| Shared two-mode curvature | 10,032,529 | 0 | 0 |
| Also combine compatible contacts | 9,978,612 | 0 | 0 |

Every method recovered the incumbent in both separate positive tests.
The curvature tests reduced the number of geometric rechecks. They
did not establish a speedup. The independent kernel also uses a
joint residual-length test omitted by the curvature kernel. Comparing
the last two rows isolates the effect of the added contact combinations.

## Wider search and cost

The four pilots visited 79,550 frames including repeats and 875,675,727
nodes with two tilt choices per frame. No tree reached a node or output
cap. No leaf survived in the selected residual balls. The additional
[positive controls](runs/r29c_final/result.json) recovered the incumbent
from each displaced reference. Frame selection, curvature estimates
and finite residual balls remain heuristic.

| Arm | CPU seconds | Summed wall seconds |
| --- | ---: | ---: |
| A, prices and matched tests including failure and repeat | 39.83 | 39.85 |
| B, narrow and wide proofs including design | 28.87 | 28.89 |
| C, controls and four pilots | 710.99 | 713.18 |

The [ledger](results.tsv) includes a five-second charge for an initial
attribute name collision during control logging. A synthetic test found
that a shortcut for loose rows could retain extra leaves. The final
version skips such rows only at internal nodes. The pilot trees
returned zero leaves even with the looser test. The last-level
correction preserved all control and matched-test counts.
See [reproduction](r29/README.md). The next hypothesis is that the
integer phases of the remaining variables can improve frame selection.
