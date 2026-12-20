# Round 25 — Which contacts prevent repair?

[Opening](leaderboard_r25_start.json) and [closing](leaderboard_r25_end.json)
rank the independent [round 15 grid](../solutions/round15_official.json)
second of 50, tied with third. The leader scored 2.9485269238856113.
The incumbent scored **2.948526931599013**, compared with
2.948526950912552 for the public control. All three pilots retained
SHA-256 `3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
The pinned judge accepts it. Its true shapes overlap. No submission.

| Arm | CPU seconds | Summed wall seconds | Finding |
| --- | ---: | ---: | --- |
| A | 65.78 | 66.46 | 155,359 nodes per checker over three empty boxes |
| B | 64.09 | 60.63 | Eight zero-cost integer predictions, eight false positives |
| C | 333.81 | 319.46 | 62 completed integer solves, 58 limited, no gain |

## Local exclusion

The [proof logs and assumptions](runs/r25a_box/README.md) cover every
coordinate and angle within three steps of each representative, hence
within two steps of all 18 rejections. A step is a millionth in position
or angle in radians. Both integer checkers recover a feasible relaxation
at the slightly looser control radius. The exclusion assumes exact
4096-vertex polygons and actual half-disk containment. It gives no
bound on floating-point decisions.

## What the tangent misses

The [first fit](runs/r25b_conflicts/result.json) minimizes the largest
normalized linearized contact violation in microunits, leaving wall
inequalities hard. We divide the change in area by the norm of the
translation derivative. The cost is a distance proxy. The five bodies
7, 10, 12, 13, 14 alone cannot achieve zero cost even at width 512.
Adding 0, 3, 4, 6 appeared sufficient at the leading radius.

| Frame | Observed supports | Change in relative angle 3 minus 0, µrad | Area at 0,3 divided by tolerance | Corrected nine-body cost at 512 |
| --- | --- | ---: | ---: | ---: |
| 172 | 1, 0, 5 | 627 | 221.83 | 0.12613 |
| 229 | 1, 5, 11 | 721 | 254.74 | 0.11031 |
| 345 | 1, 5, 6 | 694 | 245.47 | 0.22547 |

The [polygon replay](runs/r25b_audit/result.json) checked all eight
apparent successes across groups and targets. The table isolates the
three nine-body predictions at the leading radius. Body labels start
at zero. The original active set 2, 5, 11 fails to describe these
three frames.

For each of the two flat pairs, we replaced a single tangent with
the lower envelope of adjacent secants sampled at integer offsets
−10 through 10. Concavity makes that envelope exact at each sampled
integer for the wedge approximation. It does not certify polygon area.
The nine-body integer cost stayed positive up to width 1600 on all
three frames. Releasing all supports led to unresolved integer solves.
Only arm A establishes a geometric exclusion. See the
[reproduction guide](r25/README.md) and [next hypothesis](round26.md).
