# Round 17 — A stronger lower bound and a three-step exclusion

For the strict geometric problem the new interval is
**2.834 < R* ≤ 2.948680783872**. The width is 0.114680783872, down
0.001 from the preceding certificate. Under exact comparisons in the
idealized polygon model, the lower bound increases from 2.829798 to
2.8310566. The two statements use different feasible sets.

Paradigm showed our accepted [round 15 file](../solutions/round15_official.json)
at **2.948526931599013**, second of 50 with the same score as third,
at [13:08](leaderboard_r17_start.json) and [13:22 UTC](leaderboard_r17_end.json)
on December 20, 2026. We trailed first by 7.7134017 × 10⁻⁹. The
published control scored 2.948526950912552, a larger radius. Only
our independent round 9 B geometry supplied the continuous seed.
No improvement qualified for submission. The accepted grid still has
true overlap. All six retained files reproduce the accepted hash and
score. See the [predeclaration](round17.md) and [ledger](results.tsv).

| Hypothesis | Search CPU seconds | Summed wall seconds | Finding |
| --- | ---: | ---: | --- |
| A, radial charges | 53.22 | 53.29 | Strict radius above 2.834 |
| B, corrected integer assignments | 2324.15 | 2877.05 | Six pilots at 2.948526931599013 |
| C, multi-step exclusion | ≤ 509.41 charged | 513.92 | Width three proved, width four unresolved |
| D, nonlinear diagnostic | 6.10 | 6.27 | Median maximum contact error fell by a factor of 43 |

Search times exclude the separate replays, verification and B calibration.
The C charge includes calibration, one failed serialization and the full
wall limit rounded up for a timed-out process. See [the itemized data](runs/r17c_support/summary.json).

## What changed

The [new proof](../paper/r17bound.tex) uses 206 circles and
[integer weights](runs/r17a_bound/2.834_210a.txt). The [interval checker](r13a/check.cpp)
visited 6,823,297 boxes. All were subdivided or closed by a necessary
containment test or a certified angular charge. A supplementary
integer bisection replay was interrupted. A separate [integer lookup
implementation](r17a/replay.cpp) reproduced the same box count and
final inequality in 183.62 CPU seconds. A second argument
bounds the area of intersection of two copies rotated about a point
inside a half disk. Its worst orientation is a quarter turn.
The new contraction loses less radius in the transfer to the polygon
test. Splitting the outer piece count at 2.836 did not produce a
certificate. See [A](r17a/README.md) for full replay instructions.

For the local proof, an arbitrary rotation of one member of a pair
can be removed by rotating both. For fixed remaining angle difference,
convexity of the overlap superlevel set reduces an entire rectangle
of center translations to four corner tests. Rational inner polygons
certify those tests. Two integer checkers exhausted 80,019 nodes,
excluding the whole 7⁴⁵ neighborhood at true radius 2.94852693159900
or less under exact polygon-area comparisons. This result does not
control floating-point scoring errors, larger steps or a different
contact graph. The four-step search timed out at 320 seconds.
The [C proof](r17c/README.md) details the angular and arithmetic bounds.

## Why the score held

On 30 held-out continuous restorations the median maximum row error
dropped from 0.07629 to 0.00177 microsteps. The unrounded stationary
diagnostic reached 2.9485265497592494 on the equality branch. It
does not obey the grid rule and it gives no global lower bound.
The two parameter sets searched 157,367 and 148,773 frames respectively,
counting common angles in both. Of 12,384 relaxed leaves, only 24
survived the quadratic and wall screens. None passed the radius
improvement test. There were no node or output cutoffs. See
[B and D](r17b/README.md) for the algorithm and commands.
The next check should keep a second relative center assignment per
frame to measure the effect of the earlier one-tuple restriction.
