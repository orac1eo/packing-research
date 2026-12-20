# Round 33 — Releasing both sides of the diameter contact

The [opening](leaderboard_r33_start.json) and [closing](leaderboard_r33_end.json)
snapshots show our independent [round 15 grid](../solutions/round15_official.json)
second of 50 with the same score as third, **2.948526931599013**.
The first score was 2.9485269238856113. The prior public comparator
scored 2.948526950912552 locally. The retained submission passes the
pinned judge and has true overlap. No duplicate was submitted.

## A. Exact five-body exclusion

Release bodies 0, 3, 7, 13 and 14, keeping the other ten fixed on
each of the four distinct round 30 failures. No change bounded by 32
integer steps in each pose component reaches the leading radius in
the exact polygon model with true containment. See the
[proof, control and commands](r33a/README.md).

A certificate uses a linear inequality for relative translation
and the two angles. For nearly opposed diameters, keeping the sum
of angular coefficients constant permits different slopes in the
relative tilt. Each inequality is verified separately. The
[replay](runs/r33a_replay/result.json) recomputed 105 contact
certificates, wall rows and the effect of the extra five slopes.

| Input | Single slope | Six slopes |
| --- | --- | --- |
| 3001, 3003 | Relaxations admit witnesses | Both excluded at root |
| 3004 | Excluded in 25 nodes | Excluded at root |
| 3011 | Excluded in 11 nodes | Excluded at root |

The unchanged accepted file passes at the control radius
2.948526931600. At the leader's radius its fixed wall triple
2, 5 and 11 already fails. The first verification attempt stopped
on this constant conflict. The corrected replay records it explicitly.

## B. Minimum number of exterior poses

For each body outside the group, introduce a binary variable z and
constrain each displacement to the interval [−Kz,Kz]. Minimize their
sum. Use all fitted contact and balanced wall inequalities, replacing
both flat tangents by the round 25 secants. The continuous-pose
version admits zero exterior changes in all eight tests. Enforcing
integrality on just the five interior poses changes the picture.

| Input | K = 32 | K = 512 |
| --- | ---: | ---: |
| 3001 | 1–5 | 0–6 |
| 3003 | 1–5 | 0–5 |
| 3004 | 1–6 | 0–7 |
| 3011 | 1–8 | 0–7 |

The intervals are numerical solver bounds at timeout, not geometric
certificates. The exterior poses are still continuous in the table.
With integral poses throughout, all eight runs timed out without
feasible assignments. The [19 scored files](runs/r33b_release/grid.jsonl)
include three positive-control trials. Only two controls passed.
None of the rounded predictions on rejected files passed.

## C. Releasing the relative centers

The round 30 order now supplies only angles. Body 1 fixes the origin
and rotation. Each tree holds two angle differences and searches
40 integers including all 14 relative centers. Three tilt branches
are tried per orientation. All four [controls](runs/r33c_control/result.json)
recovered the accepted grid after translation, including the fourth
setting that reached the node cap.

| Pilot | Orientation visits | Capped trees | Leaves | Below leader | Area passes |
| --- | ---: | ---: | ---: | ---: | ---: |
| [3301](runs/r33c_s3301/search.json) | 2,681 | 1 | 25 | 22 | 0 |
| [3302](runs/r33c_s3302/search.json) | 454 | 304 | 10 | 10 | 0 |
| [3303](runs/r33c_s3303/search.json) | 259 | 608 | 1,295 | 316 | 0 |
| [3304](runs/r33c_s3304/search.json) | 185 | 453 | 3,303 | 331 | 0 |

Across 540,335,679 nodes, the relaxed search returned 679 below-target
leaves including repeats. All failed area checks. The pinned scorer
rejected every pilot's saved minimum-peak-area failure. The chart guard
skipped 126 tilt trials. Looser regularization greatly increased the
number of capped trees. The pilot totals do not compare equal prefixes.

| Arm | CPU seconds | Summed elapsed seconds |
| --- | ---: | ---: |
| A, inequalities, failure and replay | 153.65 | 155.68 |
| B, release tests | 112.77 | 113.29 |
| C, controls and four pilots | 584.93 | 595.23 |

See the [plan](round33.md), [reproduction](r33/README.md) and
[ledger](results.tsv). The next test transfers the multiple slopes
to the previously unresolved absolute four-step box with no bodies fixed.
