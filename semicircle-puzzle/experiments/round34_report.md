# Round 34 — Two new exclusions for frame 345

[Opening](leaderboard_r33_end.json) and [closing](leaderboard_r34_end.json)
standings show our independent [accepted grid](../solutions/round15_official.json)
second of 50 at **2.948526931599013**, tied with third. The leader
scored 2.9485269238856113. The attributed public comparator scored
2.948526950912552. The [clean audit](round15_validation.json) confirmed
the accepted score, SHA-256
3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399
and actual geometric overlap. The strict global bounds remain
2.834 < R* ≤ 2.948680783872. No improvement or submission.

## Result and scope

Start with [rejection 345](runs/r24d_rejections/rejected_345_0_0.json).
In the exact polygon model with true half-disk containment, the
[primary solver](runs/r34b_retry_345/result.json) excludes a radius
at or below the leading score in each of the following boxes.
A step is one millionth of length or one microradian.

* Absolute four. Every center coordinate and angle changes by at
  most four steps. This covers arbitrary common translations of
  the whole box.
* Relative five. Every center increment relative to the increment
  of body 1 has both components at most five in magnitude. Each angle
  changes by at most five steps. A common translation is unrestricted.

The two cases required 83,893 and 122,661 nodes. Both use necessary
conditions, with no floating-point error model for the scorer.
**The independent enumerators timed out**, so only one implementation
completed these two exclusions. These results concern a previously
rejected configuration. They do not extend the proven neighborhood
of the accepted file.

## How the calculation changed

The [slope scan](r34a/README.md) certified 136 rows and retained 69.
Taking the minimum over their right sides at each signed tilt
tightened all 116 frame and tilt combinations. We then projected out
translation as in [round 26](r26/README.md). In each coordinate, let
z be the array of relative increments including the zero of body 1.
There exists an integer translation into [−K,K] precisely when

    max z − min z ≤ 2K.

Indeed the admissible translations form the intersection of
[−K−zᵢ,K−zᵢ], with integer endpoints. The [enumerator](r34/README.md)
uses this condition during search at K = 4, with relative coordinates
bounded by eight. The original cuts cover all absolute motions up to
seven steps. Applying the translation rule therefore does not require
a new overlap certificate at width eight.

| Test | Original constraints | With discrete tilt envelope |
| --- | ---: | ---: |
| Relative four, accepted grid, target radius | 80,823 nodes | 63,645 nodes |
| CPU seconds for enumeration | 17.69 | 15.20 |

The [control](runs/r34b_retry_control/result.json) reproduced the
round 26 baseline input digest. The new branching order changes its
node count. At 2.948526931600 the strengthened relaxation admitted a
witness. At the lower leading radius both versions excluded the
relative four box. The 21.25% reduction in nodes includes the effect
of recomputing the dual projections after adding the slopes.

## What remains open

All three larger tests on the [incumbent](runs/r34b_retry_0/result.json),
[172](runs/r34b_retry_172/result.json) and [229](runs/r34b_retry_229/result.json)
reached time limits. Relative six also timed out on 345. No primary
pilot reached relative seven. Separate [prefix masks](runs/r34b_prefix/result.json)
reproduced the relative five input digest on 345 but ran out of time.
The [reversible-domain replay](runs/r34c_sparse/result.json) also
timed out on all nine attempted cases, including its positive control.
The small exhaustive tests compare both new implementations with
direct enumeration. They do not replace independent large-box replays.

| Arm | CPU seconds | Summed elapsed seconds |
| --- | ---: | ---: |
| A, signed tilt certificates | 16.18 | 16.22 |
| B, controls, four searches, setup failures and prefix replay | 803.70 | 805.83 |
| C, second enumerator | 196.04 | 196.38 |

The five original setup attempts omitted the coordinate limits from
the projection return value. No enumeration started. Ten seconds
per attempt are charged to the development allowance. The retry
preserved the limits. See the [declaration](round34.md) and
[ledger](results.tsv). Two rounds without improvement close the stage.
The next experiment should compute admissible exterior center sets
conditional on each integer angle of body 1 before branching on poses.
