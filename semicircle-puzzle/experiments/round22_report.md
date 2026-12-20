# Round 22 — Which integer constraints conflict?

The [opening](leaderboard_r22_start.json) and [closing](leaderboard_r22_end.json)
standings agree. The independent [round 15 grid](../solutions/round15_official.json)
ranks second of 50 at 2.948526931599013, ahead of the public control
at 2.948526950912552 and behind first at 2.9485269238856113. The
[pinned scorer and independent audit](round15_validation.json) give
official validity and true overlap. No new file was generated or submitted.

## Conditional experiment

Hold the [round 21](round21_report.md) relative frame at bank index 37611.
Keep the angle difference of bodies 3 and 0 and the target of
2.9485269238856113. Specify a grid shift of center 5. Minimize the
largest absolute change across the 29 remaining independent placement
coordinates. One unit represents a millionth of position or a microradian.
The disk center moves continuously without a box constraint. Each other
change is bounded by 1,200. Keep all 41 linear contact and wall rows
even when relaxing integrality. This test removes the search ellipsoid
of round 21 D but retains the linear approximation of A.

With center 5 shifted by (1, 0), 37 of 169 positions of center 0 within
six steps per axis pass the continuous projection. Requiring integer
coordinates progressively changes the minimum motion.

| Integral coordinates in addition to the fixed grid | Minimum motion | One optimal change to (x, y, angle) of 0 |
| --- | ---: | --- |
| None | 1.033918 | (0.176, −0.234, 0.959) |
| Center 0 | 1.062223 | (1, 0, −0.408) |
| Pose 0 | 1.208511 | (1, 1, 0) |
| Poses 0 and 3 | 1.358477 | (0, 1, 1) |
| Poses 0, 3, 6 and 7 | 5.331436 | (0, 1, 2) |
| All | Infeasible | — |

The [main scan](runs/r22_projection/main/result.json) also finds no
full integer extension for the six other highest-ranked shifts by
continuous slack. At the incumbent with the radius allowance of
0.0004 microsteps, all stages recover zero motion.

## Block ablation

Partition the remaining variables by body. Block A contains 0, 3, 6
and 7. B contains 2, 4, 5, 10, 11 and 12. C contains 13 and 14.
Only angles remain free for bodies 2, 5 and 11. The imposed tilt
ties the two flat angles. Every column below specifies which blocks
must have integer changes.

| A | B | C | A and B | A and C | B and C |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5.331 | 7.419 | 1.547 | Infeasible | 434 | Infeasible |

The [ablation](runs/r22_projection/blocks/result.json) also relaxed one
body at a time from the fully integer model. Eleven calls returned
infeasible. Releasing body 10 reached the six-second limit. A
[feasibility check](runs/r22_projection/check/result.json) substituted
the fixed displacement into the inequalities and removed the motion
objective. It returned infeasible for release 10 and both conflicting
unions. Both formulations use HiGHS. These numerical results do not
prove infeasibility for the nonlinear problem or other frames.

**Next hypothesis.** Change the relative centers of 2 and 11 or the
frame orientation before extending the grid. Rank these frames by
the joint feasibility of A with B and B with C. Each union gives a
necessary condition for a full extension of that linear model.
Calibrate this screen against known successes and exact geometry
before using it to discard frames. The change from 5.331 to 434 also
suggests measuring sensitivity to curvature at large displacements.

## Reproduction

Use the environment in [the round 21 instructions](r21/README.md).
Run from the puzzle directory with the same path and thread exports.
The main, block and feasibility runs used respectively 19.52, 37.33 and
9.98 CPU seconds, and 18.60, 36.86 and 9.78 wall seconds. Timeouts
can vary by computer. See the [plan](round22.md) and [ledger](results.tsv).

```sh
.venv/bin/python experiments/r21/companions.py experiments/runs/repeat22main
.venv/bin/python experiments/r21/blocks.py experiments/runs/repeat22blocks
.venv/bin/python experiments/r21/feasibility.py experiments/runs/repeat22check
.venv/bin/semipack validate solutions/round15_official.json
.venv/bin/python experiments/verify_final.py
```
