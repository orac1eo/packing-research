# Round 21 — A second supporting triangle

The [opening](leaderboard_r21_start.json) and [closing](leaderboard_r21_end.json)
snapshots show rank 2 of 50 at 2.948526931599013. First place is
2.9485269238856113. The independently generated [round 15 grid](../solutions/round15_official.json)
beats the public control at 2.948526950912552. It passes the pinned scorer
and was accepted by the server. It has genuine overlap. Each of the six
pilots retained its exact bytes, with SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
No new submission was warranted. The strict bounds remain 2.834 < R* ≤ 2.948680783872.

## Which centers must move?

Use zero-based indices and one millionth as the grid step. Centers 2, 5
and 11 determine the incumbent's circle. Moving center 5 by (1, 0) lowers
the radius for those three shapes to 2.948526919979022. A second triangle,
0, 2 and 11, requires approximately 2.948526926810043 even after optimal
recentering. The [integer comparison](runs/r21a_support/README.md) checks
both triangles and radial membership. With 2 and 11 anchored in this
branch, **both 0 and 5 must move**. This conclusion concerns the true
enclosing circle and assumes the radial points stay on their arcs.

In a square of 66,049 positions for center 5, 33,019 clear the threshold
for their triangle. Exactly 576 of these survive a continuous linear
contact model at the target, with the original relative tilt and companion
moves bounded by 1,200 grid steps. Of the seven best by weighted slack,
(1, 0) requires the smallest companion change in that model. Its minimum
maximum change is 1.034 steps versus 515.375 for (68, 2). The latter
ranks first by slack. The three-step proof in [round 17](r17c/README.md)
already excludes a full local solution within three steps under its
polygon assumptions.

## Search and controls

| Arm | Input | Result | CPU seconds |
| --- | --- | --- | ---: |
| A | Fixed core, 257 by 257 window | 576 projected positions | 11.27 final, up to 45 including development |
| B | 129 frames and 3 tilts, both kernel orders | Same 413 relaxed leaves and 12 passes per traversal | 9.38 plus 23.57 replay |
| C | Four displaced references, 166,315 frame visits | 299,247,450 nodes, 1,869 relaxed leaves, 24 passes, all failed to improve radius | 1,075.61 |
| D | 576 prescribed shifts, 3 tilts each | 266,306 nodes, zero relaxed leaves | 2.13 plus 2.29 setup |

The [joint row test](r21/README.md) reduced work from 7,563,606 to
3,280,572 nodes per traversal. Mean CPU time fell from 2.816 to 1.873
seconds in B. A replay with the final class hooks reproduced the ordered
digest under different machine load. C and D used the new test. No
node or output limit was reached. Each C worker ran for about 269.51
wall seconds on one thread. The workers share input frames.

In C the largest signed residual was a wall combination 1,168 times,
pair (3, 13) 175 times, (12, 13) 150 times and (7, 12) 143 times.
These counts include the 24 passes and depend on row scaling. D fixed
center 5 in the original frame, keeping 29 independent integer variables
after choosing the tilt. Its recovery control returns the accepted grid
among 12 passes. D used the incumbent radius plus a small allowance in
the linear screen. The proposed shifts came from the tighter leader
projection. The finite search ball, approximate curvature, limited tilt
choices and fixed core preclude any global exclusion.

The next test should project onto center 0 conditional on the one-step
shift of 5 and measure how much integrality costs before another broad
search. See the [plan](round21.md), [commands](r21/README.md) and [ledger](results.tsv).
