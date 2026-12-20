# Round 22 — Cost of integral companion moves

The [opening snapshot](leaderboard_r22_start.json) shows rank 2 of 50.
Use the independent round 15 grid and round 21 A target and projection.
This diagnostic tests whether the small continuous cost of moving 5 by
(1, 0) survives quantization of 0 and its contacts. Compare (68, 2)
and, if time permits, the other five highest-slack shifts. Use the
unshifted grid at the incumbent radius plus 0.0004 microsteps as a
control. Keep the incumbent tilt difference and the same 1,200-step box.

Deterministic, one worker. Project the center of 0 at (1, 0) onto the
grid near the incumbent by continuous feasibility tests. Then minimize
maximum companion motion over nested integer sets with HiGHS. Include
0, the opposing flat 3, neighbors 6 and 7 and optionally the full
extension. Use up to 150 CPU seconds including development, at most
six wall seconds per mixed-integer call. Record bounds, time limits
and infeasibility. No packing generation or submission. Stop after this
diagnostic and report separately from the broad pilots.

## Conditional extension of the nested sets

All seven full extensions returned infeasible. To localize the jump,
use up to 95 CPU seconds from the same allocation on (1, 0) only.
Compare blocks A (0, 3, 6, 7), B (2, 4, 5, 10, 11, 12) and C
(13, 14), their pairwise unions and then release one body at a
time from the full set. Report all outcomes, including timeouts.
This is an exploratory decomposition conditional on the main result.

The objective run releasing body 10 reached its six-second limit. Use the
remaining extension budget to cross-check AB, BC and release 10 with
zero objective and pivot-free elimination of the prescribed shift.
Keep the same per-call limit and record any unresolved cases.
