# Round 38 — Include directional curvature inside the completion search

Use [the prior close](leaderboard_r37_end.json) with the same independent
round 37 integer core bank. The target is 2.9485269238856113. The
accepted control is 2.948526931599013.

* A. Fit the two soft coordinates from the corrected round 37 sweeps.
  A sign-sensitive quadratic test should allow helpful curvature and
  reject spurious completions. Compare to the round 37 screen with
  matching radius, recover the two positive controls and test the
  previous near miss. Deterministic, 120 CPU seconds including calibration.
* B. Search both branches at the leading score with quadratic screening
  and a displacement limit, prioritizing lower projected costs. Six
  matched workers, seeds 3801 through 3806, 240 wall seconds per worker.
  Track both new and missed leaves. Check all surviving poses against
  original geometry.
* C. If B remains sparse, change the spread or tilt settings or use a
  different part of the bank. Up to three workers, seeds 3811 through
  3813, 135 wall seconds each. Allow 75 CPU seconds for independent
  validation and replays. Do not submit a rejected or duplicate file.

All cuts based on a local Taylor expansion are heuristic. No infeasibility
proof follows from a lack of leaves.
