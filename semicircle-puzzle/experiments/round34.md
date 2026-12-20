# Round 34 — Certified tilt inequalities with all bodies free

Use the [round 33 close](leaderboard_r33_end.json) as opening snapshot.
The target is 2.9485269238856113. Retain the independent accepted score
2.948526931599013. Use only the round 26 reference grids (round 15
and the independent frames 172, 229 and 345). No public poses.

* A. Can several certified slopes on 0–3 constrain the joint angular
  grid? Generate and verify these inequalities for the four frames
  over the round 26 width of seven, allowing both bodies to move.
  Deterministic, 120 CPU seconds, one thread.
* B. Can finite-domain propagation close the unresolved absolute
  four-step neighborhood? Eliminate common translation and branch on
  angle 1 before the other poses. Compare the baseline and stronger
  inequalities. Try wider relative boxes through seven steps.
  Deterministic, 180 CPU seconds of development and controls plus
  four single-thread pilots with 160 wall seconds per frame. Use
  exact integer arithmetic for all pruning. Replay the round 26
  control. Check and score any relaxation witnesses before promotion.
* C. Validate the results on a separate run and check agreement with
  the earlier box where relevant. Up to 200 CPU seconds for replay.

Truncation gives no exclusion. An empty necessary system excludes
only its stated local box in the exact polygon model. Verify the
retained original candidate separately and close the research stage
on a second round without score gain.
