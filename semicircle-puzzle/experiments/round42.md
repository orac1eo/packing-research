# Round 42 — Repairing smaller rejected configurations

Use the [closing standings from round 41](leaderboard_r41_end.json).
The target is 2.9485269238856113, with our accepted round 40 packing
at 2.9485269315990124. Keep the latter unless a validated improvement
is found. Start from our own round 41 search, in particular the
[rejected alternate configuration](runs/r41d_s4113/rejected.json)
whose SHA-256 is e6fbeda747245e4d09a134321509ce550d390263515def43248128aa4c8a7e69.
No public seed or change to the official evaluator.

* A. Replay seed 4113, group rejected solutions by their actual centers
  and test simultaneous angle adjustments. Hypothesis: there is a
  sub-leader center set with a feasible angular assignment in a small
  window. Test all 15 angles with pair constraints and a positive
  control. One deterministic process, up to 210 CPU seconds.
* B. Test whether the nearest rejected printed grid can be repaired
  by releasing the centers as well. Use a necessary-condition relaxation
  and check for local obstructions with the round 41 integer method,
  or use a direct discrete search. Record any incompleteness. Up to
  260 CPU seconds in one deterministic process.
* C. Hypothesis: the rejected orientations have further completions
  beyond the small residual search ball. Widen that ball and separately
  vary centering or the tilt choice. Retain real geometric and area
  checks. Deterministic, at most 220 CPU seconds.
* D. Test how the two weak modes and the radius target change which
  promising assignments survive a large search. Prioritize untested
  regions of the sphere or assignments on both branches. Four pilots
  (4211–4214) of at most 240 wall seconds per single-thread process.
  Allow 80 CPU seconds for calibration and analysis.

Use the same validation, provenance and reporting rules as round 41.
Judge search and proof separately. Reject any false positive regardless
of the numerical radius. The exact contact model and the pinned scorer
have different guarantees.
