# Round 39 — Release the five-center assignment

At [opening](leaderboard_r39_start.json) the target is 2.9485269238856113.
Our independent accepted grid scores 2.948526931599013. Use the two
independent round 35 states without any public starting poses.

* A. Test the 40-integer formulation on both branches, with all
  fourteen relative centers free. Use only orientation and the
  two discrete differences of opposed angles. Test whether published
  local controls from rounds 15 and 36 can be recovered without
  supplying any printed center. Deterministic, 120 CPU seconds.
* B. Compare several core assignments at the same orientation in
  a joint or block search using the two-mode correction. Use angles
  from the round 37 bank, prioritizing promising or ambiguous cases.
  Seeds 3901–3906, six single-threaded workers at most 240 wall seconds
  each. Log positions visited, core changes and complete leaves.
* C. Independent multi-core enumeration at common angles. Estimate
  how many admissible choices a top-one policy discarded. Try actual
  grid completions on alternative cores. Deterministic or seed 3921,
  single worker at most 260 CPU seconds including controls and checks.
* D. If the leading threshold is sparse, diagnose coverage and try
  wider or alternate fits on new cores. Seeds 3931–3933, up to three
  150-wall-second pilots. Allow 90 CPU seconds for diagnostic replay
  and validation. All projection cuts remain heuristic.

Use the pinned scorer, CLI, hashes and geometric audit for retained
candidates. Only a new verified improvement is eligible for submission.
