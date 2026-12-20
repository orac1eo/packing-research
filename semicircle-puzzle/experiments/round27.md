# Round 27 — More full-wall checks per second

[Opening snapshot](leaderboard_r27_start.json), revision e9a3b44.
Target 2.9485269238856113. Use only the accepted round 15 grid
(3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399)
and rejected frames 172, 229 and 345 from round 24. Keep all failures.
A trial is one orientation, one relative tilt and one fixed residual ball.

* A. Alternating signs defeat the basis cache. Reuse by signed orientation
  window and apply additional balanced wall inequalities inside the tree.
  Compare the original, cached and extra-cut methods, on the same trial
  list beyond 350 microradians of separation between successive trials.
  Time complete searches, compare returned grids after all wall tests,
  include incumbent recovery, test the 10x throughput hypothesis.
  Deterministic, 180 CPU seconds including calibration.
* B. An independent geometric diagnostic should identify which excluded
  wall triples bind the area-passing leaves. Replay deterministic
  prefixes on the three frames. Up to 150 CPU seconds including setup.
* C. Unseen orientations, other relative tilts and residual balls should
  permit a smaller circle. Use seeds 2701 to 2704 on frames 172, 229, 345
  and the incumbent respectively, one thread and up to 180 wall seconds
  each, and 60 CPU seconds for setup. Keep the full-wall screen and
  recheck area, containment and the exact serialized file for improvements.
  Do not infer geometric impossibility from an empty heuristic search.

Recheck the leaderboard after the pilots, report and decide the next
round. Never resubmit the incumbent.
