# Round 15 — Continuous center elimination and nonlinear contact restoration

Opening reference at 12:40 UTC, 20 December 2026, is the accepted round
14 score 2.948526963603269 at rank four. The target is below
2.9485269238856113. The only geometric seed is the independent round 9 B
state with the round 13 analytic basis. Use the round 14 file as cutoff.

* A. Optimizing the translation of the five-center block at the target
  radius will surface useful poses excluded by the six fixed offsets.
  Scan the 6,283,185 grid angles deterministically in shards. Rank by a
  center-eliminated stress loss, retain at most 200,000 frames. Allow up to
  six single-threaded processes and 300 search seconds per shard.
* B. Solving projected integer corrections near the unperturbed
  configuration with a tighter twist penalty will improve the archived
  score on fresh low-loss frames.
* C. Rebuilding the contacts at nonzero low-curvature coordinates before
  solving will reduce nonlinear errors. Compare the area rejection rate
  and the best radius with B and record the effect of unequal coverage.

B and C each get three single-threaded pilots, up to 420 seconds apiece.
Use deterministic stratified slices 1501 through 1503 for B, 1511
through 1513 for C, with the corresponding slices in the same order.
Report actual effort. Persist all improvements, repeat their enumeration,
audit geometry, and submit at most one verified strict score improvement
under the contest rules. Record negative results even if there is no
submission. End after this allocation and report the remaining gap.
