# Round 29 — Joint contact costs at the two soft coordinates

[Initial standings](leaderboard_r29_start.json), revision cb42172.
Use the independent round 9 B reference, the round 23 combined bank
and the [round 28 failures](round28_report.md). Compare against
the independent round 15 incumbent with SHA-256
3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399.
The target is 2.9485269238856113. No public seeds.

* A. Body 13 may be a symptom of inconsistent treatment of curvature.
  On round 28 negative controls and incumbent recovery compare independent
  pair padding against shared displacements on the two soft modes.
  Include all contacts, measure rejected leaves and search cost on a
  common list before extending the search. Deterministic, 150 CPU seconds.
* B. An independent worker tests the conditional geometry of body 13
  on the saved four failed grids and the incumbent, looking for a
  feasible repair or a local exclusion when the surrounding poses stay
  fixed. Up to 150 CPU seconds, one thread.
* C. A common curvature test should permit a wider search over the
  two soft coordinates. Profile around different displacements and
  orientations. Four one-thread pilots, seeds 2901–2904, each at most
  180 wall seconds, with up to 90 CPU seconds for preparation. Check
  reconstruction in the accepted frame before launching the pilots.
  Keep the numerical corrections separate from the pinned scorer.
  Any tree that hits its cap is incomplete.

Audit and report at the round boundary. Only submit a verified improvement.
