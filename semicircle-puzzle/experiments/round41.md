# Round 41 — Joint support changes and tilt-specific search

The [opening leaderboard](leaderboard_r41_start.json) gives the target
2.9485269238856113 and second of 52 at 2.9485269315990124. Use our
round 40 file (SHA-256 adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1)
and the independent round 35 graphs with the round 37 and 40 banks.
No public starting poses. Work in millionths of length and microradians.

* A. With centers 2 and 11 fixed, project the **joint** changes of centers
  0 and 5 at the incumbent angle. Test whether independent support
  tests seriously overcount possible completions, then search the
  survivors. Deterministic single process, 300 CPU seconds including
  calibration. Record the window, other fixed choices and model limits.
* B. Test whether batching the reduced shell calculation and optimizing
  its inner loop more than doubles end-to-end throughput at equal
  inputs, without losing any control leaf. Use the same printed cores
  and tilts, warmed code, one thread, at least five alternating repeats,
  include controls with positive outputs. Deterministic, 180 CPU seconds
  for profiling, comparisons and replay. Report kernel and full costs.
* C. Rank individual tilt slices on both charts. Test whether extending
  the ranking beyond the first two differences or visiting less searched
  assignments produces a complete smaller candidate. Use up to six
  single-threaded processes (4101 through 4106) for 300 wall seconds
  each. Allow 240 CPU seconds for rank generation and accuracy checks.
* D. Check the sensitivity of survivor counts to support, contact and
  displacement limits. Test for omitted solutions with alternate
  parameters or conditioning at the leading target. Four single-thread
  pilots at most (4111 through 4114), 180 wall seconds each. Reserve
  90 CPU seconds for diagnostic replay or numerical checks.

Every pilot retains the accepted file absent improvement. Verify new
contenders with the pinned CLI, a geometric audit and the signed-angle
server check before submission. Distinguish geometric gains from changes
in binary64 score. The projected cuts cannot certify global optimality.
