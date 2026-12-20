# Round 25 — Is the obstacle local to body 13?

The [opening standings](leaderboard_r25_start.json) show 2.9485269238856113
first and the independently generated round 15 grid second at
2.948526931599013. The latter has SHA-256
3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399.
Use revision 0bd214c and the 18 pinned rejections of round 24. Index
each family by its bank index and the file ending in 0_0. No public seed.

* A. A small all-body neighborhood around each representative can be
  excluded with certified overlap cuts and integer wall projections.
  Target a width of two or three microsteps, including all 18 starting
  grids. Deterministic, one independent worker with up to 480 CPU
  seconds, including development. Keep a positive control.
* B. Different objective thresholds and free body sets will distinguish
  a local failure from a global coordination problem. Fit contact cuts
  at each rejection, eliminate the container center by balanced triples,
  and test expanding groups with joint integer feasibility. Compare a
  continuous relaxation, local rearrangement, all movable bodies with
  fixed supports and a looser alternative. Up to 200 CPU seconds on a
  single thread, deterministic. Include incumbent recovery.
* C. Use the same conflict analysis to search for actual repairs. Target
  both the leader and the incumbent. Try enlarged coordinate ranges,
  alternate flat tilts or displacements along the observed low-curvature
  directions. Three deterministic pilots 2501 (172), 2502 (229), 2503
  (345), at most 180 wall seconds each on one thread. Up to 90 CPU
  seconds for control, preparation and diagnostics. Stop on exhaustion.
  Preserve raw outcomes and score any geometric survivor.

Run verification separately. Use the frozen six-decimal scorer and an
independent audit for retained files. Submit only a verified improvement
if the credential is available. Report at the round boundary.
