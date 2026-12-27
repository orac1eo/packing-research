# Round 40 — Where does the integer completion probability go?

[Opening snapshot](leaderboard_r40_start.json), 27 December 2026 UTC.
The incumbent is the independent round 15 grid at 2.948526931599013,
SHA-256 3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399.
The target is 2.9485269238856113. Use the two independent round 35 models.
No public seeds. All scripts use deterministic ordering unless stated.

* A. Trace the accepted grid through the round 39 model at both cutoffs
  and compare predicted contact losses with direct geometry. Test
  whether a specific wall support eliminates it before any pair does.
  Include local controls and constraint ablations. Up to 180 CPU seconds.
* B. Derive a shell ranking from the residual volume at fixed cores and
  wall translations. Test whether the dimension and the available slack
  predict recovery of earlier valid controls and identify promising
  assignments outside the round 37 shortlist. Rounds 23, 24, 36 and 37
  supply the inputs. Up to 240 CPU seconds for calibration and ranking.
* C. Search new assignments and alternate branches using the measured
  shell geometry. Expect at least one completion that earlier searches
  did not reach. Seeds 4001 to 4006, up to six single-thread pilots
  at 300 wall seconds each. Compare against a matched control prefix.
* D. Test tighter direct nonlinear checks on near misses or a wider
  distribution of slack based on the preceding diagnostics. Seeds
  4011 to 4014, up to four single-thread pilots at 180 wall seconds each.
  Reserve 90 CPU seconds for diagnostic replays and calibration.

The volume approximation ranks assignments only. Use the unchanged CLI
and independent audit for retained candidates. Submit only verified
new improvements. Preserve negative results and stop at the stated limits.
