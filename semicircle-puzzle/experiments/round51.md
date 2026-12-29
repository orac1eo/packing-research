# Round 51 — Matching arcs on the fixed support circle

Start from the independently generated R35 charts and R40 integer
banks. Use the public threshold 2.9485269238856113 and the R40
incumbent. Only proceed with new, independently computed poses.

* A. The R50 band missed one control by 3.4 × 10⁻¹³. Extend to
  1.3 × 10⁻¹² above the threshold with a small overlap and a wider
  residual ball. Seeds 5101 and 5102, 270 wall seconds per pilot.
* B. For a given fixed support, each other integer center prescribes
  a short arc of feasible translations. Intersect two lists of arcs.
  Test whether this recovers all seven historical one-fixed controls,
  agrees with the nested enumeration and reduces elapsed search cost.
  Deterministic, up to 135 CPU seconds including the R50 margin replay.
* C. Use that intersection on both charts, within 0.8 grid step of the
  center and 256 steps per coordinate of the reference wall. Sweep a
  physical radius band of 2 × 10⁻¹² ending 1.3 × 10⁻¹² above the
  public score. Seek at least 53,700 distinct cores per chart.
  Seeds 5121 to 5124 partition two 180,000-row banks by parity.
  Up to 580 elapsed seconds per pilot.
* D. Test completions at promising joined supports using 27-dimensional
  sections. Expect a new best pinned score. Seeds 5131 to 5134, at
  most 490 wall seconds per pilot, depending on time remaining. Retain
  the incumbent unless CLI and independent validation both pass.

Report timed prefixes, exact hit counts, any caps, all controls, and the
leaderboard. The physical support test does not certify feasibility.

## Additional verification of B before the D results

Within the unused part of B, reserve up to 40 CPU seconds for a
deterministic end-to-end replay. Check the seven known one-fixed
controls through the join and D window at their own measured scores.
Count the exact intersections of the saved C lists with the R49
priority lists by the nine integer task fields. This is a retrospective
control and coverage check. The four D settings remain frozen.

## D prefix continuation

After the first 205-second allocation per seed, reserve a further
78 seconds per seed within the original 490-second allowance. Restart
the same production settings on the exact traversal suffix. Check
disjointness and count any unvisited tasks from the combined records.
