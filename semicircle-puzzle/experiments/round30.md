# Round 30 — Rank orientations by integer completion

Use [the previous close](leaderboard_r29_end.json) as the opening
snapshot. Compare with the independent round 15 solution at
2.948526931599013 and target 2.9485269238856113. The independent
reference is round 9 B. No public poses. Use both stored core banks
from rounds 23 and 24. Never infer a geometric exclusion from ranking.

* A. Low continuous prices can hide a poor integer phase. In addition
  to the profiled price, measure projected lattice residuals in the
  remaining coordinates. The positive control at index 36445 is a
  diagnostic only. Estimate its rank for a fixed reference and
  compare the new and old orderings. Deterministic. Up to 360 CPU
  seconds for calibration and generating the ranking, one thread.
* B. The reordering should uncover more promising orientations when
  only the head of the full bank can be extended. Use the packed
  31-variable extension and order by the projected score. Preserve
  the two most promising tilt choices or the most promising one
  where search depth requires it. Four single-threaded pilots 3001
  through 3004, 180 wall seconds each.
* C. Match the new order against a control using just the continuous
  price on the same ranked input. One single-threaded pilot 3011,
  180 wall seconds. Test the retained positive control and collect
  geometry on any surviving leaves. Allow 90 CPU seconds for
  controls and additional diagnostics.

Revalidate retained solutions, archive failures and close the phase
on a second round without gain. Only submit an improving official
candidate.
