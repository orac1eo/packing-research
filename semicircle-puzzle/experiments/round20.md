# Round 20 — Search beyond the two-step center window

Use the [round 19 close](leaderboard_r19_end.json) as the opening
board. Our independent round 15 file scored 2.948526931599013, at
rank two behind 2.9485269238856113. Use the same round 9 B continuous
seed and no public coordinates. The target is to beat the leader.

* A. The inverse core derivative from round 19 permits large changes
  along one slack direction. Moving the relative centers together
  should identify previously omitted tuples with price below 0.15.
  Deterministic scan across the full turn, up to six threads, 960 CPU
  seconds in total. Exclude tuples wholly inside the old window.
  Use a bounded tube around the displacement attributed to (1,11).
  Report coverage, including any truncation. Up to 60 CPU seconds
  for calibration and controls.
* B. Low-price tuples beyond the old window yield a better grid file.
  Test the new list using four disjoint slices 2001 through 2004, up
  to 300 wall seconds per process. Keep three relative tilts in each.
* C. The next relative tilt omitted for the old frames might give
  a lower score. Test it on two disjoint slices 2011 and 2012, 300
  wall seconds per process. Use the measured angle penalties from D.

Use one thread per solver, time verification separately, verify all
retained candidates, and replay any improvements before preflight.
Submit only the best verified improvement. Stop after these pilots.
