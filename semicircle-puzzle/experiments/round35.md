# Round 35 — Test other basins before projecting to the grid

The [opening](leaderboard_r35_start.json) gives 2.9485269238856113
for the leader, 2.948526931599013 for the independent round 15 submission.
No public coordinates enter the search. Distinguish strict packing, the
continuous polygon problem, and the six-decimal scoring problem.

* A. Does the independently generated round 8 A graph from seed 44
  remain worse under the same area target and stationary refinement
  as the round 9 B geometry? Compare both with the same normalized
  area model. Check topology under relabeling and test the residual
  after restoration. Deterministic, one process, 160 CPU seconds.
* B. Can global rearrangements escape the known graph? Independent
  search with a changed packing objective or shape and randomized
  restarts. Use seeds 3501 and 3502, one single-threaded worker per
  seed for at most 210 wall seconds each and 60 CPU seconds for controls.
  Record strict proxy values, graph diversity and the best independent
  layouts for a second-stage area test. No public starts.
* C. Do other independent starting structures survive continuous
  polygon optimization? Test structural alternatives from the archives
  and B, including a control with the accepted graph. At most 220 CPU
  seconds. Record graph identities before and after. Only advance to
  grid search if the relaxed geometry appears competitive.

A new continuous solution does not count as a competition score.
Check every retained candidate using the pinned judge and independent audit.
