# Round 18 — What did the one-assignment shortlist discard?

This is a bounded follow-up to the round 17 angular diagnostic.
Start at the immediately preceding [board](leaderboard_r17_end.json)
and the independent round 15 score 2.948526931599013. The target
remains 2.9485269238856113. Use the same independent round 9 B
geometry, round 15 list, and round 17 correction coefficients.

* A. For a fixed angle of body 1, removing the cheapest tuple of four
  center offsets and the angle of 9 will leave a measurable number of
  low-price alternatives. Scan every frame of the existing 200,000
  frame list and retain the cheapest distinct tuple below 0.20 in
  the same restricted model. Deterministic, one process, 120 CPU seconds.
* B. Some alternate tuple improves the six-decimal incumbent. Test
  up to 60,000 such assignments ordered by price using three
  deterministic interleaved slices 1801 to 1803. Allow 210 search
  seconds each. If the list is empty report that instead. Repeat the
  winning calculation, validate and audit any improvement. Public
  poses are excluded. Submit at most one verified improvement.

This check does not cover other angles, more expensive tuples or arbitrary
placements. Stop after this explicit allocation. Report all outcomes.
