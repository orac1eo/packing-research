# Round 49 — Two excesses and fixed wall triples

The round starts from the [round 48 close](leaderboard_r48_end.json).
Retain the independent round 40 file until an improvement is verified.
Work only on the two independent charts and their integer assignments.

* A. Explicitly enumerate pairs among the 30 movable slacks with a
  shared QR factorization, a 0.0325 step per excess and a partial norm
  cap. Expect a smaller printed packing than in the one-contact search.
  Two pilots of 720 wall seconds. Seeds 4901 and 4902.
* B. Continue the 29-variable two-fixed search on the unvisited rows
  of the saved 80,000 proposals per branch. Test whether reducing
  the partial offset while preserving the historical support controls
  makes the complete proposal list affordable. Two pilots of up to
  720 wall seconds each. Seeds 4911 and 4912. Report any gaps or caps.
* C. Investigate the remaining one-fixed support triples by constraining
  both free support centers, leaving 27 integer variables. Compare
  recovery and cost with the previous benchmark. Try a subset of novel
  candidates at the public target if successful. Deterministic. One
  worker up to 780 CPU seconds including the search.
* D. Verify matched control recovery for A and B, test consistency of
  decoded grids and audit exact task coverage. Up to 180 CPU seconds.

All searches are restricted, with no implied exhaustion of other
coordinates or of the full geometry. Preserve failed and successful
results, hashes and timings. Apply CLI and independent audits to all
retained candidate files, check standings and report. No paper work.
