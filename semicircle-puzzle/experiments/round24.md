# Round 24 — Previously omitted core assignments and geometric rechecks

The [opening board](leaderboard_r24_start.json) records the same rank and
threshold as round 23. Continue from d8b5d61 and the round 23 scripts.
The independent round 15 grid has SHA-256
3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399.
No public coordinates enter the search.

* A. Keeping several center choices per orientation and allowing small
  arc corrections can reveal low-cost assignments absent from the union
  of the round 15, 18 and 19 banks. Sweep the signed microradian grid,
  retain up to four choices below a bounded price and remove previous
  tuples. Deterministic, up to 450 CPU seconds, six native shards.
* B. Test new choices by joint integer extension with three flat tilts.
  Use seeds 2401, 2402 and 2403, one thread each for 240 wall seconds.
* C. Search a complementary set of prior orientations, prioritizing
  those outside the first 80,000 ranked positions of round 23 C.
  Seeds 2411, 2412 and 2413, one thread each for 240 wall seconds.
  Revisit any previous orientations only under a changed fit or
  geometric test. These inputs differ from B and are not a timing pair.
* D. Recheck near misses with actual half-disk containment and polygon
  patches in B and C. Include an incumbent recovery test, a check of
  the angular choice for 8 and diagnostic replays. Up to 120 additional
  single-thread CPU seconds for calibration and preparation.

Keep all official evaluations separate from the surrogate, record
rejections, and independently verify the best saved file. Submit only
a verified strict score improvement under the rules in AGENTS.md.
End the stage and report on completion of the bounded search.

## Diagnostic replay

The 385-frame control found more polygon passes than quadratic passes.
Replay this same sample with the remaining D budget. Record the
smallest radius for a polygon pass outside the incumbent orientation
and the smallest maximum contact area among leaves below the leader.
Do not use a rejected packing as a score.

For the 18 below-target enclosing radii in the replay, spend up to
75 CPU seconds of the same D allocation on simultaneous one-step
compatibility. Use round 16 wall cuts and padded polygon contact masks.
A surviving assignment must pass independent scoring before adoption.
