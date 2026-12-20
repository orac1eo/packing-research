# Round 36 — Test the alternate seed 44 branch on the printed grid

Use [the previous close](leaderboard_r35_end.json) and only independent
poses. Scores to beat are 2.948526931599013 and 2.9485269238856113.
No public coordinates enter any arm.

* A. The nonisomorphic branch from round 35 C shares enough of the
  supported block to reuse angular screening. Align, compare after
  reflection and relabeling, test the local response, and construct a
  new assignment bank if needed. Check for near-opposed flat pairs.
  Deterministic. Up to 240 CPU seconds in total.
* B. The new branch changes integer feasibility. Sample assignments
  for its own continuous reference and compare actual polygon areas.
  Up to six single-threaded searches with seeds 3601–3606, 240 wall
  seconds per worker. Use a relaxed cutoff as a positive control when
  developing the projection. Up to 90 extra CPU seconds for controls.
* C. If the leading threshold is too tight or the linearizations
  inaccurate, change the tangent point or fit and measure the best
  realizable score of the new branch. Seeds 3611–3614, at most
  four workers with 180 wall seconds each. Reserve 80 CPU seconds
  for replay and independent validation.

These budgets are ceilings. Record failed runs and verify every retained
grid. A control can be worse than the accepted file. Submit only a new,
verified improvement.

### Follow-up to A, declared before tightening

The reflected strict witness has a certified gap of at least
4.999590e-9. Test whether a common contraction followed by linear
contact steps on each strict branch tightens the certified radius.
Use only the unspent A budget, at most 30 CPU seconds. Verify both
against the same enclosing radius using the round 12 rational checker.
No rounded competition score is inferred.
