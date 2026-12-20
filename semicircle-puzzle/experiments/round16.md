# Round 16 — Can the second-place grid be improved locally?

Use the submitted round 15 file as incumbent and opening board at
12:56 UTC. The leader is 7.7134017e-9 ahead. Two final checks will
distinguish a single grid neighborhood from the full search.

* A. The wall support inequalities and 30 official overlap checks exclude
  every simultaneous one-step grid perturbation at true enclosing radius
  2.94852693159900 or less. Use deterministic enumeration, one process,
  at most 240 seconds. This is a conditional finite feasibility check.
* B. A wider pose search around intermediate values of the soft modes
  can recover a better file missed by the two references. Use six
  interleaved slices of the round 15 profile in price order, seeds
  1601 to 1606, one numerical thread and 210 seconds per process. Start
  at the restored independent round 9 state with mode coordinates
  (245, 65) microunits. Compare to the submitted score. Check every
  improvement by replay, frozen validation and independent audit.

Use no public seed. Submit at most one new improvement. Preserve a
negative result and stop at this allocation. The local analysis concerns
the true enclosing radius with the contest polygon overlap decisions.
