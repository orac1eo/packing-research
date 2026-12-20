# Round 10

Start from the round-9 continuous solutions and serialized fallbacks of
the same validation standard. For each arm, use up to 150 search seconds,
one thread, and one process. Use 524288 deterministic Halton phases shifted
past round 9. Include a prefix of local perturbations about the eight
successful round-9 phases. Stop at the time limit or phase limit.
The primary objective remains a verified six-decimal score. The secondary
objective requires a dense intersection area below the scoring threshold.

| Arm | Initial state | Hypothesis |
| --- | --- | --- |
| A | r9a_angles | Additional orientation choices close the gap while preserving the dense area guard. |
| B | r9b_angles | Conditional least squares orientation centers reduce the pinned score without the dense guard. |
| C | r9b_angles | Zero-centered orientations perform comparably with the same translational and phase choices. |

Use four nearby translational poses per body. For each one, sample eight
angular targets represented by finite radian values within four full turns
of the principal angle. Round all values explicitly. No result enters the
ledger as an improvement without rechecking the exact file with the
original pinned scorer. A and B share the same conditional angular design.
