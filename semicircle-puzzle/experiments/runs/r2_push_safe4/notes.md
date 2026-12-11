# r2_push_safe4

- Hypothesis: H7 variant (post hoc): a 0.996e-6 area budget, just below the largest area the server accepted in round 1
- Method: full-tolerance polish and official lattice refinement
- Seed: n/a
- Solver revision: uncommitted:fd34da64d4c3; kernel c
- Source: solutions/round1_official.json

## Outcome

- candidate.json: officially valid True, radius 2.948529100731733, strict status overlapping, smallest clearance -0.0009880253994418795, largest true overlap area 9.974029703758323e-07

## Observations and failure modes

The tolerance polish continued from the incumbent's penetration depths at a raised area target, followed by a six-decimal grid repair and an official-criterion lattice descent. The target sweep from 0.96e-6 to 0.99e-6 improves the radius monotonically up to 0.985e-6 (2.948528936) and fails at 0.99e-6: after rounding every state is invalid and the repair stalls at 1.0047e-6, because in a jammed packing one grid step cannot lower one contact's area without raising another.

## Next hypothesis

Give flat-edge contacts a lower area target than arc contacts, because six-decimal rounding changes their intersection area by more than the tolerance itself, and let the tolerance hop continue from the current penetration depths instead of restarting from strict feasibility.
