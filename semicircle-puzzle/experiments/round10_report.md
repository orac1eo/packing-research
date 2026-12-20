# Round 10 results

Each arm tested 524,288 phases, including 8192 local perturbations.
All fallback candidates were rescored and independently audited.

| Arm | Best pinned score | Wall / CPU seconds | Outcome |
| --- | ---: | ---: | --- |
| Dense guard, conditional | 2.9485271915046716 | 72.40 / 72.37 | No assignment passed |
| Polygon target, conditional | 2.948527007600558 | 72.33 / 72.19 | One assignment failed the area recheck |
| Polygon target, centered | 2.948527007600558 | 71.64 / 71.50 | No assignment passed |

All three retained their overlapping round-9 fallback. Reducing the
local least-squares error did not improve the objective. The remaining
gap to the leader is 8.37e-8. Next, test a disjoint interval of the
round-9 phase sequence and apply the discrete solver to strict geometry.
No submission was attempted because the retained files were unchanged
and the authenticated environment was unavailable.
