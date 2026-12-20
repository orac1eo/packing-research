# Round 11 and final checks

Each arm searched 1,048,576 phases beginning at index 2,097,152. All
retained candidates passed the pinned scorer and a dense independent audit.

| Arm | Best pinned radius | Wall / CPU seconds | Outcome |
| --- | ---: | ---: | --- |
| A, strict | 2.9486813439337256 | 123.41 / 122.85 | Four improvements from seed 44 |
| B, polygon | 2.948527007600558 | 116.48 / 115.87 | No feasible new assignment |
| C, guarded | 2.9485271915046716 | 114.40 / 113.63 | Two assignments had worse radii |

A checked both limiting slopes of parallel contacts. The best result
at phase 2390899 has numerical minimum clearance 2.1169674684059453e-9
and independent enclosing radius 2.9486813439337483. Its positive
clearance is numerical evidence. There is no interval certificate.

The primary score plateaued in rounds 10 and 11. The round-9 B score
is 8.371494653047762e-8 above the leader and 5.66880058450181e-8 above
the public witness. These comparisons use a fresh December 20 leaderboard
read at 10:27 UTC. The last accepted result still ranks 14 of 50. The
new best would fall between fourth and fifth on that snapshot if accepted
at its local score. No new ranking or acceptance is claimed.

Fourteen searches in rounds 7 through 11 took 1850.03 aggregate wall
seconds and 1844.20 CPU seconds. The wall sum counts parallel searches
separately. The final locked environment reproduced the three files,
the public control and baseline in final_validation.json. All 84 tests
passed. The hashes in UPSTREAM.md match. Ruff passed. The compiled
manuscript includes an outer annulus proof that excludes the elementary
area lower bound.

The submission runner found five independently generated, distinct,
verified candidates improving the last accepted score. The environment
lacked PARADIGM_PUZZLES_API_KEY. It sent no authenticated request, so
there is no new submission identifier. The runner checks server validation,
cooldown and prior receipts before sending the best accepted improvement.

A future round could vary contact structure before tightening area
constraints. Additional rounding trials on these same structures have
not closed the remaining geometric gap.
