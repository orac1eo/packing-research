# Round 46 — Numerical symmetry and order-dependent pruning

**Second of 52** at both the [start](leaderboard_r45_end.json) and
[close](leaderboard_r46_end.json). The accepted [round 40 file](../solutions/round40_official.json)
has pinned and server radius **2.9485269315990124**, tied with third,
7.7134 × 10⁻⁹ above first. The latest [receipt](submissions/submission_20261227T163721Z_adf79c98faff.json)
still applies. There was no improved submission. The four integer
pilots retained SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
The [CLI](runs/r46d_s4631/validation.json) and [audit](runs/r46d_s4631/audit.json)
agree. The geometry has positive area intersections. The public
[comparison](../solutions/SOURCES.md) at 2.948526950912552 supplied
no input poses. Strict bounds remain 2.834 < R* ≤ 2.948680774624.

| Arm | Main result | CPU seconds |
| --- | --- | ---: |
| A | An alternate 28-contact fit related by a partial reflection | 952.37 |
| B | Discrete ranking improved the eight controls with two fixed supports | 222.25 |
| C | A partial norm test kept all wide control matches at offset eight | 163.22 |
| D | 139,776 tasks, 552,601,575 nodes, no surviving vector | 1,774.28 |

The [21 runs](results.tsv) used 3,112.12 CPU seconds. Timers cover
the measured routines. Full tests, external validation and compiler
subprocesses are separate. See the [declaration](round46.md).

## A. Four parents and the 28-contact partner

Across [3,071 matched trials](r46a/README.md), collective changes
opened more opposed groups in 2,223 trials and lowered penalty radii
in 1,452. Of 242 subsequent fits, 241 had positive numerical clearance.
Among 132 signatures distinct from the five parents, 129 were absent
from the 55 earlier survivors. No distinct fit met the 0.0005 target.

The [single](runs/r46a_check/single.validation.json) and
[collective](runs/r46a_check/collective.validation.json) prints scored
2.950375271851005 and 2.954215568571571. Both overlap. The better fit
came from seed 4602, trial 732, alignment 257. Its numerical clearance
fit reached 2.950524598036359, within 2 × 10⁻¹³ of the round 45 fit.
[Reflecting](runs/r46a_switch/result.json) bodies 5, 11 and 12, then
applying a common rotation and swapping labels 11 and 12, matched
centers and normals to 1.67 × 10⁻⁷. This is numerical evidence of
the same mechanism on a second contact family.

## B. Which support triples are worth prioritizing?

[The support experiment](r46b/README.md) found 20 balanced triples
with two fixed supports and 35 with one on each branch. Of 15
controls, eight had two fixed and seven had one. The physical sweep
recovered the relevant integer support points on all 15. On the
two-fixed controls the narrow score band improved every rank,
moving the median from 769 to 543 among 8,192 keys. On the one-fixed
controls it helped only two. The broad band helped none of the
two-fixed controls.

Approximately 61% of the model's fitted radius density involves
one fixed support. On 144 cores the narrow two-fixed test had 63
misses with center motion limited to 0.75 steps. Four also missed
the one-fixed sweep. The center cap alone ruled out all four.
Use the bands for scheduling. Dropping keys based on this test
would be unjustified. The initial controls exceeded the 42 CPU
second estimate at 97.78, within the 650-second allocation.
The center check was repeated after a lint correction.

## C. Does the order of the variables matter?

The [comparison](r46/README.md) sorted and hashed decoded integer
solutions. All 14 uncapped controls agreed. One case reached the
512-vector output limit. On 960 bank tasks per branch, reducing
the dual basis and reversing it changed CPU time from 27.26 to
32.71 seconds on the alternate branch and from 19.26 to 15.73 on
the established one. Neither achieved the projected 1.5-fold
speedup. Use the faster measured order per branch in D.

For a separate diagnostic, cap the squared norm at depth j by the
fraction min(1, (j + d) / 31) of the full squared limit. Measurements
on 768 disjoint tasks after common factorization gave

| Offset d | Nodes | Kernel CPU seconds | Wide controls | Narrow controls |
| ---: | ---: | ---: | ---: | ---: |
| No cap | 6,977,891 | 13.89 | 15/15 | 14/15 |
| 12 | 4,862,422 | 8.91 | Unmeasured | Unmeasured |
| 8 | 2,892,561 | 4.46 | 15/15 | 14/15 |
| 4 | 1,153,709 | 2.24 | 14/15 | 12/15 |

Control counts use [direct replay](runs/r46c_actual/result.json)
at the corresponding score plus 10⁻⁹ and include the projected
radial expansion. The 768 bank tasks produced no leaves at any
setting. Small samples cannot certify the safety of an early cut.

## D. Fixed budgets in wide windows

The pilots used the full norm at all depths. The two leading pilots
used a ball of 0.085 near the leader, and the two trailing pilots
used 0.075 just below the incumbent, skipping round 45 D identifiers.

| Seed | Branch | Order | Tasks | Nodes |
| --- | --- | --- | ---: | ---: |
| 4631 | Alternate | Primal | 19,584 | 182,001,335 |
| 4632 | Established | Reversed dual | 18,816 | 187,870,213 |
| 4633 | Alternate | Primal | 53,568 | 94,819,381 |
| 4634 | Established | Reversed dual | 47,808 | 87,910,646 |

No per-task caps were reached. Seed 4632 exceeded the 600-second
allowance by 2.89 seconds on its final batch. The clean replay
passed 254 project and upstream tests. Ruff passed after the
recorded cleanup. Next test the two discrete schedules, move
groups collectively between the mirror families, and measure the
effect of leaving angle 8 out of the integer search.
