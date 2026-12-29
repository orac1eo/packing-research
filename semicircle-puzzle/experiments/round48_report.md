# Round 48 — Shifted residual balls and fixed integer support centers

The [opening](leaderboard_r47_end.json) and [closing](leaderboard_r48_end.json)
rankings list the independent [round 40 file](../solutions/round40_official.json)
second of 52, tied with third. Its [accepted](submissions/submission_20261227T163721Z_adf79c98faff.json)
and [pinned](runs/r48a_s4802/validation.json) scores are **2.9485269315990124**.
First place is at 2.9485269238856113. The [audit](runs/r48a_s4802/audit.json)
finds true overlap. All four A and C pilots retained SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
No public coordinates entered the search. McMeekin's
[prior art](../solutions/SOURCES.md) scores 2.948526950912552.
The strict bounds remain 2.834 < R* ≤ 2.948680774624.
No new file qualified for submission.

| Arm | Result | Measured CPU seconds |
| --- | --- | ---: |
| A | All 12 distinct valid outputs matched round 40 C files byte for byte | 1,237.24 |
| B | First 16,521 conditioned proposals produced zero leaves | 206.78 |
| C | Larger central windows produced zero leaves | 1,238.46 |
| D | 8 of 15 controls for one ball, 13 for the union of 30 | 18.45 |

The [ledger](results.tsv) records nine completed runs with 2,700.93
measured CPU seconds. An initial overflow in B has no timing, so the
full 125 CPU second allowance brings the charged total to 2,825.93.
Child verification, compiler subprocesses, reporting and tests are
separate. See the [plan](round48.md).

## A and C. Where do the solutions fall?

[Shift the center](r48/README.md) toward one of the 30 free positive
slacks before the radial projection. Each A task tests all 30 shifts
in balls of radius 0.059 with partial offset eight. C uses the
original center with radii 0.094 and 0.095 and offsets two and three.
A targets 2 × 10⁻¹⁰ below the incumbent. C targets 5 × 10⁻¹⁰ above
the current leader. C uses a different priority block size. It is
not a controlled speed comparison.

| Seed | Tasks | Windows | Nodes | Leaves |
| --- | ---: | ---: | ---: | ---: |
| 4801 | 50,244 | 1,507,320 | 95,891,336 | 0 |
| 4802 | 43,632 | 1,308,960 | 85,122,506 | 103 |
| 4831 | 40,128 | 40,128 | 115,005,778 | 0 |
| 4832 | 26,496 | 26,496 | 156,368,416 | 0 |

None reached a per-task cap. Seed 4831 exceeded the 720-second
allowance by 0.36 seconds in the last block. All 103 hits came from
ranks 4,871 and 8,844, one based. The 12 hashes in the
[deduplicated log](runs/r48a_s4802/grid.jsonl) agree with those in
[round 40](runs/r40c_s4002/grid.jsonl). The solver has small wall
allowances, so a hit can score above its search target.

## B. A lower-dimensional search

[Fix a third integer support](r48b/README.md) along with two anchored
walls. This removes two integer variables and allows individual wall
cuts at a specific circle center. Eight controls passed at both
0.071 and 0.085. The paired 0.085 tests used 22,339 nodes in 29
dimensions and 145,380 in 31 dimensions. One full search hit a leaf
cap. The initial 32-hit limit was too small. The corrected scan
saved the top 80,000 proposals per branch from 3,872,878 hits,
covering 179,200 of 180,000 and 180,000 of 180,000 source cores.
The [pilot](runs/r48b_pilot/result.json) checked 8,321 and 8,200
proposals in 18,981,731 nodes. There were no individual caps.

## D. Is the displacement useful?

For each of 15 controls [replay](runs/r48d_check/result.json) the
same task at the same score, with or without the 30 shifts. The largest
observed change of the physical constraints and mode coordinates was
2.45 × 10⁻¹⁵. On 384 matched tasks, the single centered ball used
3.45 CPU seconds and 49,619 nodes. All shifts together used 6.28
CPU seconds and 1,086,831 nodes. Timing includes matrix construction
and depends on machine contention. No universal speed ratio follows.

Two round 39 layouts remained outside the shifted windows. Across
[435 two-contact displacements](runs/r48d_pairs/result.json), the
first requires a minimum radius 0.05671 for rows 24 and 40. The
second requires 0.06440 for rows 15 and 22. Next test the proposed
two-contact windows directly, complete the remaining support list
and condition on a single anchored wall with two free supports.

All 269 project and upstream tests and the lint checks passed.
