# Round 51 — Intersecting feasible wall arcs

The [opening](leaderboard_r50_end.json) and [closing](leaderboard_r51_end.json)
snapshots put the independent [round 40 file](../solutions/round40_official.json)
second of 52 at **2.9485269315990124**, tied with third. First place
has 2.9485269238856113. The [receipt](submissions/submission_20261227T163721Z_adf79c98faff.json)
and [pinned validation](runs/r51d_s5131/validation.json) agree.
The [audit](runs/r51d_s5131/audit.json) finds actual overlap. The
largest official polygon area is 9.999051542607028 × 10⁻⁷. All ten
pilots that retained a grid kept SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
The [public comparison](../solutions/SOURCES.md) at 2.948526950912552
provided no coordinates. No new file qualified for submission.
The strict bounds remain 2.834 < R* ≤ 2.948680774624.

| Arm | Finding | Process CPU seconds |
| --- | --- | ---: |
| A | 10,224 additional two-fixed tasks and zero complete grids | 69.37 |
| B | 15 control supports recovered and 48 paired checks matched | 8.86 |
| C | 274,432 new scan visits and 2,713,216 one-fixed support pairs | 1,898.73 |
| D | 251,242 conditional sections and zero complete grids | 861.93 |

The sixteen [ledger entries](results.tsv) measured 2,838.89 CPU
seconds. Child compilation, validation, reporting and the full suite
are separate. The [declaration](round51.md) specified timing limits.
All 281 project and upstream tests passed, as did lint.

## A and B. Measuring the numerical margin

Extending the high endpoint to 1.3 × 10⁻¹² above the public score
with a width of 0.85 × 10⁻¹² overlaps the prior scan by design.
Both 180,000-core banks were rescanned. Seeds 5101 and 5102
used the 29-variable solver with radius 0.115 and partial
offset 14. They closed 24,987,898 nodes with 0 caps.
The two-fixed replay used the combined width of 2.8 × 10⁻¹² and
recovered all eight reference supports, including the round 50 miss.
The seven one-fixed supports all appeared at their own scores in the
2 × 10⁻¹² band. These are geometry checks on historical controls.

## B. Does the arc intersection match the nested scan?

The [algorithm](r51/README.md) projects each compatible integer
wall point to a short interval along the common fixed support
circle. A sweep of two sorted interval lists replaces repeated
enumeration of the second wall. The final support equations are
checked at the interpolated root. The [paired comparison](runs/r51b_join/result.json)
used 12 cores from each chart at each width. The sorted sets of
three wall identifiers and four integer coordinates matched in
all 48 comparisons.

| Physical width | Support pairs | Nested CPU seconds | Join CPU seconds |
| --- | ---: | ---: | ---: |
| 2 × 10⁻¹² | 226 | 0.91390 | 0.03139 |
| 3.5 × 10⁻¹⁰ | 39,592 | 0.90145 | 0.09123 |

These measurements include Python call overhead for the two
implementations. Sorting for comparison, likelihood ranking and
27-variable completion are outside these timings.

## C and D. How many pairs lead to a grid?

Search even and odd indices separately on each chart with a
580-second elapsed budget. The C manifests carry the partition
identifier in `seed_number`. D uses the corresponding seed plus 10
and a 205-second first pass followed by a 78-second continuation per seed.
Each continuation records its own remaining count against the original
list. The table uses the combined, independently checked prefixes. The scan includes at most 0.8 step
of translation and 256 steps per free center coordinate. Each
physical pair generates six possible tilts before ranking.

| C seed | Chart | Parity | Cores scanned | Pairs | Cores in saved list | D tasks | D nodes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,121 | 0 | 0 | 68,608 | 682,290 | 13,231 | 63,363 | 2,704,505 |
| 5,122 | 0 | 1 | 69,120 | 688,422 | 13,252 | 62,450 | 2,578,228 |
| 5,123 | 1 | 0 | 68,096 | 668,903 | 13,227 | 62,850 | 2,562,104 |
| 5,124 | 1 | 1 | 68,608 | 673,601 | 13,242 | 62,579 | 2,582,064 |

The [retrospective check](runs/r51b_replay/result.json) rejoined and
decoded all seven historical one-fixed grids with the D settings.
The within-core ranks at their measured radii were [1, 1, 1, 1, 3, 1, 1].
Matching allows translation and the separately repaired angle of body
8. Of 260,000 saved proposals, just 340 match the older R49 lists
by core, tilt, support identities and integer positions. This is an
identity test on the saved lists before the D time limit.

The scan left 85,568 cores unvisited. Of 260,000 saved
sections, 92,413 have physical support radius below the leader.
[Independent reconstruction](r51/verify51.py) gave a maximum support
residual of 1.956e-08 grid steps. It also verified the exact prefixes
of all four searches. Of 251,242 visited sections, 89,314 have
physical support radius below the leader. There were 0 individual
caps and 8,758 unvisited saved rows.

The rest of the packing must still fit. The selected supports
are only a necessary part of feasibility in the chosen charts.
The negative result pertains to this ranking, restricted support
bands, and heuristic residual and prefix cuts. It is not a proof
about the remaining integer grids or the global optimum.

## Next experiment

Separate losses due to ranking from losses due to the completion
cuts. Insert held-out historical controls into unrelated core banks
at their own score, hide the wall assignments, and measure the
first rank at which the correct tilt and both integer centers return.
For missed controls compare a wider translation bound to a relaxed
partial norm cutoff on the same rows. Archive the unresolved
prefixes before expanding the tested radius interval.
