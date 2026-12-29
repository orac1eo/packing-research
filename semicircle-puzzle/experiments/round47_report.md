# Round 47 — Two rescued angular assignments and new support schedules

The [start](leaderboard_r46_end.json) and [close](leaderboard_r47_end.json)
place the independent [round 40 grid](../solutions/round40_official.json)
second of 52 at **2.9485269315990124**, tied with third. The first
entry is 2.9485269238856113. The latest [receipt](submissions/submission_20261227T163721Z_adf79c98faff.json)
is unchanged. The four main pilots retained SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
The [CLI](runs/r47a_s4701/validation.json) passed and the
[independent audit](runs/r47a_s4701/audit.json) found positive-area
overlaps. No new submission qualified. R. McMeekin's
[reference](../solutions/SOURCES.md) at 2.948526950912552 was used
only for comparison. Strict bounds remain 2.834 < R* ≤ 2.948680774624.

| Arm | Result | CPU seconds |
| --- | --- | ---: |
| A | Checked the full pair of zero-tilt support lists on both branches | 955.86 |
| B | Two additional physical cores, zero complete layouts | 84.73 |
| C | New distinct print at 2.9529378408675164 | 774.14 |
| D | Checked another 216,816 disjoint task identifiers | 829.19 |

The [15 runs](results.tsv) used 2,643.92 measured CPU seconds.
Verification subprocesses, compiler costs and tests are separate.
The design calculation took 132.31 CPU seconds, exceeding the
60-second estimate. With the final count at 1.90 seconds, both fit
the [140-second shared diagnostic allocation](round47.md).

## A and D. Which combinations did the new windows test?

[Visit reconstruction](r47/README.md) checked unique integer keys
and disjointness within each chart. A used ball radius 0.081 and
initial offset eight. D used 0.075 and offset three.

| Branch | Narrow band | Broad only | Later tilts | D | Outside all compared schedules |
| --- | ---: | ---: | ---: | ---: | ---: |
| Alternate | 25,000 | 3,720 | 16,016 | 114,720 | 3,443 |
| Established | 25,000 | 3,763 | 9,445 | 102,096 | 3,275 |

The 299,760 visits used 153,919,016 nodes. No individual cap was
reached and there was no complete vector. Of these tasks, 271,029
were outside the seven older wide pilot lists. Just 6,718 were outside
the [larger historical union](runs/r47d_visits/result.json), which
includes the original small-ball searches. The latter searches
visited identifiers accounting for 97.8160% and 97.5732% of the
[estimated fixed-center volumes](runs/r47a_design/result.json).
These percentages do not measure actual lattice coverage.

## B. A real gap in the angle 8 correction

The [independent angular sweep](r47b/README.md) found two physical
keys in the projected round 43 banks requiring shifts beyond three
microradians. Feasible shifts were +15 through +20 and +10 through
+15. Full polygon checks confirmed all six fixed contacts after
correction. Neither 180,000-key main bank gained a key. Testing the
two keys in both charts at six tilts and two ball radii up to 0.11
used 727,163 nodes, with no cap and no complete vector in 48 tests.

## C. Moving a connected group

[Group initialization](r47c/README.md) preserved connected subsets
during the first projection steps, then released all bodies. Of 2,002
paired starts, 126 pairs received full fits. Both members of 123
pairs passed the numerical clearance test. Rigid starts kept 371
of 393 donor edges and free starts kept 365. The 62 distinct signatures
included 40 absent from earlier survivors. Neither arm met the target.

Seed 4722 trials 946 and 967 reached continuous clearance fits at
2.953084519428787 and 2.953084519428784. The [free](runs/r47c_check/free.validation.json)
and [rigid](runs/r47c_check/rigid.validation.json) prints scored
2.9529378408675164 and 2.952937969179398 with true overlap.
Reflecting 5, 11 and 12 matched the two fits after relabeling and
rotation to 6.32 × 10⁻⁸. The rigid fit differs from the round 45
graph in two pair replacements incident to body 6.

All 266 project and upstream tests passed in the locked environment.
The full lint check passed.

## Decision

Check whether moving the residual window toward individual contacts
captures solutions missed inside the most promising cores. Compare
those searches to wider central windows and a direct discrete support
experiment. Retain the independent round 40 file until a better original
file passes all checks.
