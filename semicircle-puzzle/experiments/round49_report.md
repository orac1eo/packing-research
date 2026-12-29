# Round 49 — Two displaced slacks and 27-dimensional sections

At the [start](leaderboard_r48_end.json) and [close](leaderboard_r49_end.json),
the independent [round 40 file](../solutions/round40_official.json) is
second of 52 at **2.9485269315990124**, tied with third and 7.7134 ×
10⁻⁹ above first. The [accepted score](submissions/submission_20261227T163721Z_adf79c98faff.json)
and [pinned score](runs/r49b_s4911/validation.json) agree. The
[audit](runs/r49b_s4911/audit.json) finds positive intersection area.
All four A and B runs kept the same SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
No new submission qualified. The [McMeekin comparison](../solutions/SOURCES.md)
at 2.948526950912552 supplied no coordinates. Strict bounds remain
2.834 < R* ≤ 2.948680774624.

| Arm | Result | Measured CPU seconds |
| --- | --- | ---: |
| A | 3,713,595 two-contact windows, zero complete vectors | 905.66 |
| B | 110,979 more 29-dimensional sections, zero complete vectors | 901.74 |
| C | 47,200 new 27-dimensional sections, zero complete vectors | 434.24 |
| D | Replayed 15 grids and reconstructed both proposal complements | 30.50 |

The ten [ledger](results.tsv) entries consumed 2,272.14 measured
process CPU seconds. Compiler subprocesses, verification and test
runs are separate. The [declaration](round49.md) fixes the budgets.

## A and D. Can two slacks be large at once?

For each [pair of movable contacts](r49/README.md) redistribute
two increments of 0.0325, with a uniform compensating decrement
across all 30 movable contacts. This produces 435 shifts per core
and tilt. The radius was 0.0605 with partial norm offset five.
The target was 1.5 × 10⁻¹⁰ below the incumbent. Seeds 4901 and 4902
visited 4,360 and 4,177 tasks in 87,352,925 and 85,644,021 nodes.
No task hit a cap.

At each control's own score plus 10⁻⁹ the [production setting](runs/r49d_recovery/result.json)
matched 13 of 15 grids. This is the same count as the single-contact
test. Changing the [offset to eight](runs/r49d_offsets/result.json)
gave 14 matches at 0.059 and 0.0605 and 15 at 0.0645.
The result separates two ways to lose a grid. A partial norm test
can remove an otherwise short vector before the final radius test.

## B and D. How many two-fixed sections remain?

Both offsets eight and 17 recovered all eight controls at 0.094.
The smaller offset cut the combined node count from 53,472 to
36,857. Seeds 4911 and 4912 checked 56,768 and 54,211 further
proposals, consuming 26,263,733 and 25,071,663 nodes. There were
no individual caps. The [partition](runs/r49d_partition/result.json)
shows that 127,500 of 160,000 proposals were visited across rounds
48 and 49. There are 14,911 and 17,589 unvisited rows respectively.

## C. Can two free centers be fixed together?

The [one-fixed method](r49c/README.md) estimates the covariance
between the tangent displacements of the two free centers. At their
measured scores all seven controls ranked within the first 39
proposals for their own core. Locking both integer centers gives
27 variables. At 0.085, the full and conditioned solvers retrieved
all seven controls. Node counts fell from 194,825 to 6,592 per
set of seven known assignments. At 0.071 both recovered six.
This comparison excludes the cost of guessing the two centers.

The timed scan reached the first 537 cores of each 180,000-row
bank and found 1,942,104 physical support pairs. The top 80,000
proposals per branch were saved. The pilot attempted 24,160 and
23,040 rows, closing 3,183,292 nodes without an individual cap.

The combined round 49 and 50 clean test run passed 278 tests
including the pinned upstream suite. Lint passed. Next finish both
saved proposal lists and test narrow physical bands without a
ranking cutoff on the third wall.
