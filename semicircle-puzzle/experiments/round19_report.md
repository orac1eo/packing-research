# Round 19 — Three relative angle choices per orientation

The [opening](leaderboard_r19_start.json) and [closing](leaderboard_r19_end.json)
rank was **2 of 50** on December 20, 2026. The leader scored
2.9485269238856113. Our [accepted grid](../solutions/round15_official.json)
remained at 2.948526931599013, equal in score to third. Its pinned
score is 1.9313539 × 10⁻⁸ below that of the attributed [public
control](../solutions/SOURCES.md). The search used our independent
round 9 B continuous state and round 17 restoration. The candidate
has true overlap and passes the frozen scorer. Every worker retained
the same file, so there was no submission.

| Arm | CPU seconds | Sum of recorded wall seconds | Finding |
| --- | ---: | ---: | --- |
| A, diagnostics | 16.51 | 16.56 | Recovered previous winner at all three search radii |
| B, fixed angle differences | 1664.14 | 1678.02 | 62,045 frames, best 2.948526931599013 |
| C, new bank | 229.43 | 79.21 | 400,074 eligible angles outside the previous bank |
| C, search | ≤ 828.98 charged | 788.58 | 136,032 frames, best 2.948526931599013 |
| D, two-body tests | 11.57 | 11.60 | Estimated the cost of the angle difference on two signed branches |

See the [declaration](round19.md), [driver and controls](r19/README.md),
[diagnostic timings](runs/r19a_model/timing.json) and [ledger](results.tsv).
The initial console inspection indexed a pair tuple incorrectly. The
recorded diagnostic times cover the corrected analyses. The C parent
shell exited with status 143 after the scan and two partial pilots.
The last saved prefixes covered 24,001 and 24,501 angles respectively.
Each interrupted worker is charged 230 CPU seconds, an upper estimate
from its wall interval. The wall column includes only checkpointed work
and continuations. The two continuations used 185-second budgets, skipped
the saved prefixes and counted only 43,836 and 43,694 additional frames.
Uncheckpointed work is excluded from counts. All final files were
independently audited. The ledger retains the interrupted runs separately.

## New information

The [near-parallel pair model](runs/r19d_diagnostic/README.md)
integrates the positive part of a linear function over the length
shared by the two diameters. It explains why the signed difference
of two grid angles matters. With one difference fixed, we can solve
a 31-dimensional integer system. The three alternatives share a
factorization. This is a heuristic search, with no claim of exclusion.

| Search | Nodes | Relaxed leaves | After quadratic and wall tests | Improvements |
| --- | ---: | ---: | ---: | ---: |
| B | 1,823,221,688 | 26,497 | 12 | 0 |
| C | 217,689,685 | 19 | 0 | 0 |

All 12 surviving B trials failed the radius test. In a separate
[control](runs/r19a_model/supports.json), 12 local passes in the old
winning frame all kept center 5 unchanged, even with cutoffs up to
2.948526985. The other two support centers, 2 and 11, are fixed in
that frame. The 160,000 additional C angles were disjoint from the
old 200,000. Of these, 723 had adjusted costs below the old cutoff.
No frame reached the output or node cap. Timing and strong differences
between the two lists preclude interpreting the table as a controlled
comparison of success probabilities.

The [inverse of the fixed contact block](r19/transfer.py) suggests
moving bodies 2, 9 and 11 together along a direction dominated by
slack at (1,11). The [predicted changes](runs/r19a_model/transfer.txt)
extend beyond the two-step box used in both banks. This motivates a
separate search of only those omitted offsets.
