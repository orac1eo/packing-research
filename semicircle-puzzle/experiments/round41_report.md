# Round 41 — A larger local certificate and a faster search

The [opening](leaderboard_r41_start.json) and [closing](leaderboard_r41_end.json)
standings agree. At 16:49 UTC on 27 December 2026 our independent
[round 40 file](../solutions/round40_official.json) scored
**2.9485269315990124**, second of 52, tied with third. The leader
scored **2.9485269238856113**. The [server receipt](submissions/submission_20261227T163721Z_adf79c98faff.json)
identifies our entry. We made no duplicate submission. The public
control by R. McMeekin scores 2.948526950912552 and supplied no poses.
The retained bytes have SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
Every retained file passed the pinned CLI. The [audit](runs/r41c_s4101/audit.json)
finds positive intersection area. The strict interval remains
2.834 < R* ≤ 2.948680774624.

| Arm | Outcome | Best retained score | CPU seconds |
| --- | --- | ---: | ---: |
| A | Excluded relative width seven at the leading radius | Proof only | 262.14 |
| B | 3.07 times the warm search throughput on matched inputs | Benchmark only | 30.09 |
| C | 1,043,520 distinct graph, core and tilt tasks, zero leaves | 2.9485269315990124 | 1,131.28 |
| D | 90 leaves, 24 passing the area screen, none better | 2.9485269315990124 | 440.72 |

The [18 runs](results.tsv) used 1,864.23 recorded CPU seconds.
The [declaration](round41.md) gives the shared budgets. Worker clocks
omit final validation and compiler child time. Each C pilot ran for
297.0–297.4 seconds. D pilot 4112 spent 196.76 seconds against 180
because the last batch included scoring 12 complete grids before the
next deadline check. Other D pilots took 177.9–178.9 seconds.
Arm A's independent replay ran 9.65 seconds over its estimate but stayed
within the aggregate arm budget.

## Which simultaneous changes can be ruled out?

With the angle of body 1 and relative centers 2 and 11 fixed,
two separate circumradius tests leave 112 possibilities each for
centers 0 and 5. The joint inequalities reject 12,467 of the 12,544
combinations before branching. All remaining 77 fail the integer test.
The [independent proof](r41a/README.md) then drops those extra fixed
variables and skips the triangle test. Its largest tree covers
28,325 nodes. All four trees passed integer replay.

In the exact polygon model, no grid at or below the leading radius
lies within seven steps of round 15 in every angle and every center
coordinate relative to the displacement of body 1. For round 40 this
covers seven relative position steps and six angle steps. There is
no restriction on common translation. This is a local lower bound on
the true containing radius with exact polygon areas, subject to those
intervals. The floating-point judge has no certified error bound here.

Larger relative boxes covering absolute changes of widths seven and
four timed out at 44,928 and 14,208 nodes. Retesting relative width
seven at 2.94852693159900 timed out at 27,392 nodes. All three
questions remain open.

## Where did the speedup come from?

The [profile](runs/r41b_profile/result.json) of 2,000 trials in 6.12 s
spent 1.70 s in the enumeration wrapper and 2.99 s in setup, including
0.98 s reducing bases. Profiling counts are inclusive. We formed
poses in batches, shared QR factorizations across adjacent tilts of a
core, combined derivative solves and vectorized deficit tests in C++.

| Timed region | Previous median [range] in s | Batch median [range] in s | Ratio |
| --- | ---: | ---: | ---: |
| Setup through decoded leaves | 2.497 [1.969, 2.866] | 0.812 [0.617, 0.869] | 3.07 |
| Enumeration and language bridge | 0.536 [0.465, 0.628] | 0.274 [0.203, 0.309] | 1.96 |

On an Intel Core i7-10510U with one numerical thread and native
C++17 at -O3, we warmed both implementations and alternated old then
new five times per graph. Each sample sums corresponding repeats on
both graphs. Other jobs ran concurrently. Each implementation saw
159 ordered rows and a positive control per graph, two tilts per row.
The [digests](runs/r41b_compare/result.json) agree on all per-task
counts and all ordered printed leaves, with 540,696 nodes and 16
leaves per 640 tasks. Throughput rose from 256 to 788 tasks per second.
This comparison excludes initialization, compilation, I/O, candidate
evaluation and auditing. It applies to the fixed workload. The kernel
timings exclude decoding but include input checks and foreign calls.

## Did an individual ranking for each tilt help?

The [schedules](runs/r41c_priorities/result.json) rank all six
differences of angles 3 and 0 for 180,000 printed cores per graph.
We shifted the phase center by the mean of the individual quadratic
losses under the round 40 simplex approximation. The last four choices
occupied 38,826 and 38,958 places in the two top 100,000 lists.
These frequencies reflect the heuristic ranking only.

| Branch | C visits | Unique core rows | Unique orientations | Third to sixth tilt |
| --- | ---: | ---: | ---: | ---: |
| Alternate | 539,904 | 140,624 | 133,368 | 269,207 |
| Established | 503,616 | 134,715 | 128,291 | 245,556 |

The two prefixes of length 480,000 are covered completely. There
were 383,417,709 nodes and 224,976 tasks outside the older shortlist.
No full vector survived at the leading target plus 3 × 10⁻¹⁰. The
search is conditional on the bank, residual window, fitted curvature
and displacement limits. The absence of leaves gives no global bound.

## How sensitive was this to the screening thresholds?

All 85,312 D visits revisited C tasks with changed settings at
the incumbent minus 5 × 10⁻¹⁰. Across 175,784,901 nodes there
were no per-tree caps in D or C.

| Seeds | Change | Visits | Leaves | Pass area |
| --- | --- | ---: | ---: | ---: |
| 4111–4112 | Wider, shifted center | 29,632 | 12 | 12 |
| 4113–4114 | Increased pair allowance | 55,680 | 78 | 12 |

The 24 valid visits repeat the same twelve grids. The other 66 had
smaller numerical radii, 42 below the leader. All failed area screening.
The [nearest saved rejection](runs/r41d_s4113/result.json) has radius
2.948526904838364 and peak patch area 1.0002602891240122 × 10⁻⁶.
The frozen judge reports overlaps on (4,10), (9,14) and (12,14).
The next experiment will replay all 66, group actual center sets, test
simultaneous angular repairs, release the centers, then vary the shape
of the search region. See [reproduction instructions](r41/README.md).
