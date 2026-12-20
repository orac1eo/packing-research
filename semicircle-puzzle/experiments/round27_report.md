# Round 27 — Complete wall checks at every node

The [declaration](round27.md) fixed the score target and throughput
comparison. The [opening](leaderboard_r27_start.json) and
[closing](leaderboard_r27_end.json) snapshots show second of 50
at 2.948526931599013, tied with third. The leader is at
2.9485269238856113. The local public comparison is 2.948526950912552.
The [independent incumbent](../solutions/round15_official.json)
passes the frozen scorer but has geometric overlap. Its SHA-256 is
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.

## Where the time went

The [first comparison](runs/r27a_benchmark/result.json) measured
17.65, 3.88 and 2.27 seconds for the first three methods.
The [four-way comparison](runs/r27a_packed/result.json) repeated
those methods alongside contiguous propagation of all 85 rows.

| Method | Nodes | Wall seconds | Complete trials per second |
| --- | ---: | ---: | ---: |
| Original ten triples, remaining tests after enumeration | 4,465,053 | 17.313 | 139 |
| Separate bases by angle sign | 4,512,832 | 3.763 | 638 |
| Also test recently violated triples between full checks | 1,047,320 | 2.128 | 1,128 |
| Propagate all 55 wall triples at every step | 958,778 | 1.326 | 1,810 |

The 13.05-fold speedup is the ratio of summed single-thread loop
times over the same 2,401 orientation, tilt and residual-ball trials.
It applies to this particular alternating schedule. Absolute timings
depend on other machine load. Four complete outputs, including the
incumbent, came from the positive control. The remaining trials were
empty. Grid multiset hashes matched for each frame with no truncation.
The [tests](../tests/test_round27.py) also compare both new kernels
with independent enumeration on small dense systems.

## A single omitted constraint

The [diagnostic replay](runs/r27b_walls/README.md) found that none
of the initial ten triples at any of the 510 leaves contained bodies
2 or 4. The balanced triple (0, 2, 6) rejected every leaf. The
largest wall deficit predicted the actual support set on all 510.
Among 263 local area passes, the smallest radius excess was
0.29044037 millionths. The largest observed projection error across
all leaves was 0.00034131 millionths. This diagnostic concerns a
specific finite sample. The original runs saved geometry for 28 leaves,
which matched the replay. Counts include duplicates.

## Fresh searches

Four 178-second pilots used shuffled blocks of previously untested
rotation offsets relative to each frame's round 26 interval. They
tested 709,331 orientation and tilt combinations over 415,660,954
nodes. No individual tree reached its output or node limit. None
produced a full-wall leaf in the chosen residual balls. This is a
negative heuristic result. The [ledger](results.tsv) charges 52.02
CPU seconds for A, 99.21 for B and 711.94 for C. The corresponding
summed times were 52.08, 99.24 and 712.00 wall seconds. All four
retained the incumbent. No new submission.

[Reproduction](r27/README.md) includes compiler and environment
details. The next test will combine full-wall propagation with
the profiled relative-center choices that led to the incumbent.
