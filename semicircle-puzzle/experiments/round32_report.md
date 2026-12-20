# Round 32 — Rotations that preserve the center grid

[Opening](leaderboard_r31_end.json) and [closing](leaderboard_r32_end.json)
scores agree. Our [accepted grid](../solutions/round15_official.json)
ranks second of 50, tied with third at **2.948526931599013**. The
leader scored 2.9485269238856113. The attributed comparator scored
2.948526950912552 locally. The independent round 15 file passed
the [clean audit](round15_validation.json) with true overlap.
All five searches retained SHA-256
3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399.
No submission was sent. The strict bounds remain
2.834 < R* ≤ 2.948680783872.

## A change of angular phase

Write every center in millionths. A quarter turn sends (x,y) to
(−y,x), preserving this integer grid. In contrast, a microradian
angle becomes h + 500000π before reduction to the principal interval.
The number of full turns removed can differ between bodies. This
affects the rounding errors of relative tilts. Every search therefore
starts from the rotated geometry with continuous angles, then rounds
the signed angles separately.

The [input list](runs/r32a_local/manifest.json) contains the incumbent
and nine distinct files from rounds 24, 28 and 30. Files were deduplicated
by hash. All share a contact graph, so this is a test of how the grid
interacts with that graph. No public poses entered the searches.

## Local domain test

[All 40 tests](runs/r32a_local/search.json) failed to produce a joint
assignment at the leading radius. Each pose had 27 choices after
rounding. Pair compatibility used numerical patches and the wall
projections used rational arithmetic. The search visited 689 nodes,
with 541 pair and 91 wall rejections. It found a control assignment
at radius 2.948526931600. This arm took 70.63 CPU and 70.71 wall
seconds. The patch approximation precludes a rigorous exclusion.

## Forty-variable extensions

Each tree fixes body 1 and the increments of two angle differences.
The remaining 40 integers include all 14 other centers. The
[positive test](runs/r32b_control/result.json) recovered the accepted
grid with residual radii 0.099, 0.112 and 0.125 at a relaxed cutoff.
The pilots sweep offsets around each rotated reference, using three
relative tilt settings and balanced triples of wall constraints.

| Rotation | Trees | Nodes | Capped trees | CPU s | Wall s |
| --- | ---: | ---: | ---: | ---: | ---: |
| [0°](runs/r32b_s3201/search.json) | 27,308 | 113,925,713 | 9 | 129.63 | 132.01 |
| [90°](runs/r32b_s3202/search.json) | 26,987 | 111,068,100 | 11 | 130.00 | 132.01 |
| [180°](runs/r32b_s3203/search.json) | 27,524 | 112,864,980 | 15 | 129.75 | 132.01 |
| [270°](runs/r32b_s3204/search.json) | 27,681 | 112,033,159 | 11 | 130.04 | 132.01 |

No tree returned a complete leaf. The 200,000-node cap interrupted
46 trees. Total CPU time including the positive test was 519.69
seconds. Linearization, finite residual balls and time limits prevent
any claim of completeness. The [research contract](../program.md)
closes this phase after two rounds without an improvement.

A future experiment should release body 0 with the failed four-body
repair of round 31. Its near-parallel diameter contact with 3 was
decisive in all 45 residual pose tests. Couple these two angles with
their wall constraints before branching on the remaining bodies.
See [commands](r32/README.md), [plan](round32.md) and [ledger](results.tsv).
