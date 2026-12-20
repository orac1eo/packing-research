# Round 8 results

Each arm jointly optimized 30 polygon intersections and 11 outer supports,
then searched 2,097,152 deterministic rigid phases with a bounded discrete
solver. Half of the phases used eight poses per body, half used 27.

| Arm | Last continuous radius | Best pinned JSON | Wall / CPU seconds |
| --- | ---: | ---: | ---: |
| A, seed 44 | 2.948532601139714 | 2.948528357075777 (fallback) | 227.51 / 226.36 |
| B, original graph | 2.9485266929872074 | 2.9485273744933918 | 228.26 / 227.37 |

A reached the iteration limit and its final continuous radius already
exceeded the fallback. No feasible improvement was found. On B, the two
choice sets produced six and 74 feasible assignments under the linearized
constraints. All seven improving files passed the pinned CLI and independent
audit. The last improvement used 27 options and phase 191309. Its largest
pinned polygon intersection is 9.994482877425703e-7. The true area bracket
reaches 9.995912412555643e-7, so it has geometric overlap.

The best result is 4.2358084e-7 above the attributed witness and 4.5060778e-7
above the public leader. This is a local score. The environment variable
for authenticated submission was unavailable. Round 9 will vary angle
representations and compare a dense guard band with a polygon-only cap.

Use the manifest commands in a clean copy. Before replay, apply
`experiments/runs/r8a_joint/runner_as_executed.patch` with `patch -p1`
to restore the exact round-8 driver. Round 9 added optional grid and
area-target arguments with the old defaults. Use fresh run IDs.
