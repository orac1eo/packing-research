# Round 7 results

| Arm | Best pinned radius | Search wall / CPU seconds | Outcome |
| --- | ---: | ---: | --- |
| A | 2.948681719192283 | 58.72 / 58.67 | Strict improvement from archived random seed 44 |
| B | 2.9486405971025813 | 74.15 / 74.16 | Unchanged input from the rank-6 continuation |
| C | 2.948528357075777 | 300.00 / 299.88 | Improved competition file with geometric overlap |
| D | Lower bound above 2.7708 | Analytic | Outer annulus argument in paper/annulus.tex |

Arm A improved the round-4 strict construction by 0.00000983089185036.
The smallest independent clearance is positive at 4.130814387939357e-9.
All nine incumbents passed the CLI and independent audits. The three
smallest positive margin stages failed to yield a feasible grid phase,
and the zero-margin run moved to a worse local minimum.

B and C used the same reduced polygons, area derivatives, elastic
linear programs and deterministic rigid-motion grid. A support strip
retains vertices on each possible intersecting edge. Tests compare the
result with the original 4096-point polygons. The full judge is unchanged.
The final B iterate still exceeded the search cap, and its 16,777,216 grid
proposals all failed the linear screen. The failed run remains available.
C reached a continuous radius of 2.9485274472984373. That unrounded
iterate exceeds the conservative search cap slightly. The grid search
checked 1,638,400 proposals and retained three improvements. Its best
file has a largest official intersection of 9.951789130248001e-7.
A dense independent calculation brackets the largest true area between
9.963012436873446e-7 and 9.963078120697833e-7.

The new file improves our last accepted score by about 1.887e-7. It is
1.4062e-6 above the attributed public control and 1.4332e-6 above the
leader on December 20. The candidate is locally validated. No submission
was made during this round because the credential variable was unavailable.

The two grid scripts share the lint-only patch in
runs/r7b_contacts/runner_as_executed.patch. Apply it with patch -p1 in a
disposable copy before replaying the original manifest commands to restore
the executed bytes of r7_contacts.py. Use fresh output directories.
The next comparison will jointly solve active contact constraints and
test discrete repairs of multiple poses before final rounding.
