# Arm C predeclaration

Round 44 C tests whether a finite selection of 15 poses with template
reuse can yield a new polished fingerprint and near-neighbor graph
below radius 2.948981. Compare with a matched control preserving all
template labels. Use 4421 on strict A and 4422 on strict B. Each pilot
has one thread, one process, at most 300 wall seconds. Up to 150 CPU
seconds total cover diagnostics, validation, and controls.

Use 144 evenly spaced rotations of each template and its reflection.
Start each pair with the same partly randomized 15 vertices. Exchange
one at a time to reduce total squared penetration for at most 12 sweeps.
Relax all poses if the selected vertices form an independent set with
conflicts defined by penetration above 0.32. Polish a diverse pool of
24 and near-record starts. Keep all polished diagnostics. Compare
sorted centroid distances and contact graphs at threshold 0.0001
to both reference files. Use gaps above 0.002 in sorted centroid
distances as a screen for materially different layouts. Select for
rounding the smallest numerical enclosing radius with minimum clearance
at least -0.000001 per treatment, and separately the best materially
different reuse layout from actual repeated templates. Score each
retained printed candidate by the pinned CLI and check it independently.
The numerical diagnostics carry no certified geometric claim.
