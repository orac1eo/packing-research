# Round 36 — A partial reflection and a tighter strict certificate

**Two noncongruent packings now certify 2.834 < R* ≤ 2.948680774624.**
The lower bound is unchanged. The upper bound improves by 9.248e-9.
[Opening](leaderboard_r35_end.json) and [closing](leaderboard_r36_end.json)
standings put our independent [round 15 submission](../solutions/round15_official.json)
second of 50, tied with third at **2.948526931599013**. First place
was 2.9485269238856113. The [clean validation](round15_validation.json)
confirmed the score, geometric overlap and SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
No new submission. All starting coordinates were independently generated.

## A. Why two branches have almost equal radii

Use the zero-based labels of [the strict round 12 file](../solutions/round12_continuous.json).
Fix bodies 3, 6 and 8. Reflect the other twelve centers and normals
in the line joining the container center to the center of body 6.
Every wall distance and every distance internal to either group is
preserved in exact arithmetic. Only 36 cross-group pairs need new
separation checks. The [first replay](runs/r36a_switch/result.json)
verified all 105 pairs and the original radius. The decimal witnesses
can differ slightly from the ideal reflection.

We scaled the centers by 1 − 2.49e-9 then solved small contact LPs
independently on each branch. Each retained step decreased the enclosing
radius and had a numerical gap over 1e-12. The final proofs use the
printed decimals and rational support bounds. Each guarantees a
minimum separation of at least 1.996e-12. See [A](runs/r36a_strict/a.json),
[B](runs/r36a_strict/b.json), [certificates](runs/r36a_strict/result.json)
and the [figure](../paper/figures/switch36.pdf).

Connect bodies with distance below 0.0001. These are *near* neighbors
because the witnesses have positive gaps. The [graph checker](r36/graph_certificate.py)
bounds all nonedges using separating axes. For edges it checks two
inner points less than the threshold apart. Each graph has 30 edges.
Only 3–13 is removed and 3–9 added. Their degree multisets agree,
but the sum over edges of the products of endpoint degrees is 583
and 584. This invariant rules out isomorphism and thus congruence.
The reflection alone preserves the old bound. The contraction and
linear steps account for the gain.

## B and C. Integer feasibility

The printed-grid search uses a separate ordering. The new starting
branch corresponds to strict A. The established branch corresponds
to strict B. After alignment, the four relative centers 2, 8, 11 and 9
agree within 5e-10 per coordinate. The angles of 2 and 11 differ by
about 0.142824 radians. See [ordering and diagnostics](runs/r36a_bank/geometry.json).
The scan of 6,283,185 signed angles admitted 569,585 assignments and kept
the lowest-priced 200,000. It fitted a single assignment at each angle.

| Arm | CPU s | Summed wall s | Result |
| --- | ---: | ---: | --- |
| A, geometry and profiles | 144.72 | 27.46 | Two strict certificates and one bank |
| B, control, search and replay | 1242.57 | 1290.20 | 200,000 frames, no valid improvement |
| C, refit and verification | 712.96 | 732.03 | 77,411 frames, best new grid 2.948526950268147 |

B fixed two possible diameter differences in separate trees and
searched 31 integers. With cutoff equal to the incumbent plus 1e-10,
486,837,170 nodes gave 30 complete leaves. Six had smaller radius than
the leader. All 30 failed the area screen. The [uncached replay](runs/r36b_replay/result.json)
at index 9353 reproduced radius 2.9485268982654116. The pinned scorer
rejected pairs 0–4, 3–10 and 6–11. Any repair must move at least one
member of each disjoint pair. The relaxed positive control passed at
2.948527039789744.

C used a narrower displacement scale, three tilt choices, smaller
area padding and a radius cutoff of 2.948526962. Its 310,973,800
nodes yielded 289 leaves with 27 patch passes, counting repeats.
None beat the leading radius. Neither arm hit a tree cap. The fit,
angle restriction and finite residual ball still prevent an exclusion.
[All four retained alternate grids](runs/r36c_validation/result.json)
passed the CLI and have geometric overlap. The best
[file](runs/r36c_s3612/incumbents/0001.json) scored 2.948526950268147,
slightly below the public comparator's 2.948526950912552, above the
accepted incumbent. The two best files differ in score by floating-point
noise. The [plan](round36.md), [commands](r36/README.md) and
[ledger](results.tsv) include controls. Times exclude setup, reporting
and the separate proof replays.

A next test should align the two continuous cores before sampling,
then compare both completions at the same printed core. The switch
suggests looking for compatible reflected subassemblies with different
rounding errors. No claim of optimality follows from these searches.
