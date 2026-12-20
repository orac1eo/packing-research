# Local repair with three or four free poses

All indices start at zero. Let each free body's center coordinates and angle
independently change by up to K integer steps of one millionth. Keep the
other printed poses unchanged. Require true containment at the specified
radius and intersection area at most 10⁻⁶ for each pair of ideal inscribed
4096-vertex polygons. These are local exclusions in an exact mathematical
model. They make no assertion about rounding errors of the floating-point
scorer. The independent round 15 file has true geometric overlap.

**All four rejections are excluded for either triple and their union
at K = 32 and radius 2.9485269238856113 or less.** Each free pose
has 65³ assignments. The unchanged control passes all necessary rows
at radius 2.948526931600. No valid competitor was generated.

## Verification method

The [round 17 proof](../r17c/README.md) gives the necessary wall
inequalities and the reduction to one integer angle difference per
contact. With both bodies free, rotating into the second body's frame
changes the relative center by at most (2 + 2√2)K in microunits.
The two orthogonal projections therefore have absolute value below 5KF,
since their direction vectors have norm at most 1.01F. The calculation
includes the same rotation remainder and residual as in round 17.
With the second body fixed, 1.5KF suffices and no remainder is needed.
We use F = 10⁹. For every angle difference we verify the four corners
of the enlarged rectangle of translations violating the proposed
inequality. Convexity of the superlevel set of intersection area at
fixed angle extends the exclusion to the full rectangle.

Vertex subsets and rotations use the [round 29 inner polygon
argument](../runs/r29b_body/README.md). Near some contacts we also
include both diameter endpoints, a central vertex and vertices near
the extremes of the numerical lens. Vertex selection and gradient
estimation influence only the strength of the cut. Exact integer
clipping certifies every required lower bound.

All wall rows involve at most one free pose, body 7.
First apply the unary inequalities to a domain of (2K + 1)³ poses per
body. For a pair row u(p) + v(q) ≤ b, remove p if u(p) + min v > b
over the surviving q. Do the same in reverse and repeat to convergence.
If domains remain ambiguous, partition one into halves and test both.
A row has at most nine coefficients of magnitude below 10¹⁵. With
K ≤ 32, all projection sums and differences with the row bounds fit
in signed 64-bit arithmetic. A witness only satisfies necessary
conditions. The zero displacement passes every control inequality.

## Run history

The [first](../runs/r31b_covers/run.log) and
[second](../runs/r31b_retry/run.log) attempts failed to certify
contact 3–7 on the control. File timestamps give 0.35 and 0.64 seconds
from manifest to error respectively. Neither attempt saved CPU timing.
The [16-step run](../runs/r31b_joint/result.json) used larger patches
on 3–7 and 3–14 and excluded all twelve cases. The
[first 32-step run](../runs/r31b_wide/result.json) left one relaxation
witness for the four-body repair of seed 3003. Two cuts involving 14
had large allowances. The [tighter run](../runs/r31b_tight/result.json)
expanded the patches at 14–9 and 14–10.
The wider cuts still admitted a relaxation witness for 3003 with
all four poses free. Both triples were excluded on every file at
width 32, as was their union on 3001, 3004 and 3011. For each
successful generation the archived original.txt records the script
before the next revision. The current script also supports a rejection
callback for individual leaves.

## Reproduction

Use new output directories for each run. The direct check reads
the saved 32-step inequalities for 3003. The tests replay the
integer exclusions and verify the unchanged control pose.

```sh
export PYTHONPATH=experiments:experiments/r25:experiments/r17c:experiments/r29
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python experiments/r31b/repair31.py experiments/runs/repeat31tight --width 32
.venv/bin/python experiments/r31b/finish31.py experiments/runs/repeat31finish
.venv/bin/python experiments/r31b/cache31.py experiments/runs/repeat31cache
.venv/bin/pytest -q tests/test_repair31.py
```

The [direct check](../runs/r31b_finish/result.json) reached its
85 CPU second cutoff after 455 nodes and 223 certified leaf exclusions.
It tested individual poses by exact clipping of translated inner
polygons. Its last witness marks where verification stopped. The
[cached follow-up](../runs/r31b_cache/result.json) completed the
four-body case at 32 steps by reusing each exclusion whenever both
incident poses matched. All 1,183 remaining assignments in the
2,365-node tree reduce to just 45 poses of body 3. For each, the
[inner polygons selected by the stored lens marks](../runs/r31b_cache/certificates.json)
certify that the intersection with fixed body 0 has area larger than
1.2096 × 10⁻⁵. The replay test recomputes these 45 lower bounds
and the full search tree.
