# Integer pose corrections in contact coordinates

The search feeds each [five-center profile](../r14c.md) into a 32-variable
integer problem. For seed 1411 use the 1421 pool in order. For 1412 use
1422. The seed selects a saved pool. There is no subsequent random draw.
The two pools can include the same frames. All body indices start at zero.

## Variables and objective

Subtract body 1's center, rotate to its grid angle and round the relative
poses. Use the profile offsets to price the nearby center choices for
bodies 2, 8, 9 and 11, including the rotation of 9. Freeze those four
positions, the entire pose of 1, the nearest angle of 8 and the selected
angle of 9. This leaves 20 position components and 12 angles. A common
integer translation near the original center is immaterial. The 32 free
coordinates may move by hundreds of grid steps.

Write x for the initial 45-vector of errors rotated back to the reference
frame, D for the map from free grid corrections to reference errors, and
P, C for the pose and center columns of the normalized contact derivative.
Compute all displacements in microunits and microradians. Put the radius
at 0.40 microunits over the independent continuous state. Let b denote
available slacks at that radius and W the diagonal contact stress matrix.
The first 30 components are signed contact allowances in length units.
The last 11 are wall allowances. Define H to be orthogonal projection
onto the complement of the columns of WC.

For integer k, minimize the following proxy locally.

    ‖H [W (b − P(x + Dk)) − μ 1]‖² + ‖S [Vᵀ(x + Dk) − a]‖²

The first two columns of V are the soft pose directions. The last
extracts the relative rotation of 3 and 0. Early calibration on 70
frames showed large nonlinear errors at this nearly parallel contact.
For the wider setting at a smaller enumeration radius of 0.071,
penalizing the fourth modal component gave 5 area passes among 272
screened predictions. Direct twist regularization gave 10 among 149.
These calibration counts informed the design and do not enter the
paired mode comparison. We set a to (170,70,0) and the diagonal
of S to 0.01 divided componentwise by (s,0.65s,0.35).

| Arm | s | μ | Search radius | Node cap per frame |
| --- | ---: | ---: | ---: | ---: |
| near | 160 | 0.009 | 0.086 | 250000 |
| wide | 410 | 0.010 | 0.080 | 190000 |

## Why the linear screens work

Write the proxy as ‖Bk − y‖². FLINT supplies an integer change of
coordinates U using the columns of B rounded at scale 10¹⁰. Compute
QR on **the original real matrix** BU = QT. With k = Uq the variable
part is ‖Tq − Qᵀy‖². The search radius applies to this term alone.
For any fixed suffix of q, let L be the remaining squared radius.
A row of the slack vector with remaining coefficients h can gain at
most √L ‖h‖ by Cauchy–Schwarz. This is the contact pruning test.

Projection changes only the wall rows, by a common center displacement
after undoing W. For the wall allowances u and outward normals n, the
minimum extra radius is the maximum of −λᵀu over probability vectors
with Σ λᵢnᵢ = 0. This follows by duality for the two center variables
and radius. The optimum occurs at a vertex supported by at most three
rows. A center displacement drops out of every such scalar product.
The regression test compares the projected and direct values.

These statements concern the linearized model in exact arithmetic.
Floating-point pruning, the fixed profile and the proxy radius can all
miss solutions. Each search stops at 256 returned assignments per frame,
the node cap, the end of the pool or the wall deadline. A capped output
sets the node counter to its limit, so reported node totals are upper
estimates. A nonlinear polygon test and minimum enclosing circle screen
precede serialization and full scoring. The linear prediction alone
never establishes validity.

## Reproduction

Use the project environment and a C++17 compiler. The optional dependency
for basis changes is isolated from the official scorer environment.
Commands below run from the puzzle root.

```bash
uv pip install --target .cache/r14-geometry --cache-dir .cache/uv python-flint==0.8.0
export PYTHONPATH=.cache/r14-geometry:experiments
.venv/bin/python experiments/r14b/replay.py experiments/runs/r14b_*
.venv/bin/python experiments/r14b/run.py 1411 near --run-id repeat_1411_near
.venv/bin/pytest -q tests/test_r14b.py
```

Replay repeats the per-frame enumeration, locates each saved integer
correction, and compares the complete six-decimal file byte for byte.
For another timed pilot use either seed with either arm and a fresh run ID.
