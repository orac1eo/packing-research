# Normal displacements and high residuals

Use an isolated checkout with the round 45 outputs absent and the
[optional FLINT dependency](../r14b/README.md) installed. All radii
are in units of the semicircle radius. One grid step is one millionth
of a length unit or radian. The active graph and the reference frames
come from the independent round 35 packings. The published witness
supplies no input.

## Reproduce

Complete the [geometry](../r45a/README.md) and [translation](../r45b/README.md)
arms separately. The matching replay uses the 15 translation controls.
The search itself needs neither the ranking nor the translation pilot.

```sh
export PYTHONPATH=experiments/r45:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:$PYTHONPATH
.venv/bin/python experiments/r45/calibration45.py
.venv/bin/python experiments/r45/replay45.py
for seed in 4531 4532 4533 4534
do
    .venv/bin/python experiments/r45/tail45.py "$seed" &
done
wait
.venv/bin/pytest -q tests/test_normal45.py
```

Each pilot accepts an alternative output directory through `--out`.
The saved task identifiers are the authoritative timed prefixes.
To inspect the exact launch sources before lint cleanup, run

```sh
for script in calibration45 replay45
do
    patch -s -o ".cache/$script.as-run" "experiments/r45/$script.py" < "experiments/r45/$script.patch"
    sha256sum ".cache/$script.as-run"
done
```

## Measurement

Consider the 30 pairs of the active graph. For each pair give the first
body its own independent copy and translate it along the reference
overlap gradient, after restoring the grid's absolute rotation. A
25-step bisection on the interval from −20 to +20 grid steps finds
the local displacement to the polygon area cap. The interval width
after bisection is about 0.0000012 steps. This assumes monotonicity
within the local contact strip. Tests check shared bodies and both
signs against the full polygons.

Use the measured displacement to evaluate the round 38 quadratic
estimate at the actual mode coordinates. For pair j define e(j) as
the largest absolute discrepancy on the calibration grids of that
branch. Set the search allowance to max(0.005, 0.001 + 1.6 e(j))
steps, with 0.0016 for the six fixed pairs. The batch kernel adds
0.004 to the first pair and 0.00065 to the wall combinations.
These are search heuristics. Each complete layout still faces the
unmodified judge. The centered spread in the diagnostic is a proxy.
The replay computes the QR residual directly and checks actual
recovery through the enumeration kernel.

Seeds 4531 and 4532 use radius 0.084 and trust limit 1,750 on the
original priority ordering. Seeds 4533 and 4534 use radius 0.077 and
trust limit 1,450 on the portion unvisited in the respective round 41
recentered pilots. The two settings have different score targets and
should only be compared at a common target in the replay. The two
branches use distinct pose conventions.
