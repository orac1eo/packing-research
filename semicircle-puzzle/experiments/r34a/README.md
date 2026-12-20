# Signed tilt bounds for bodies 0 and 3

For each [round 26](../r26/README.md) grid we use its original
translation coefficients a, b and sum of angle coefficients c + e.
The [scan](../runs/r34a_slopes/result.json) varies the angle coefficient
of body 0 over −0.95 to 0.65 in steps of 0.05 plus the original c,
all scaled by F = 10⁹. For a slope s and signed angular increment
difference h = Δθ₀ − Δθ₃ in microradians the necessary row becomes

    a(Δx₀ − Δx₃) + b(Δy₀ − Δy₃) + (c+e)Δθ₃ ≤ rhs(s) − s h.

Center increments are in millionths. Both bodies may move by up to
seven steps per coordinate. Translation invariance also permits
subtracting one common center increment, provided the relative
displacements between these bodies stay within the certified range.

Each row passes the [round 33](../r33a/README.md) two-triangle
certificate for every integer h from −14 to 14. We bisect to find a
useful right hand side, then repeat the exact check on the selected
value. The stored minimum bounds twice the area from below in units
of 10⁻⁵² at every required corner. The method tests the mathematical
4096-vertex polygon model.

For each h we retain a row minimizing the right hand side. The union
of these rows is saved under `cases`. All 136 scanned rows are saved
under `scan`. The new bound is strictly tighter than the original
round 26 inequality at all 116 combinations of frame and h. The table
reports the reduction in the right hand side divided by F.

| Frame | Retained | h = −14 | h = 14 | Minimum reduction |
| --- | ---: | ---: | ---: | ---: |
| 0 | 17 | 6.027899 | 8.149731 | 0.017382 |
| 172 | 18 | 7.294639 | 6.842934 | 0.000737 |
| 229 | 17 | 7.296751 | 6.844935 | 0.000737 |
| 345 | 17 | 7.500931 | 6.648654 | 0.000742 |

Generation and verification took 16.18 CPU seconds and 16.22 wall
seconds. These inequalities alone imply no candidate or exclusion.
Use a fresh output directory for reproduction. The regression test
checks the archived rows, including all signed envelope values.

```sh
export PYTHONPATH=experiments:experiments/r25:experiments/r17c:experiments/r29:experiments/r31b
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python experiments/r34a/tilt34.py experiments/runs/repeat34slopes
.venv/bin/pytest -q tests/test_tilt34.py
```
