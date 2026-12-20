# Round 19 D — A grid penalty from two nearly parallel diameters

The tilt of a pair of diameters after rounding is highly constrained.
The two signed branches of the angle difference have different offsets
because π is not an integer number of microradians. Treating the
relative twist as a continuous soft variable understates its cost.

For either active pair (0,3) or (8,9), use the frame with the first
normal on the positive x axis. Let (u × 10⁻⁶, v) be the second center
relative to the first, with −1 < v < 0, and let φ be the difference
of angles (second minus first) reduced modulo 2π about π and expressed
in microradians. Drop the curvature at the tips and use the linear
small-angle slope. The overlap area in millionths is then

    integral from −1 to 1+v of max(0, u − φ(y − v)) dy.

At unit area set W = 2 + v. The threshold on u is

    1/W − φv/2                       when |φ|W² ≤ 2,
    sqrt(2φ) − φ(1+v)                otherwise for φ > 0,
    sqrt(−2φ) + φ                    otherwise for φ < 0.

The first case is a trapezoid of width W. In the second and third
cases the area is a triangle of height sqrt(2|φ|). This approximation
can screen leaves before polygon evaluation. On 31 tangential offsets
within 0.001 of each restored value and six relative tilts at each
offset, the maximum absolute difference from the polygon area cutoff,
divided by the first polygon's interior boundary length, was below
3.44 × 10⁻⁸ microunits across 372 cases. This is an empirical check.

For (0,3) we independently solved the polygon threshold by scalar root
finding. At the restored round 17 reference, the cost above the
linear prediction depends on which grid phase is available. Units
are microradians for angles and microunits for the other columns.
The weighted column uses the fitted contact stress, so it is a
first-order proxy for radius cost.

| Signed difference | Relative tilt | Excess | Weighted |
| --- | ---: | ---: | ---: |
| Negative | −0.346410 | 0.054336 | 0.004698 |
| Negative | 0.653590 | 0.004881 | 0.000422 |
| Negative | 1.653590 | 0.121454 | 0.010500 |
| Positive | −0.653590 | 0.069528 | 0.006011 |
| Positive | 0.346410 | 0.020073 | 0.001735 |
| Positive | 1.346410 | 0.056088 | 0.004849 |

Adding the tabulated excess to the two-mode quadratic prediction gave
signed errors from −0.002707 to +0.0000062 microunits at 180 isolated
thresholds covering the 30 round 17 test displacements. These results
suggest separate penalties on the discrete branches, or a more precise
wedge check at each leaf. For (8,9) the dependence on the tilt of 8
is weak to first order. Using the nearest relative tilt to the angle
of 9 could save up to 0.002 weighted microunits at the extremes of the
tested offsets. Neither comparison establishes a gain on a full grid.
No competition candidate was generated.

## Replay

Run from the puzzle directory. The logs include process times before
and after imports. The summed process cost including startup was
11.57 CPU seconds and 11.60 elapsed seconds.

```bash
export PYTHONPATH=experiments
for script in rows tilt restored cross wedge
do
    .venv/bin/python "experiments/runs/r19d_diagnostic/$script.py"
done
```
