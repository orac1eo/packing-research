# Round 25 A — Local exclusions around the rejected grids

In the ideal model no grid within three steps of any of the three
representatives has both pairwise polygon intersection area at most
10⁻⁶ and half-disk containment radius at most 2.9485269238856113.
Each box permits all 45 coordinates to vary by up to three units of
10⁻⁶, with angles measured in radians. The six files in each family
share every center and differ from the representative by at most one
angular step per body. Thus every width-two box around any of the
18 files is covered. The proof gives no error bounds for floating-point
scoring. No new candidate was generated.

| Grid | Search nodes | Replay nodes | Relaxation feasible |
| --- | ---: | ---: | --- |
| 172 | 46,725 | 46,725 | No |
| 229 | 78,677 | 78,677 | No |
| 345 | 29,957 | 29,957 | No |
| Round 15 at 2.948526931600 | 16 | 80 | Yes |

The [inputs](manifest.json) come from the independent round 24 search
and the accepted round 15 control. The representatives have suffix
`_0_0.json`. We recompute the polygon gradients at each representative
and use that grid's numerical enclosing center to propose the eleven
wall directions. The [round 17 proof](../../r17c/README.md) applies to
these directions after rational verification. Both runs checked all
30 contact inequalities per grid, including the full range of angle 8.
The smallest certified corner area exceeded 1.0000019 × 10⁻⁶.
Angle 8 drops out of every resulting integer row. The control's zero
displacement satisfies every row.

The checker verifies integral coefficients and caps of magnitude at
most 10¹⁵, distinct bodies within a row, at most 256 terms overall,
and zero weighted sum for each triple of wall normals. Each projection
has magnitude at most 9 × 10¹⁵. Even adding a cap and four projections
stays below 2⁶³. Each body has at most 343 options. The
[second search](replay.txt) rebuilt the constraints with identical
row hashes and checked them using the prefix-mask implementation.

## Replay

Run from the puzzle directory with the project environment and C++17.
The final command generates fresh proposals in an unused directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=experiments:experiments/r17c
.venv/bin/python -B experiments/r25/box.py
.venv/bin/pytest -q tests/test_box25.py
.venv/bin/python -B experiments/r25/box.py --generate experiments/runs/repeat25a
```

[Generation](generation.txt) used 31.730 CPU and 32.069 wall seconds
including startup. Replay used 34.047 CPU and 34.386 wall seconds.
The three focused tests used 4.598 CPU and 4.563 wall seconds.
The generation log reproduces the terminal output from
[result.json](result.json) and shell timings. After generation Ruff
reordered two imports. The manifest hashes the original source, with
`F, ROOT` and `M, WALL` in that order. The replay log records the
formatted source hash.
