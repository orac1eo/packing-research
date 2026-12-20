# Round 13 — A lower bound and a limit on the method

The strict optimum satisfies **2.833 < R* ≤ 2.948680783872**. We have
closed 32.78% of the interval remaining after round 12. The upper
endpoint is the previous certified construction. The new lower
endpoint is a computer-assisted theorem for arbitrary placements.
The remaining gap is 0.115680783872. Neither endpoint establishes an
optimal configuration.

Our [accepted file](../solutions/round12_official.json) remained
**sixth of 50** with radius **2.9485271135723607** in both the
[11:42](leaderboard_r13_start.json) and [11:57](leaderboard_r13_end.json)
UTC snapshots on December 20. We trail fifth by 3.68733e-9, first by
1.89687e-7 and the attributed public control by 1.62660e-7. This file
passes the pinned evaluator and has genuine positive-area overlap.
All six searches retained its exact bytes. No repeat submission was sent.

## Findings

| [Predeclared study](round13.md) | Result | Evidence |
| --- | --- | --- |
| A. Weighted radial capacities | Strict radius above 2.833, idealized polygon radius above 2.829798 | [Proof](../paper/radial.tex), [weights](runs/r13a_radial/tangent_2833000_160.txt), [integer checker](r13a/check.cpp) |
| B. Limits of the relaxation | Fractional obstruction at 2.837, integral obstruction at 2.865 separated by cyclic order | [Derivation and witnesses](r13b/README.md) |
| C. Center optimization during branching | No improvement. Two pairs dominate the stiff directions | [Stress analysis](r13c_stress.md) |
| D. Rotation anchored at the body touching the wall twice | No improvement. The constrained tangent still contains one stiff direction | [Search](r13d.py), [ledger](results.tsv) |

## A. Certification

For a single piece, the distance of its center from the origin and
its relative angle determine the angular length it covers on any
circle. A valid strict packing spends at most one circumference at
each radius. Our positive combination of 126 such constraints charges
every individual pose more than 1/15 of the available budget.
The largest weight, about 24.92%, falls at radius 2.239841. This differs
substantially from weighting only the region next to the outer wall.

The fit generates proposals only. Verification discards infeasible
boxes by containment and lower-bounds the two intersecting arc widths
on every remaining box. It covers all distances and relative angles,
including inward normals and centers outside R-1. The data use integer
weights and exact microunit radii. The first line of each file is the
container radius in microunits. The remaining columns give test radius
in microunits and unnormalized weight.

| Excluded radius | Positive weights | Pose boxes visited | Boxes certified by charge |
| ---: | ---: | ---: | ---: |
| 2.820 | 92 | 157,305 | 78,471 |
| 2.825 | 114 | 257,303 | 128,523 |
| 2.830 | 92 | 609,911 | 304,502 |
| 2.833 | 126 | 2,028,895 | 1,013,512 |

The first three runs used the accelerated checker. For the final witness
the [integer path](runs/r13a_radial/integer_verify.log) and the
[accelerated path](runs/r13a_radial/accelerated_verify.log) gave the same
strict comparison of 20000000024334840 to 19999999990000000. The
accelerated path used the undefined-behavior sanitizer. It proposes
inverse cosine indices using the math library and certifies each
by integer comparison. The integer path uses bisection throughout.
Both use the same geometric formulas. Final verification used 159.30
and 43.86 CPU seconds respectively.

We transfer the bound to exact polygon-area comparisons by taking a
half disk of radius 0.9999999 within each polygon and shrinking it by
a factor 0.99887 about its incenter. A shared point of the smaller
pieces implies that both polygons contain a common disk of area above
1e-6. Thus these smaller pieces must be disjoint. Rescaling and allowing
1e-9 for containment gives 2.829798. Floating-point server behavior is
outside this theorem.

## B. What further radial optimization can and cannot establish

At R = 2.837, [92 weighted orbits](r13b/orbits.txt) with total mass 15
satisfy the expected occupancy constraint at every point after uniform
rotation. Consequently no common nonnegative additive point measure
can charge every contained pose strictly more than 1/15 of its total
mass. The reach of this method is now bracketed within 0.004 in radius.

Even the [integer profile list](r13b/integral.txt) at R = 2.865 passes
all individual circle capacities, yet no placement realizes it. Ten
pieces meet both circles of radii 1.882 and 2.313 with their center
rays inside both arcs. Their cyclic order must agree. Summing necessary
gaps between adjacent rays, allowing either reflection of each piece,
requires 6.32451 radians. This exceeds 2π. The example rules out a
particular family of profiles. It does not rule out every packing at 2.865.

Two exploratory linear programs addressed this loss. For two radii,
a side with reaches a and b receives charge max(min(a,b+s),b-s) for
s ≥ 0. Two facing charges sum to at most the larger of the two gaps
required, by checking whether each charge uses the first or second
term. Only pieces whose center ray meets both arcs enter this test.
For a single circle, a positive fractional length f can also be
charged ceil(n f)-1 integer units against capacity n-1, with zero
charge at zero length. At 2.837 the sampled programs gave bounds
15.02565 and 15.02089, respectively. Neither excludes fifteen.
See [paired](runs/r13a_radial/pair_probe.log) and
[integer](runs/r13a_radial/integer_probe.log) probes. These sampled
numbers carry no certificate.

## C and D. Leaderboard experiments

Each pilot used the independent round 9 B joint state and the round 12
accepted score as its stopping reference. We compared two ceilings
with a movable enclosing center inside a bounded assignment search.
In D the intervention fixed the orientation of body 1 on the angular
grid, biased translation toward that body, and perturbed along the
three-dimensional tangent preserving relative twist at (0,3).
The control used ordinary random phases. This tests the combined
intervention. Its components are confounded.

| Pilot | Seed | Phases attempted | Wall s | CPU s | New incumbents |
| --- | ---: | ---: | ---: | ---: | ---: |
| [C, 0.840](runs/r13c_s1301) | 1301 | 28,434,432 | 419.51 | 354.02 | 0 |
| [C, 0.975](runs/r13c_s1302) | 1302 | 22,179,840 | 419.50 | 348.43 | 0 |
| [D, control](runs/r13d_control_s1311) | 1311 | 6,569,984 | 420.36 | 357.25 | 0 |
| [D, control](runs/r13d_control_s1312) | 1312 | 6,651,904 | 420.70 | 355.93 | 0 |
| [D, tangent](runs/r13d_flex_s1311) | 1311 | 6,225,920 | 420.15 | 348.88 | 0 |
| [D, tangent](runs/r13d_flex_s1312) | 1312 | 6,340,608 | 420.98 | 354.34 | 0 |

The 76,402,688 phase attempts used 2118.85 CPU seconds. Counts include
repeated angles and failed assignments. The six pilots ran concurrently.
D checked time between blocks of 16,384, with a maximum overrun of
0.98 seconds. C reached its branch limit on 393 phases. D found
24,074 assignments in the controls and 14,404 in the tangent searches.
The results do not establish even local optimality.

The [contact derivatives](r13c_stress.md) separate two collective
motions with curvatures 0.055 and 0.111 from two stiff modes at 326.5
and 31,381. The [accounting identity](r13c_slacks.json) attributes
about 0.414 microunits of the incumbent's 0.553 microunit radius loss
to weighted contact slack. The largest individual losses involve
pairs (1,8) and (1,9). Slack contributions are correlated.

## Reproduction and compute

From the project directory with the locked dependencies installed,
use the following commands. The full integer verification takes a few
minutes. The accelerated variant is included in the 112 passing tests.
The C search requires AVX2 and POPCNT.

```bash
uv sync --locked --cache-dir .cache/uv
.venv/bin/pytest -q tests vendor/official/tests
.venv/bin/ruff check src tests experiments/*.py experiments/r13a experiments/r13b
c++ -O3 -std=c++17 -DINTEGER_ONLY experiments/r13a/check.cpp -o .cache/r13integer
.cache/r13integer experiments/runs/r13a_radial/tangent_2833000_160.txt
python3 -I experiments/r13b/verify.py
python3 -I experiments/r12_certificate.py
.venv/bin/python experiments/r13c_stress.py
.venv/bin/python experiments/r13c_slacks.py
.venv/bin/python experiments/r13c.py 1301 --run-id replay13c
.venv/bin/python experiments/r13d.py flex 1311 --run-id replay13d
.venv/bin/semipack validate solutions/round12_official.json
```

The A fits used approximately 192.16 recorded CPU seconds including
the exploratory probes. B recorded 597.93 search CPU seconds. These
are sums of timed stages, excluding setup, verification and untimed
diagnostics. Aggregate wall time was not measured for the theory
studies. The ledger leaves those fields blank. The [fit logs and
hashes](runs/r13a_radial) preserve the selected inputs and trials.
Use a scratch checkout for regenerating weights since these scripts
write fixed output names. Limit BLAS and OpenMP to one thread.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python experiments/r13a/fit.py 2.82 120
.venv/bin/python experiments/r13a/fit.py 2.825 150
.venv/bin/python experiments/r13a/cuts.py
.venv/bin/python experiments/r13a/cuts.py --refine
.venv/bin/python experiments/r13a/paired.py
.venv/bin/python experiments/r13a/integer_cut.py
.venv/bin/python experiments/r13a/figure.py
```

## Next hypotheses

For the lower bound, classify the pieces that must cross a pair of
radii, then bound the feasible cyclic sequences of their side reaches.
For the leaderboard, hold the rigid frame fixed and test the two soft
modes alone, restoring nonlinear contacts before rounding. Compare
against the three-mode search on identical phases. No subsequent
round was started.
