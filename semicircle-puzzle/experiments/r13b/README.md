# Two limits of angular coverage and a strict separation

**Theorem.** At container radius 2.837 there exists a fractional packing
of total mass 15 in the relaxation that enforces expected point load at
most one. At radius 2.865 even an integral list of 15 feasible individual
radial profiles can satisfy *every* concentric-circle length constraint.
The latter list cannot arise in a packing. Two radii and cyclic order
suffice to exclude it.

Both constructions obstruct classes of lower-bound arguments. Neither
one supplies a packing, and neither yields an upper bound on the optimum.

## All-radius verification

Each line of orbits.txt and integral.txt gives (d, c, w) multiplied by
100000000. The unit disk center is (d, 0), the normal is
(c, sqrt(1-c²)) and w is the mass. Each d is positive and no greater
than R-1, so even the full disk fits. A common rotation of the center
and normal is free. Reflection preserves all the length tests.

On a circle of radius r > 0 the full disk and diameter half-plane
respectively cover angular intervals centered at 0 and alpha. Put

    alpha = acos(c)
    beta = acos((r²+d²-1)/(2rd))
    gamma = acos(dc/r)

where the arguments are clamped to [-1,1]. The interval half widths are
beta and gamma. Clipping empty intervals to points leaves their lengths
unchanged. Intersecting the lifted intervals and the neighboring
periodic copy gives the total angular length

    max(0, min(2 beta, 2 gamma, beta+gamma-alpha))
      + max(0, beta+gamma+alpha-2 pi).

On each radial cell, gamma attains its maximum at an endpoint.
The cosine threshold for beta has derivative
(1-(d²-1)/r²)/(2d), so we check the appropriate endpoint or
r = sqrt(d²-1), where the threshold is sqrt(d²-1)/d.
An integer square root rounds that threshold down. The checker uses
upper bounds on both half widths, and lower and upper endpoints for
alpha in the first and second terms respectively. At the origin itself
only pieces with d <= 1 and c <= 0 contain the point.

The angular unit is 0.00001 radians. The sine Taylor polynomials of
degrees 19 and 21 at 3.14159 and 3.14160 prove opposite signs and bound
pi, using the elementary 3 < pi < 4. A table of upward cosine bounds
on the angle grid uses the degree-20 Taylor polynomial and rounds up
to multiples of 1e-14. These one-sided estimates follow from the
alternating series since the omitted terms decrease. Binary search
returns an upper bound for acos by finding the first angle whose upper
cosine is at most the rational input. If there is none, use 3.14160.
Negating the input and subtracting from the lower bound for pi gives
a lower angle bound. All checker operations are integer operations.

| File | Rows | Radial cells | Maximum angular upper bound on cells with possible mass above one |
| --- | ---: | ---: | ---: |
| orbits.txt | 92 | 2837 | 6.2812962023084 |
| integral.txt | 6 | 28650 | 6.27873 |

On every other cell even the total mass potentially contributing angular
length is at most one. Thus on every positive radius the weighted sum
of angular lengths is at most 2 pi.

Uniformly rotating each orbit makes the point load on that radius equal
to the summed weighted angular length divided by 2 pi. The origin
condition was checked directly. Therefore integration against **any**
finite nonnegative point measure gives total expected charge at most
the charge of the container. If every individually contained piece cost
strictly more than 1/15 of the container charge, total mass 15 would
contradict this inequality. This rules out such additive certificates,
including nonradial weights, at 2.837 and above. The stronger integral
example at 2.865 also rules out arguments that only use simultaneous
concentric-circle length capacities and integer piece counts, even with
the exact full radial profiles.

## The two-radius obstruction

Fix just the ten outer pieces in integral.txt. Nine have d = 1.865
and c = 0.76940446. One has d = 1.865 and c = 0.28509763.
At radii 1.882 and 2.313 the ray through each disk center is interior
to its arc since d < r < d+1 and c > 0. The rays are distinct in any
packing. Their cyclic order is shared by both circles. Reflection of an
individual piece just exchanges its two sides.

On the positive-normal side the arc extends at least B = beta from
the ray because beta <= alpha, and on the opposite side it extends
N = min(beta, gamma-alpha). Use certified lower bounds for these
reaches at radii 1 and 2, denoted B1, B2, N1 and N2. For these lower
bounds N2 >= N1 and B1-B2 <= Delta = 0.10650.

Give the broad side of each ray a charge B1 and the narrow side
max(N1, N2-Delta). Each gap between consecutive rays must accommodate
both facing charges. For two broad sides use the first circle, and for
two narrow sides use the second. For a broad and a narrow side the
gap is at least max(B1+N1, B2+N2), which pays both charges even when
the reaches are from different pieces. Summing over all gaps would
require 6.32451 radians, exceeding 2 pi. No reflected or rotated
realization can pack these profiles. This argument quantifies the
information lost when each circle is checked separately.

## Reproduction and scope

From the project directory the independent verification is

    python3 -I experiments/r13b/verify.py

The proposal generators use the locked environment. Candidate files
go to /tmp and cannot overwrite the archived witnesses.

    cd experiments/r13b
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    ../../.venv/bin/python pilot.py
    ../../.venv/bin/python fit.py
    ../../.venv/bin/python integer.py
    ../../.venv/bin/python polish.py

The first LP used a sampled dictionary of radial poses. Its sampled
capacities at 2.800, 2.825, 2.850 and 2.900 were approximately 14.606,
14.883, 15.162 and 15.727. A separate refinement at 2.835 achieved
only 14.99313 with step 0.0001 on its selected support. That failed
attempt gives no impossibility result. The successful fit reused
a 2.840 support, clipped centers to d <= 1.837, then solved with cell
upper envelopes. The integral proposal minimized a fourth-power excess
penalty with grouped poses. Sampled feasibility initially missed sharp
maxima at contact transitions. Adding explicit samples at those radii
and applying constrained local polishing produced the verified list.
Solver paths can vary across numerical environments.

Recorded process CPU times for the numerical searches were 8.81 s for
the pilot, 5.64 s for initial support selection, 520.35 s for diagnostic
refinement, 25.87 s for four target fits, 29.75 s for the integral
penalty search and 4.70 plus 2.81 s for successive constrained polishes.
This totals 597.93 s excluding exploratory diagnostics, data preparation
and independent checks. Final verification took 3.02 CPU seconds.
