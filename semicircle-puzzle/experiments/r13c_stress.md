# Round 13 C — Why four local motions behave like two

This post-analysis studies the unrounded independent [round 9 B state](runs/r9b_angles/joint.json)
used by both C and D. It uses the 4096-vertex polygon contacts. Its
conclusions concern the local geometry of the continuous competition
model. They give no bound on unrelated contact structures or strict
packings.

## Derivatives without a differencing step

Write $J(x,y)=(-y,x)$. Orient each polygon counterclockwise. For each
connected fragment of the boundary of polygon $i$ inside polygon $j$,
let $a$ be the first point and $b$ the last. At transverse crossings
the overlap area derivative is the normal velocity integrated along
the moving boundary. Since the outward vector times arclength is
$-J\,dx$, the fragment contributes

$$
  \nabla_{p_i} A_{ij}=J(a-b),\qquad
  \partial_{\theta_i} A_{ij}=
  \tfrac12(\|a-p_i\|^2-\|b-p_i\|^2).
$$

The rotation formula follows by integrating
$J(x-p_i)\cdot(-J\,dx)$. Contributions from interior polygon vertices
telescope. The gradient on $j$ follows from joint translation and
rotation invariance. These are analytic formulas evaluated numerically
on clipped polygons.

A crossing $q$ is the intersection of two moving lines, with outward
normals $n_i,n_j$. Its velocity solves the two scalar equations

$$
 n_k\cdot \dot q=n_k\cdot[\dot p_k+\dot\theta_k J(q-p_k)],
 \qquad k\in\{i,j\}.
$$

Differentiate the fragment formulas with the resulting endpoint velocities.
For polygon $j$ the endpoints are reversed. For the two wall endpoints of
body 1 we differentiate $\|p_1-c\pm Jn_1\|$, including the second angular
derivative. The other nine wall rows use $\|p_i-c\|+1$. These formulas
require the same local contact types and crossing edges. Recompute them
if a crossing traverses a vertex.

## Force balance and the four-dimensional tangent space

Divide the thirty overlap rows by the unperturbed translation gradient
norm of their first body. This puts them in length units. Combine them
with eleven wall rows, counting both active diameter endpoints separately.
For the resulting $41\times48$ matrix $A=[P\ C\ r]$, fit the vector
$w$ that minimizes $\|P^Tw\|_2$ under $C^Tw=0$ and $r^Tw=-1$.
Here $P$ acts on the 45 pose components, $C$ on the enclosing center,
and $r$ on the radius. The eleven wall weights sum to one.

Every coefficient is positive without imposing any sign constraints.
The smallest is 0.00867716 on pair (10,14), the largest 0.12420746
on (2,9). The residual $\|P^Tw\|_2$ is $2.85558\cdot10^{-5}$. The
two smallest singular values of $P$ are 0.2320524 and 0.00005836.
Thus the data suggest a nearly balanced stress. They do not satisfy
the exact stationary equations.

Hold the center fixed and set $\dot\theta_1=0$ to remove rigid rotation.
Retain the radius as a variable. The 41 contact equalities and that
angular gauge leave four tangent directions among 46 variables. Write
$V$ for an orthonormal basis of this kernel, measuring lengths in unit
radii and angles in radians. The maximum magnitude of the radius slope
along a unit tangent is $2.77981\cdot10^{-5}$.

## Two contacts dominate the weighted second variation

Compute $V^T(\sum_k w_k D^2 f_k)V$ using the normalized constraints
$f_k$ with the row divisors held fixed. The table compares its spectrum
to central differences of the analytic gradient at step $10^{-9}$.

| Mode | Fragment derivatives | Central difference | Dominant variables or contact |
| --- | ---: | ---: | --- |
| 1 | 0.05494834 | 0.05494749 | Collective rotations of 13, 12 and 14 |
| 2 | 0.11104745 | 0.11104766 | Rotation of 6, rotation of 13 and vertical motion of 3 |
| 3 | 326.52325 | 326.52296 | Rotation of 8, pair (8,9) |
| 4 | 31380.95070 | 31381.00031 | Relative twist of 0 and 3 |

The direct matrix has antisymmetric residual below $8\cdot10^{-12}$
in Frobenius norm. Pair (0,3) contributes 31380.91203 of the fourth
mode's diagonal value. Constraining $\dot\theta_0=\dot\theta_3$
removes that high-curvature direction, leaving eigenvalues 0.05494835,
0.11104745 and 326.52325. This is the restriction used in D.
Mode 3 has absolute component above 0.99999999 on $\theta_8$,
with 326.52395 of its curvature coming from pair (8,9). Body 8 has
tiny first-order angular sensitivity but its rotation is expensive
to second order. This explains why preserving only first-order
equalities can yield poor phases. A natural two-dimensional follow-up
is to perturb the two low-curvature collective modes and repair
the nonlinear contacts before quantizing.

The stress residual is nonzero and active polygon edges can change.
The positive eigenvalues of this weighted form do not certify a local
minimum, a radius Hessian along arbitrary finite paths or rigidity.

## Implementation and replay

In C the score of a partial assignment is bounded by combining the
minimum wall error in each remaining domain with nonnegative triples of
wall weights whose normals balance. Taking the maximum of these sums
gives a lower estimate on any completion in the linear model. This
uses the freedom to move the center during branching. The cap of 192
visited nodes, the wall cutoff, the nearest angular choice on body 8
and the single-precision screening tables make the search heuristic.
Only subsequent full scoring and independent audits can qualify a file.

Run the following from the puzzle directory. The C search and replay
need a C++17 compiler and an x86 CPU with AVX2 and POPCNT.

~~~bash
.venv/bin/python experiments/r13c_stress.py
.venv/bin/pytest -q tests/test_r13c.py
.venv/bin/python experiments/r13c.py 1301 --run-id replay13c1
.venv/bin/python experiments/r13c.py 1302 --run-id replay13c2
.venv/bin/python experiments/r13c_replay.py experiments/runs/r13c_s1301
.venv/bin/python experiments/r13c_replay.py experiments/runs/r13c_s1302
~~~

The [numerical record](r13c_stress.json) contains the row ordering,
normalizations, weights, spectrum, mode vectors and all 41 contributions
to each diagonal. Eigenvector signs and tangent bases may differ between
linear algebra libraries.

## Where the incumbent lost radius

The [slack decomposition](r13c_slacks.json) can be reproduced with
~~~bash
.venv/bin/python experiments/r13c_slacks.py
~~~

Undo the round 12 winning phase, express the exact serialized displacement
$d$ and the enclosing center and radius changes in microunits, and let
$b$ be the normalized linearized contact and wall allowance vector at
the unrounded reference. The contact targets are $0.999997\cdot10^{-6}$.
Let $s=b-Ad$. As $w^Tr=-1$ and $w^TC=0$, we have the accounting identity

$$
 \Delta R = w^Ts - w^Tb + (P^Tw)^T d_{\rm pose}.
$$

For the accepted round 12 file these terms give
$0.55303132=0.41385574+0.14368182-0.00450761+0.00000136$ in
microunits, up to rounding. The first two terms are the contact and
wall portions of $w^Ts$. The largest contributions are pairs (1,8)
and (1,9) at 0.04483 and 0.04286, then the wall at 0 with 0.03764.
This identifies where the current first-order model spends its
allowances. Helping one pair can harm another, so none of these
contributions is automatically an attainable improvement.
