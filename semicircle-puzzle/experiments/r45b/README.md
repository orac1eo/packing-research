# Round 45 B — Translation and the residual window

The controls are 15 independently generated files from rounds 12, 14,
15, 36, 39 and 40. They include related placements. Recovery here
means the exact printed shell vector after removing common translation
and the separate choice of angle 8. We supply the core, the correct
opposed tilt and the file's own pinned score plus 0.000000001 as the
target. This tests the search window independently of the ranking.

## A wider wall allowance can lose an old solution

[Inverse replay](../runs/r45b_controls/result.json) decoded the 31 integer
coordinates through the actual batch basis. It evaluated the residual,
trust region, 30 quadratic pair inequalities and 55 linear support rows
at each known vector. These predictions agreed with the compiled search
on all 15 files. All four losses were due to the residual radius 0.065.
On round 39's relaxed control 0 the residual fell from 0.06533919 to
0.06393390 when minimizing over the feasible fixed-wall translations
in hindsight. This oracle would need the unknown answer. The
[analytic centroid](../runs/r45b_centroid/result.json) did not recover it.

Let $F$ be the 43 by 31 fit matrix, $b$ the goal, and $x_*$
the real least-squares solution. The enumeration budget applies to
$\|F(x-x_*)\|$. Contracting two wall directions before computing
the QR factorization can move $x_*$. On the same controls, the
[round 44 transformation](../runs/r45b_axis/result.json) raised nine
residuals, losing two old hits and gaining one. For example,
`r39c_complete/primary_0.json` moved from 0.061245 to 0.065710.
A similar effect occurred on a single axis.

To keep the center fixed, let $H$ be the six weighted free wall
slopes and project $H H^T\mathbf1$, extended by zero, into
$\mathrm{range}(F)$ with the final two coordinates constrained to
zero. Let $u$ be the resulting unit vector. Apply
$M=I-uu^T/2$ to both the fit and its goal. Any vector orthogonal
to the range stays orthogonal and unchanged. In particular
$M(b-Fx_*)=b-Fx_*$, so $x_*$ still solves the transformed
problem. Each squared residual drops by
$3(u^T F(x-x_*))^2/4$. The range is unchanged by rotation of the
free centers and unimodular basis changes. In exact arithmetic this
transformation preserves the original ball's coverage when there
are no node or output caps. The remaining search cuts are heuristic.

| Matched window | Recovered / 15 | Nodes | Median residual |
| --- | ---: | ---: | ---: |
| Round 41 | 11 | 16,545 | 0.056737 |
| Free-wall centroid | 11 | 16,122 | 0.059733 |
| Single axis | 10 | 19,266 | 0.057057 |
| Both axes from round 44 | 10 | 28,629 | 0.057006 |
| [Projected single axis](../runs/r45b_projected/result.json) | 12 | 21,582 | 0.056436 |

All five methods used the same radius, spread, trust and margins.
The projected variant retained every old hit, lowered the 15 sampled
residuals and recovered relaxed control 0 at 0.06428912. It used
30% more nodes than round 41. These are retrospective comparisons.

## Volume when the common translation is free

In the round 40 continuous approximation let $p=30$ denote the
number of free rows, including six walls. The fixed translation with
maximum budget is the origin. A displacement $t$ from that vertex
must satisfy the five fixed-wall inequalities $Nt\le h$.
Its budget is $S(t)=S+c^T t$, where $c=-H^T\mathbf1$.
At fixed $t$ the volume is proportional to $S(t)_+^p$.

For any feasible shell choose the translation that maximizes $c^T t$
given **all** wall inequalities. Up to ties on boundaries it binds
two walls whose normals positively span $c$. Two fixed walls give
the original volume. For one fixed and one free wall $j$, the center
moves along an edge of the fixed-wall polygon. A unit tangent $v$
and distance element $d\ell$ replace one free slack by a variable
with Jacobian $|H_j v|$. Integrating the remaining simplex and the
two soft modes gives the following volume multiplier for that edge
and free wall.

$$
  \frac{p |H_j v|}{S^p}\int_{\mathrm{edge}} S(t)_+^{p-1}\, d\ell.
$$

Integration along the line reduces to endpoint powers, including
unbounded edges once the budget reaches zero. For two free walls
$i,j$, the multiplier is
$p(p-1)|\det(H_i,H_j)|\int_{Nt\le h}S(t)_+^{p-2}dt/S^p$.
No such positive span occurred on either branch. The implementation
integrates the corresponding first moments to obtain the centroid.
At one fixed translation the same proportionality constant applies
to all these formulas. The zero-sum slack parametrization always
has the same Jacobian when eliminating a single remaining slack.
This calculation belongs to the fitted model. Its use on the integer
lattice still relies on the original heuristic phase correction.

| Branch | R41 order mismatches | Fixed volume | Marginal volume | Replaced in first 30,000 |
| --- | ---: | ---: | ---: | ---: |
| [Alternate](../runs/r45b_ranking/result.json) | 0 | 0.686793 | 1.199558 | 1,742 |
| [Established](../runs/r45b_established/result.json) | 0 | 0.716261 | 1.245274 | 1,844 |

Each branch included 1,080,000 tasks. The measured changes fell
below the predicted 10%. The phase-adjusted rank of the round 40
task worsened from 8,844 to 11,137. For the pilot we prioritized the
**additional** volume times the round 41 phase weight, alternating
batches between the two branches. This deliberately tests the extra
region separately from ranking by total marginal volume.

## Pilot and file checks

The [pilot](../runs/r45b_pilot/result.json) visited 18,432 alternate
and 18,240 established tasks over 167,547,721 nodes. No tree reached
its cap. All 23 alternate leaves gave numerically smaller circles
than the incumbent, 15 below the leader. Each was rejected for
overlap. The [basis replay](../runs/r45b_classify/result.json)
matched all 23 hashes to the [previous failures](../runs/r42a_recover/leaves.json).
The four established leaves were byte-identical to the first four
round 40 trials. The frozen CLI accepted each at 2.948526931599013.
All four have geometric overlap.

The [retained file](../runs/r45b_pilot/candidate.json) remains the
independent round 40 witness. The [frozen score](../runs/r45b_pilot/validation.json)
is 2.9485269315990124 and its [audit](../runs/r45b_pilot/audit.json)
shows actual overlap. The closest saved rejection was also
[checked](../runs/r45b_classify/rejected.validation.json) and
[audited](../runs/r45b_classify/rejected.audit.json).

The seven diagnostic runs consumed 205.70 CPU seconds in 246.18 wall
seconds. The pilot consumed 246.12 CPU seconds in 291.17 wall seconds.
The classification timer includes the child CLI processes. The
pilot search timer excludes the final CLI and audit. The results
support a different residual window for coverage checks. They give
no evidence of a better packing.

## Replay

From the puzzle root with the locked environment and the optional
[FLINT dependency](../r14b/README.md), use the following environment.
Each command writes to a new directory and reads the archived inputs
from its manifest. The search uses one worker and deterministic tasks.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
for name in audit check rank axis resume projected pilot classify
do
    .venv/bin/python experiments/r45b/${name}45.py --out experiments/runs/r45b_replay_${name}
done
.venv/bin/pytest -q tests/test_audit45.py
python3 -I experiments/r45b/verify45.py
patch --quiet -o - experiments/r45b/audit45.py experiments/runs/r45b_controls/launch.patch | sha256sum
```

The patch restores the original import order for the first launch.
The ranking guard stopped after branch zero at 77.17 CPU seconds.
The separate resume command evaluated branch one. A faster replay
may finish both within the first command. Pilot duration determines
the prefix length. The classification uses the archived visit list.
