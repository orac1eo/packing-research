# Round 42 — Why the smaller layouts fail

**Rank 2 of 52, tied with third.** The [opening](leaderboard_r41_end.json)
and [closing](leaderboard_r42_end.json) snapshots put our
[accepted layout](../solutions/round40_official.json) at
**2.9485269315990124**, 7.7134 × 10⁻⁹ above **2.9485269238856113**.
The last check was at 16:57:51 UTC on 27 December 2026.
The [receipt](submissions/submission_20261227T163721Z_adf79c98faff.json)
is unchanged. There was no new valid improvement to submit.

The six retained copies share SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
They passed the pinned CLI and agree with the [independent audit](runs/r42a_angles/audit.json).
The printed file has genuine overlap. It comes from our independent
search. The published comparison by R. McMeekin, 2.948526950912552,
supplied no initial poses. The strict bounds remain
2.834 < R* ≤ 2.948680774624.

| Arm | Main finding | Best retained score | CPU seconds |
| --- | --- | ---: | ---: |
| A | Two center sets below the leader, both blocked even at angular width 20 | 2.9485269315990124 | 185.46 |
| B | Relative position width three and angle width seven excluded at the first rejection | Proof only | 232.08 |
| C | 1,512 expanded searches with no complete vector | 2.9485269315990124 | 210.80 |
| D | 235,824 visits with a covariance metric, 12 familiar leaves | 2.9485269315990124 | 876.22 |

The [14 runs](results.tsv) used 1,504.55 recorded CPU seconds under the
[declaration](round42.md). Four concurrent D pilots used 237.0–237.7
wall seconds each. C used a CPU limit, with 230.82 wall seconds.
The pilot timers exclude verification and compilation in child
processes. Validation, replay and documentation occurred separately.

## A. Why angles alone fail

The [replay](runs/r42a_recover/leaves.json) saved and evaluated all
66 printed files from seed 4113. Every file failed the pinned judge.
The first pass stopped at 22,528 tasks after reaching its CPU guard.
A [second pass](runs/r42d_crossover/result.json) reconstructed the
reduction state, completed the suffix and confirmed the original
32,768 tasks, 30,017,788 nodes and 66 leaves.

| Orientation of body 1 | Variants | Approximate radius | Below leader |
| ---: | ---: | ---: | --- |
| 2.673484 | 30 | 2.948526904838364 | Yes |
| 2.842909 | 24 | 2.948526931294496 | No |
| 3.016484 | 12 | 2.948526898265411 | Yes |

Each group shares the same printed centers. We solved a finite
[angle compatibility problem](runs/r42a_angles/result.json) over ±13
microradians for both groups below the leader. Pairwise propagation
with branching also recovered the accepted positive control at zero
angle change. Approximate patches helped identify small conflicts.
The [integer verifier](r42/certify42.py) then used rational inner
polygons to check the conflicts independently over ±20 microradians
about trials 000 and 054. The other observed variants differ by at most
one angle step per body from their respective references.

* At 2.673484 the overlap of (9,14) alone exceeds the exact polygon
  limit by more than 2.34 × 10⁻¹⁰ for every tested pair of angles.
* At 3.016484 fix the angle of 11. Minimize overlap with 11 separately
  over the angles of 6 and 14. Even the best choice of angle 11 leaves
  the larger of these two minima more than 6.86 × 10⁻¹¹ over the limit.

The [area tables](runs/r42a_certify/result.json) contain lower bounds
on twice the areas in units of 10⁻⁵². These conclusions apply to the
specified grids and exact polygon model.

## B. Why the conflict changes when centers can move

At the [first saved rejection](runs/r41d_s4113/rejected.json), two
integer solvers independently exclude all repairs to the leading
radius within three relative center steps and seven angle steps.
Center increments are relative to the motion of center 1. Angle 8
now matters. Both solvers retain all fifteen angles.

With both widths set to three, dropping (9,14) still leaves the
remaining rows inconsistent. The [deletion controls](runs/r42b_confirm/result.json)
show that deleting (4,10) or (12,14) instead admits an integer vector
violating just that row. Thus the two latter rows give a minimal
conflict among the original three failures, conditional on the other
rows. The control vectors establish feasibility of the relaxed system
only. See [arm B](r42b/README.md) for the certificate, the failed
coordinate-wise branches and the deletion test that timed out.
Wider relative position boxes remain open.

## C. How far did the local search reach?

For the first rejected core we changed angle 9 by up to two steps
and tried all seven relative tilts of bodies 0 and 3. We also visited
49 other nearby rows by absolute orientation difference. Four profiles
used residual radii 0.091, 0.096, 0.112 and 0.125, with the original
metric at the two extremes and a covariance metric in the middle.
The target was the leader plus 5 × 10⁻¹⁰. No tree reached its node or
leaf cap. The [trace](runs/r42c_expand/trees.json) records 249,347,106
nodes in 54 completed groups out of 69 planned before the CPU guard.
The search used stricter pair margins than pilot 4113. It only tests
the selected residual balls and approximations.

## D. Does the new metric save work?

We modeled the projected residuals as a uniform simplex plus the
individual quadratic losses along two soft directions. The
[derivation](../paper/r42.tex) gives an explicit covariance matrix.
We used the inverse square root on the zero-sum subspace. Seeds
4211–4212 used prior slack 0.23, residual radius 0.069 and target
L + 8 × 10⁻¹⁰. Seeds 4213–4214 used 0.16, 0.078 and the incumbent
minus 2 × 10⁻¹⁰. L denotes the leader. Across both graphs the four
pilots visited 560,965,995 nodes, with no individual caps. Only
4214 returned complete grids, all from orientation 2.137960.

The [matched comparison](runs/r42d_crossover/result.json) uses 256
leading tasks per graph plus the seven historical rejection tasks or
two positive control tasks. We held the trust limit at 1,950 and the
task order, target, pad and radius fixed within each pair of runs.
The original metric used spread 385. The comparison measures the full
metric change, including its soft scaling. The main pilots used a
smaller trust limit of 1,500 for 4211–4212.

| Settings | Tasks | Previous nodes | New nodes | Leaves per method |
| --- | ---: | ---: | ---: | ---: |
| 4211 | 263 | 322,740 | 541,231 | 0 |
| 4212 | 258 | 354,081 | 588,829 | 0 |
| 4213 | 263 | 1,166,276 | 2,158,562 | 0 |
| 4214 | 258 | 1,273,628 | 2,352,057 | 12 |

The metric increased node counts on all four samples. These equal
numerical radii define different ellipsoids. The result favors the
previous metric for this workload and says little about coverage far
outside these samples.

## Next test and stopping decision

Two consecutive rounds made no official improvement. We ran the
clean-environment validation and regenerated the figure. The final
gate included 213 project and upstream tests, Ruff, the round 41
proof tapes, the fixed-center tables and the base pose-domain replay.
The next discriminating search should transport the two conditional
conflict rows to larger changes of centers 4, 10, 12 and 14. Compare
against a search that prioritizes only (9,14), keeping the number of
visited cores fixed. A change in the two-row conflict after transport
would directly test the limits of this local explanation.
[Replay commands](r42/README.md) and [paper](../paper/main.pdf)
include the model assumptions.
