# Round 14 — Four searches converge on one integer assignment

Paradigm accepted [the independent file](../solutions/round14_official.json)
at **2.948526963603269** on December 20, 2026. It moved from
[sixth](leaderboard_r14_start.json) to [fourth of 50](leaderboard_r14_end.json).
The leader was 3.97176577 × 10⁻⁸ ahead. The attributed public control
at 2.948526950912552 was 1.2690717 × 10⁻⁸ better and was never a seed.
The [receipt](submissions/submission_20261220T124017Z_75bb8d05538a.json)
records the only submission.

## Results and decisions

| Hypothesis | Best pinned radius | CPU s | Sum of pilot wall s |
| --- | ---: | ---: | ---: |
| A, restored low-curvature motion | 2.9485270503163115 | 1781.00 | 1920.81 |
| B, joint integer correction of contact errors | **2.948526963603269** | 929.56 | 931.32 |
| C, five-center profiles with local grid assignment | 2.9485270210117824 | 883.01 | 959.07 |
| D, curvature diagnostic | Uses A's matched samples | included in A | included in A |

Search used 3,593.58 CPU seconds over ten pilots. Elapsed times sum over
concurrent workers. Calibration, post-processing, verification and API
waits are separate. Three A pilots completed the final block up to 0.40 s
after their deadline. One compiler path collision occurred before the
first search step and was retried with the original seed. The [ledger](results.tsv)
includes that failed start. See the [protocol](round14.md) and the
[A and D analysis](r14a.md), [B algorithm](r14b/README.md), and
[C proof and implementation](r14c.md).

In 29,687,808 matched draws per treatment, keeping only the two softest
directions gave 10,724 hits against 9,428 with the third direction.
The ranked angular sampler yielded 9.62 times as many hits per draw as
the uniform control. Repetitions count. Mean predicted and measured
cost for displacements of four to six microunits in the third direction
was 4.188 and 4.293 billionths of a radius unit. A tight empirical fit
to the mean does not certify the quality of an individual packing.

A separate integer certificate bounds 11 pose velocities in the
linearized problem with an explicit matrix uncertainty. Run
`python3 -I experiments/r14c_mobility.py` to check the certificate.
This is a local sensitivity result. It gives no guarantee that a
rounded solution with fixed centers is optimal.

## The winning displacement

Each B arm searched 8,192 frames from each of C's two profiles. The
winning angle of body 1 was 1.691190 radians, ranked 3,405 and 7,002.
Both scales in both pools reproduced exactly the same JSON. A single
free coordinate moved 491 grid ticks from the initial rounded frame.
The projected radius was 2.9485269602709194. The final radius was
3.33 × 10⁻⁹ larger. The larger search scale used more CPU and tied.
Of 18,681 rejected area checks, 13,554 had the largest error at (0,3).
A follow-up should test direct center optimization when ranking the
five-body block and re-evaluate derivatives after soft-mode displacement.

The continuous seed was [round 9 B](runs/r9b_angles/joint.json).
Round 12 supplied only the fallback and score cutoff. We reran all
65 improving checkpoints byte for byte, then checked the serialized
files with the frozen CLI and a separate audit. For the [winning run](runs/r14b_near_s1411/result.json),
the [public preflight](runs/r14b_near_s1411/server_validation.json),
[clean recheck](round14_validation.json) and submission agreed. No angle
changed. The maximum official polygon intersection was 9.999695910179504
× 10⁻⁷. The true shapes overlap, with an estimated largest intersection
above 1.00111 × 10⁻⁶. The strict bounds remain 2.833 < R* ≤ 2.948680783872.
