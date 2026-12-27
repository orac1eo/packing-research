# Round 40 — A score change with exactly equal enclosing radius

The [new grid](../solutions/round40_official.json) scored
**2.9485269315990124** in the pinned CLI and on the
[public validation endpoint](runs/r40c_s4002/server_validation.json).
This matches the second listed score. The submission program found
one eligible file but no credential in its environment and sent no
write request. Our accepted [round 15 grid](../solutions/round15_official.json)
remained fourth of 52 at 2.948526931599013, equal to third, in the
[opening](leaderboard_r40_start.json) and [closing](leaderboard_r40_end.json)
snapshots. The leader scored 2.9485269238856113. The public control
by Rory McMeekin scored 2.948526950912552 locally. All starting grids
and contact models were generated independently.

After the round closed, [one formal submission](submissions/submission_20261227T163721Z_adf79c98faff.json)
was accepted at 2.9485269315990124. The [updated standings](leaderboard_r40_submitted.json)
placed it second of 52 at 16:37 UTC, tied with third.

## What improved?

The [winning file](runs/r40c_s4002/incumbents/0006.json) has SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
Relative to round 15, all centers shift by (−18, 71) grid units.
Angles 3 and 7 each decrease by one microradian. Three independent
calls reproduced the same score. The [audit](runs/r40c_s4002/audit.json)
found positive geometric overlap. The largest polygon intersection
was 9.999051542607028e-7. The strict bounds remain
2.834 < R* ≤ 2.948680774624.

The score difference is exactly one binary64 step. A
[rational certificate](runs/r40d_equality/result.json) proves that
the true enclosing radius of **both** grids lies in the interval
[2.94852693159913123104, 2.94852693159913123105] and gives the same
exact squared circumradius for their supporting centers. Hence this
is a numerical scoring improvement with no geometric gain. See
[the proof](../paper/r40.tex) and [clean verification](round40_validation.json).

## Experiments

| Arm | CPU s | Summed wall s | Best new validated score or outcome |
| --- | ---: | ---: | --- |
| A, inverse replay and support | 5.82 | 6.06 | Two genuine obstructing wall triples |
| B, volume and periodic ranking | 76.25 | 79.08 | Six retrospective controls ranked earlier |
| C, six searches | 1,225.14 | 1,788.15 | 2.9485269315990124 |
| D, wider windows and replays | 389.14 | 720.13 | No new lower score |

[Ledger](results.tsv) total 1,696.34 CPU seconds including a 12 s
estimate for the failed first ranking launch. The initial phase vector
contained 32 entries for a 31-dimensional basis. We dropped the
duplicate coordinate of body 3, whose angle difference from 0 is fixed.
The corrected run took 64.25 CPU seconds. Worker wall times overlap.
Search timers exclude external verification and compilation in child
processes. See [declaration](round40.md) and [commands](r40/README.md).

### A. Were the wall cuts spurious?

All 12 relaxed paths at the incumbent orientation passed the pair
checks. With 15 variables left they failed the wall triple (2, 5, 11).
Removing that row exposed (0, 2, 11) with nine variables left.
Direct enclosing radii of the triples were 2.9485269315991314 and
2.9485269268100436. Both exceed the leader's score. The order is
basis dependent. Updating projection directions and rebalancing
the weights on eight grids reduced the largest absolute discrepancy
from the independent numerical radius from 2.836e-9 to 5.69e-14.
Only the two saved finalists have the new exact equality certificate.
See [the derivation and ablations](r40a/README.md).

### B. How sparse is a shell completion?

Fixing the translation, core and tilt leaves 30 inequalities in
31 coordinates. In a model with 29 independent slack differences
and two quadratic directions, the volume scales as the thirtieth
power of available weighted slack. A 10% reduction leaves about
4.24% of the model volume. This relation supplies a ranking and
does not exclude any integer point. We corrected the ranking with
a truncated wrapped normal density on a reduced dual basis.

| Historical control | Volume rank | With integer phases |
| --- | ---: | ---: |
| Round 15, 4920 | 5,146 | 3,706 |
| Round 15, 17192 | 18,011 | 8,976 |
| Round 15, 25523 | 24,852 | 1,137 |
| Round 15, 37611 | 36,919 | 4,815 |
| Round 15, 53307 | 56,298 | 11,432 |
| Alternate branch, 2044 | 1,774 | 1,424 |

Ranks start at one in the [536,166-row union](runs/r40b_corrected/result.json)
on each control's own graph. The integrated volume proxy outside
the old shortlist was below 0.4% of the total on both graphs before
and after phase weighting. Its absolute scale omits variation in the
wall translation and dependence between phases. The controls were
known and cannot establish an out-of-sample advantage.

### C and D. Did new assignments yield smaller circles?

| Seeds | Schedule | Visits | Full vectors |
| --- | --- | ---: | ---: |
| 4001–4002 | Periodic, first two tilts | 37,923 | 12 |
| 4003–4004 | Outside the old shortlist | 46,354 | 0 |
| 4005–4006 | Third and fourth tilts | 44,509 | 0 |
| 4011–4012 | Wider, volume only | 9,370 | 0 |
| 4013–4014 | Wider, periodic | 9,066 | 0 |

The six C pilots visited 122,966,810 nodes and the four D pilots
151,192,772. No tree hit its individual limit. Visits can repeat an
orientation. All twelve leaves came from a single core on the established
branch at 2.137960 radians. Eight scored the incumbent value and four
scored one step lower. None had geometric radius below the target.
The wider searches produced no leaf in any matched 1,500-row prefix.
The [recovery check](runs/r40d_recovery/result.json) found five of
six archived poses with either window. [Tilt ablation](runs/r40d_confirm/result.json)
identified a third-choice tilt as necessary for the remaining pose.
The four schedules use the first two tilts for ranking. Searching
other tilts in that order is an additional source of selection bias.

## Next discriminating experiment

Compare a search ordered by joint changes of the two supporting
triangles with the present orientation ranking. Condition every
completion on the new relative triangle coordinates. Measure how often
both support bounds clear the leader before testing area and curvature.
Use a separate ranking for each relative tilt and controls that were
absent from the calibration set. The exact tie rules out a geometric
gain from angle-only changes while these same radial supports persist.
