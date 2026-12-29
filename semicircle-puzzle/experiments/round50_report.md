# Round 50 — Complete proposal lists and a narrow support band

The [opening](leaderboard_r49_end.json) and [closing](leaderboard_r50_end.json)
standings put our independent [round 40 grid](../solutions/round40_official.json)
second of 52 at **2.9485269315990124**, tied with third. The first
entry has 2.9485269238856113. The closing read succeeded after
one timeout. The [accepted score](submissions/submission_20261227T163721Z_adf79c98faff.json)
agrees with [CLI validation](runs/r50a_s5001/validation.json).
The [audit](runs/r50a_s5001/audit.json) finds true overlap. The six
pilots retained SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
No submission qualified. The [prior art](../solutions/SOURCES.md)
at 2.948526950912552 served only for comparison. Strict bounds
remain 2.834 < R* ≤ 2.948680774624.

## A and B. Exact accounting of the two proposal lists

The [identifier audit](runs/r50d_check/result.json) checked uniqueness
and range in each union before counting the remaining rows. The
two-fixed search has 29 integer dimensions and the one-fixed
search has 27. All four unions have exactly 80,000 elements.

| Supports fixed by core | Branch | Round 48 | Round 49 | Round 50 | Missing |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 0 | 8,321 | 56,768 | 14,911 | 0 |
| 2 | 1 | 8,200 | 54,211 | 17,589 | 0 |
| 1 | 0 | 0 | 24,160 | 55,840 | 0 |
| 1 | 1 | 0 | 23,040 | 56,960 | 0 |

The unions exhaust four finite ranked lists. Initial generation,
prioritization, partial norm caps and local coordinate charts all
restrict coverage. In particular the one-fixed list came from a
prefix of only 537 cores per chart.

## C and D. How wide should a numerical score band be?

Scan from 1.5 × 10⁻¹² below first place to 0.5 × 10⁻¹² above.
The two-fixed geometry on 180,000 cores per branch yielded 1,938
and 2,049 hits. The 2,971 hits with physical radius below first
place supply only three active walls each. Each still needs a full
15-body completion. All six tilts were tried for all 3,987 hits.

The independent physical reconstruction checked positive balance
and all fixed walls. Maximum residual on a support was below
1.82 × 10⁻⁸ grid steps. At the eight historical controls' own
pinned scores, seven integer support centers were recovered.
For the [missed control](runs/r39d_witness/control0.json) the
physical radius exceeds the reported score by 8.398 × 10⁻¹³.
The chosen upper allowance can discard a valid control. Next
extend the interval, then intersect lists of feasible translations
on each fixed support circle for the more expensive one-fixed case.

## Measured cost

| Arm | Tasks | Nodes | CPU seconds |
| --- | ---: | ---: | ---: |
| A | 32,500 | 14,520,961 | 138.17 |
| B | 112,800 | 4,165,910 | 217.84 |
| C | 23,922 | 18,121,615 | 121.50 |
| D | Eight historical controls and all identifier unions | — | 2.42 |

No search produced a complete vector or hit a node or output cap.
The seven [ledger entries](results.tsv) used 479.94 process CPU
seconds, excluding external compilation, verification and tests.
All 278 clean project and upstream tests passed. Lint passed.
See the [plan](round50.md) and [replay instructions](r50/README.md).
