# Round 45 — A 28-contact branch and four recovered controls

The [opening](leaderboard_r45_start.json) and [closing](leaderboard_r45_end.json)
standings place our independent [round 40 grid](../solutions/round40_official.json)
second of 52, tied on score with third. The accepted radius is
**2.9485269315990124**. The leader has 2.9485269238856113.
The [receipt](submissions/submission_20261227T163721Z_adf79c98faff.json)
and the [pinned validation](runs/r45d_s4531/validation.json) agree.
The [independent audit](runs/r45d_s4531/audit.json) finds positive
area intersections. The largest official polygon area is
9.999051542607028 × 10⁻⁷. The retained SHA-256 is
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
The public McMeekin [reference](../solutions/SOURCES.md) at
2.948526950912552 was a comparison only. No new submission qualified.
The strict bounds remain 2.834 < R* ≤ 2.948680774624.

## A. An extra shared-contact projection

[Align](r45a/README.md) the independent round 36 strict layouts
and the round 44 numerical fits. Among 5,557 paired exchanges,
preserving common contacts reduced the initial RMS residual in 4,137,
and the free penalty radius in 2,533. Refitting both arms of
241 pairs gave 55 qualifying contact signatures. The CPU cutoff
interrupted the following pair. The two best distinct survivors gave

| Initialization | Positive-clearance fit | Continuous polygons | Pinned print |
| --- | ---: | ---: | ---: |
| Free | 2.9555127040095805 | 2.955318230182855 | [2.9553196033410734](runs/r45a_grid/free.validation.json) |
| Shared contacts | 2.950524598036163 | 2.95037383932313 | [2.9503751364526503](runs/r45a_grid/fixed.validation.json) |

Both prints overlap. The second uses seed 4502, trial 1486, alignment
194 and mask 7328. The reflected donor supplies bodies 5, 7, 10, 11
and 12 on strict branch B. The same exchange with a free start
reached 2.979527246341212. Four opposed pairs and two bodies touching
the wall at both ends distinguish this 28-pair numerical fit. Its
first new contacts along the remaining motion are (6,9) and (7,11).
The [continuation](runs/r45a_flex/result.json) meets them at
2.950872608962975 and 2.9601616555597703 respectively. These
are numerical diagnostics with a positive-clearance target.

All 88 first release paths were attempted. Of these, 81 reached a
new contact, six reached the length limit and one correction failed.
[Following 18 of 180 second directions](runs/r45a_events/result.json)
gave 16 contact events, one length cutoff and one CPU cutoff. Neither
stage improved the fit.

## B. A projection that preserves the fitted center

The [translation audit](r45b/README.md) repeated each control at
its own pinned score plus 10⁻⁹. R41 recovered 11 of 15 in 16,545
nodes. The previous two-axis rescaling moved the least-squares center
and recovered 10 in 28,629 nodes. Project the chosen direction into
the column space of the search matrix before rescaling it. This
preserves the fitted center, shortens all 15 residuals and recovers
12 layouts, including all previous R41 successes, in 21,582 nodes.
These counts measure historical recovery under the search model.

Taking the admissible center translations into account increases
the estimated total conditional volumes on each branch by a factor
of about 1.74. Only 1,742 and 1,844 tasks change in the corresponding
top 30,000. The forecast of a 10% change failed. The ranking run
reached its timing guard after branch zero. A separate run completed
branch one.

The revised [pilot](runs/r45b_pilot/result.json) visited 36,672
tasks and 167,547,721 nodes with zero caps. Of its 27 outputs, 23
failed on area, including 15 with smaller numerical circles than the
leader. All 23 [matched](runs/r45b_classify/result.json) round 42
rejections byte for byte. The four valid files repeated round 40 C
at 2.948526931599013. No additional repair run was warranted.

## C and D. Did a larger window find a better grid?

[Invert the polygon area](r45/README.md) along the active normal of
each pair in seven control files and 84 unsuccessful prints. These
91 files include correlated variants. The largest discrepancy between
the quadratic model and the measured distance was 0.009534 grid
steps. Restricting to contacts inside the area cap, the largest
required compensation for a predicted negative slack was only
0.000121. The existing allowance of 0.0035 covered this sample.

Both enlarged windows [recovered](runs/r45d_replay/result.json)
all 15 historical controls at their individual targets. One replay
hit a cap after reaching its control. These observations establish
no completeness guarantee. Search against the actual targets gave

| Seed | Branch | Ball radius | Tasks | Nodes | Leaves |
| --- | --- | ---: | ---: | ---: | ---: |
| 4531 | Alternate | 0.084 | 33,024 | 228,304,168 | 0 |
| 4532 | Established | 0.084 | 28,992 | 230,317,159 | 0 |
| 4533 | Alternate | 0.077 | 71,808 | 148,194,886 | 0 |
| 4534 | Established | 0.077 | 66,816 | 156,949,395 | 0 |

There were no per-task caps in these pilots. Seed 4531 exceeded its
480-second allowance by 0.32 seconds during the final batch. All
four pilots retained the round 40 file. The match between the clean
environment, pinned scorer and independent check was exact.

## Accounting and decision

The [21 runs](results.tsv) measured 2,771.09 CPU seconds across
concurrent workers. A used 691.87, B used 451.83, C used 10.81,
and D used 1,616.58. Per-arm budgets are in the [plan](round45.md).
The figures include recorded diagnostics. Child processes for
verification and compiler runs, reporting and the full suite are
separate. The clean replay passed 242 tests across the project and
upstream suites and the lint checks passed. There is no evidence that
the larger of the tested balls is a complete search region.

Keep the round 40 file. Next compare collective releases on the new
family, independently test the possible circle supports, and evaluate
whether reversing the dual reduction order cuts search costs on the
same decoded set of integer layouts.
