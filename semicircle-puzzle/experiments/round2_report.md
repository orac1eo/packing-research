# Round 2 report

Date: 2026-12-11.  Fixed evaluator: pinned scorer `78a78626f098cd236f3a09bb2cb242f72951599d`,
six-decimal rounding.  Predeclaration: `experiments/round2.md` (with one amendment recorded there).
Ledger: `experiments/results.tsv`.

## Starting evidence

The live leaderboard was read at 16:25 (`experiments/leaderboard_2026-12-11.json`): 49 entries, our
round-1 candidate `2.9485307190661834` at rank 16, rank 1 at `2.9485269238856113` (a different
entry; the public witness's own submitted score is `2.948526966725367`), and ranks 1-15 all inside `[2.948526924, 2.948529979]`, a band of
`3.1e-6`.  Our basin is strictly better than the witness basin (`2.948692737` against
`2.948719`) but gains less from the official area tolerance (`1.620e-4` against `1.921e-4`), so
the gap to rank 1 is a tolerance-exploitation gap and not a strict-radius gap.
**Corrected in round 3:** under identical polish and lattice refinement the witness basin is
`2.948684800` and ours `2.948693367`, so our basin is `8.6e-6` *larger*, not smaller; see
`experiments/round3_ceiling.md`.

## Hypotheses

| ID | Statement | Outcome | Evidence |
| --- | --- | --- | --- |
| H6 | Among the distinct local minima that from-scratch hopping visits, at least one has an official-tolerance radius below the public record `2.9485269238856113`. | **falsified** | The best of 150 pooled states verified at `2.948531491003` (`r2_pool_rank`), above the incumbent `2.948530719`. |
| H7 | Using the full tolerance (target `0.99e-6`) with more rounds and a longer lattice refinement lowers our basin's official radius by at least `2e-6`. | **partly supported** | The `0.99e-6` target fails (every rounded state invalid); the `0.985e-6` variant reaches `2.948528936`, `1.78e-6` below the incumbent. |
| H8 | A longer tolerance hop at the full target reaches an official radius below `2.9485290`. | **falsified** | `0.99e-6`: `2.948682007`; `0.98e-6`: `2.948531178`. |
| H9 | The tolerance gain is explained by the contact-type census, and the three round-1 seeds are one basin that differs from the witness basin. | **half supported** | The three seeds and our strict candidate are mutually isomorphic and the witness is not isomorphic to them.  The census is identical (6 arc-arc, 20 arc-flat, 4 flat-flat) for the witness, for our candidates and for all 150 pooled states, so it cannot explain the gain. |

## Tolerance-target sweep (the main result of the round)

Every row continues the polish from the incumbent's penetration depths, then repairs the rounded
state on the six-decimal grid and descends under the official criterion.

| Area target | Run | Official radius | Note |
| --- | --- | --- | --- |
| `0.96e-6` | `r1_h4_precision_v2`, `r1_h5_hop_s31/s32`, `r1_h5_finalize` | 2.948530719 | round 1, submitted |
| `0.98e-6` | `r2_push_t98` | 2.948529687 | |
| `0.985e-6` | `r2_push_t985` | **2.948528936** | best candidate of the round |
| `0.985e-6` (iterated) | `r2_push_t985c` | 2.948529073 | from the `0.985e-6` result |
| `0.985e-6` (from the `0.98e-6` result) | `r2_push_t985b` | 2.948529252 | |
| `0.986e-6` | `r2_push_t986` | 2.948529447 | |
| `0.987e-6` | `r2_push_t987` | 2.948529416 | |
| `0.988e-6` | `r2_push_t988` | 2.948529200 | |
| `0.99e-6` | `r2_push_full`, `r2_push_repair`, `r2_push_penalty` | invalid | the unrounded radius is `2.9485283`, but every rounded state is invalid and the grid repair stalls at `1.0047e-6` |
| `0.99e-6`, rounding-aware | `r2_push_ra` | 2.948531204 | the per-pair adaptation is too conservative |

## The server's validator is stricter than the local scorer

The locally best candidate of the round, `2.948528936334` (run `r2_push_t985`, largest official
area `9.99998e-7`), was rejected by the server's validation endpoint, which named two pairs whose
local areas are `9.99998e-7` and `9.98791e-7`, while accepting a third pair at `9.99387e-7`.  The
server's intersection areas therefore differ from the pinned local scorer's by a few `1e-9`, pair
by pair; the difference is invisible in the score but decides validity.  The round-1 candidate was
accepted with a largest local area of `9.95662e-7`, so the final candidate is capped just below
that value.

## Best candidate and submission

| File | Local official radius | Strict status | Largest true overlap | Largest official area | SHA-256 |
| --- | --- | --- | --- | --- | --- |
| `solutions/round2_official.json` | 2.948529100732 | overlapping | 9.974e-7 | 9.95618e-7 | `422e35b392e420c10181890bc0ffc0527ac0b7b3700bb6bba235a88e4d8ecd31` |
| `experiments/runs/r2_push_t985/candidate.json` | 2.948528936334 | overlapping | 1.0011e-6 | 9.99998e-7 | `9b021fbfee7b81a56b59e24af52b41c0f1acd8ecd842e6d345d3b8d562902e3c` |

The first row was submitted under the strategy name `basin hopping` (submission
`a054a394-62f6-4dbf-a9da-314738dd65e9`); the server's validation endpoint accepted it and the
server score `2.948529100731733` equals the local score to all digits.  On the leaderboard read at
17:46 it is rank 15 of 49, one place above the round-1 submission, which is `1.62e-6` larger.  The
second row is the locally better variant that the server rejected; it is kept as a run artifact.
Both are official-score results and not strictly feasible packings.

## Lessons and failed ideas

- The official-tolerance exploitation of our basin is limited by six-decimal rounding, not by the
  continuous optimisation.  A flat-edge contact of length `L` changes its intersection area by
  about `L * 1e-6` per grid step, which is larger than the `1e-6` tolerance, so a uniform target
  above `0.985e-6` cannot survive rounding.
- The grid repair works when the rounded state is only slightly over the tolerance, and stalls in a
  jammed packing otherwise: one grid step cannot lower one contact's area without raising another.
  A penalised descent over the same neighbourhood stalls at the same point.
- Continuing the polish from the incumbent's penetration depths is better than restarting from
  strict feasibility after a kick: the push reached `2.948528936` where the hop reached
  `2.948531178`.
- The pooled search found only our own basin.  All 150 screened states share one contact census, so
  the pool is a sample of relaxed states of a single basin and not a set of basins.
- The contact-type census does not explain why the witness basin gains `2.77e-5` more from the
  tolerance than ours; both basins have 6 arc-arc, 20 arc-flat and 4 flat-flat contacts.
- The rewritten lattice refinement (incremental area cache) no longer reproduces the submitted
  round-1 radius exactly: on the same input it returns `2.948530372` instead of `2.948530719`,
  because the acceptance of a move whose largest area is within `1e-18` of the tolerance depends on
  the order of the floating-point operations.

## Deviations from the predeclaration

- The pool cap was buggy: a full pool only added better states and never removed the worst one, so
  the pools of seeds 43 and 44 grew to 6007 and 5517 members.  The ranking used the best 150 by
  proxy radius.  The bug was fixed after the runs.
- The distance-and-orientation fingerprint does not isolate basins, so H6 tested 150 near-optimal
  relaxed states of one basin rather than a set of distinct basins.
- The tolerance targets `0.98e-6`, `0.985e-6`, `0.986e-6`, `0.987e-6`, `0.988e-6`, the
  rounding-aware variant and the penalised grid descent are post-hoc additions, labelled as such in
  the ledger and the manifests.
- The tolerance hop gained a grid-repair path in its checkpoint after the rounding failure was
  observed.
- `r2_push_full` is recorded as `crash` although it did not crash: the runner initialised the
  status to `crash` and only a valid candidate changed it.  The log shows all 60 polish rounds
  invalid after rounding.  The runner was fixed afterwards.

## Compute

About 176 minutes of single-process wall time in recorded runs (10,558 s): pool searches 2,403 s,
tolerance hops 4,810 s, pool ranking 1,358 s, tolerance pushes 1,987 s, including the six runs
that produced the submittable candidate after the server rejected the first one.  Up to seven
processes ran concurrently, so the elapsed wall time was about 70 minutes.

## Round 3 (analysis only)

The tolerance ceiling was measured contact by contact after this round; see
`experiments/round3_ceiling.md`.  It corrects the round-1 comparison of the two basins' strict
radii and shows that our basin is exhausted while the public record is 6.3e-6 above the ceiling
of its own basin.  The three hypotheses below were not run.

## Next round

1. Give flat-edge contacts a lower area target than arc contacts, because rounding changes their
   area by more than the tolerance; this is the only route that could raise the usable target
   above `0.985e-6`.
2. Let the tolerance hop continue from the current penetration depths instead of restarting from
   strict feasibility, which is what made the push beat the hop in this round.
3. Replace the greedy one-unit grid descent by a search with a larger neighbourhood or sideways
   moves; the descent stalls after two or three sweeps.
4. The rounding-aware per-pair target needs a gentler adaptation: the first attempt lowered the
   target of every pair that approached the tolerance and converged to a conservative state.
