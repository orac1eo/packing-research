# Brief: what it actually takes to reach rank 1

Historical working note. For current results read README.md and the later
round reports. Round 3 withdrew the ceiling estimates below. Round 4
independently recovered the witness contact graph from an archived random
start. Round 5 submitted a radius of 2.948528837136022, rank 14.

Temporary working note, 2026-12-11, written for an agent that starts without context.  It is not a
paper section; delete it when it is no longer useful.  Numbers come from
`experiments/round2_report.md`, `experiments/round3_ceiling.md` and
`experiments/leaderboard_2026-12-11.json`.

## 1. The task and the three layers of the score

Place fifteen unit semicircles (free position and orientation) in a circle of minimum radius.  The
score is the radius of the minimum enclosing circle of the configuration **after rounding every
coordinate to six decimals**, and a pair is accepted when the intersection area of the two
4096-vertex inscribed polygons is at most `1e-6`.

Three layers therefore sit between the geometry and the score:

1. **Geometry.**  The strict radius of the two known basins is `2.948685` (public witness basin)
   and `2.948693` (ours).  Two independent searches agree to five decimals, so the geometric
   problem is essentially solved.
2. **Tolerance.**  The `1e-6` area allowance buys about `1.7e-4` of radius.  That is a hundred
   times the spread of the top fifteen entries, so the board is a contest in tolerance
   exploitation, not in packing quality.
3. **Discretisation.**  Six-decimal rounding, plus a server validator that computes areas a few
   `1e-9` larger than the pinned local scorer, takes back between `0.7e-6` and `6.3e-6`.

## 2. Where we are

- Board: 49 entries.  Rank 1 is `2.9485269238856113`, standing since 2026-08-08.  Our submitted
  candidate `solutions/round2_official.json` is rank 15 at `2.948529100731733` (server score
  identical to the local one).
- **Rank 1 is not public.**  The board exposes scores only.  The public witness's README states
  that its own submitted entry is `2.948526966725367` (rank 4 here), that the board's first place
  is `2.9485269238856113` (someone else's entry), and that its better local packing has not been
  submitted.  The packing we hold, `solutions/published_rorz.json`, is that unsubmitted public
  file from a public fork of the challenge repository.  The fork has no LICENSE file (GitHub
  reports `license: null`); the upstream challenge repository declares MIT in its
  `pyproject.toml`.
- The top fifteen all share `2.94852`; they differ from the sixth decimal.  Ranks 1-4 lie within
  `4.3e-8` of each other, which is smaller than the radius change of a single grid step
  (`4.4e-7`).  Ranks 1-13 lie within `8e-7`.  The top of the board is one basin polished to
  different degrees.

## 3. The essence of the problem

**It is no longer a packing problem.**  It is a discrete optimisation problem on a six-decimal grid,
under a validator stricter than the local scorer, and the only remaining lever is the choice of
basin.  Concretely:

- **The exploitation is linear and additive.**  Relaxing each of the thirty contacts alone to the
  penetration at which the official area reaches `1e-6` and summing the thirty radius drops gives
  the same number as relaxing all contacts at once, to within 1 %.  Every contact buys its own
  amount; they do not compete.
- **What a contact is worth is set by its geometry**, not by its type label: about `5e-7` of
  penetration for a parallel flat contact (worthless), `7e-5` for an arc contact, and `7e-4` to
  `1e-3` for a corner contact (the most valuable ones in both basins).
- **A basin therefore has a ceiling**: strict radius minus the tolerance gain that survives
  rounding.  The ceiling is a property of the contact graph and geometry, not of the optimiser.

| | our basin | public witness basin |
| --- | --- | --- |
| strict radius (same polish and lattice refinement) | 2.948693367 | **2.948684800** |
| best officially valid radius known | 2.948528980 | 2.948526924 |
| tolerance gain actually realised | 1.644e-4 | 1.578e-4 |

**There is no ceiling in this table, and that is the point.**  A polish with one fixed
penetration margin per contact was tried as a way to compute one; it does not converge (14 of 30
contacts still violate their margin after 200 outer iterations) and, worse, the allowed
penetration is only valid for the geometry it was computed for.  The rounded "ceiling" states
have a largest area of `7.5e-6` to `7.8e-6`, and annealing them back into the feasible set costs
about `7.5e-6` of radius.  See `experiments/round3_ceiling.md`.

- **The witness basin is the better basin by `8.6e-6` in the strict radius**, and our basin wins
  back `5.8e-6` through a larger tolerance gain.  The two end up `2.1e-6` apart.
- **Our pipeline does not transfer to the witness basin.**  Continuing the tolerance polish from
  the witness file's penetration depths gave `2.948528804`, worse than the file's own
  `2.948526924`.  We do not know how much gain is left in either basin, because no reliable
  ceiling exists (above).
- **A basin with the witness's strict radius and our gain would score about `2.9485204`**, which is
  `6.5e-6` below the record.  That is the concrete target: strict radius at most `2.948685` with a
  realised gain of at least `1.6e-4`.  The strict radius is the quantity we can measure reliably,
  so it should drive the search, with the gain as a tie-breaker.

## 4. What has been tried and failed

- More basin hopping in our basin (round 1, round 2): exhausted, see the table.
- A pooled search over the distinct relaxed minima of four from-scratch runs, ranked by the
  official criterion (`r2_pool_rank`): the best of 150 pooled states verified at `2.948531491`,
  worse than the incumbent.  All 150 share one contact census, so the pool is our own basin, not a
  set of basins.
- Raising the area target above `0.985e-6`: every rounded state becomes invalid, because a
  one-unit grid step changes a flat-edge contact's area by about `L * 1e-6`.  The grid repair
  stalls at `1.0047e-6`; a penalised descent stalls at the same point.
- A rounding-aware per-pair area target: converges to a valid but conservative `2.948531204`.
- A tolerance hop that restarts the polish from strict feasibility after every kick
  (`2.948531178`): worse than continuing from the current penetration depths (`2.948529101`).
- Classifying contacts by the audit's feature type: too coarse.  It labels a corner contact
  between two flat edges as `flat-flat`, and skipping those loses `3.45e-5` of gain.

## 5. What can still move the rank

1. **Find a basin whose robust ceiling is below about `2.9485200`** -- the only legitimate route to
   rank 1.  Our two rounds of search found only our own basin, and the pooled states were never
   screened by their ceiling.  Screening the 11,524 pooled states of
   `experiments/runs/r2_pool_s{43,44}/pool` by robust ceiling is cheap (thirty bisections and two
   polishes per state) and is the natural next step.  The pool fingerprint does not isolate basins
   (6007 distinct fingerprints from one 600 s run), so the screening needs a coarser or
   graph-based deduplication to see distinct topologies.
2. **A stronger grid-level optimiser** (larger neighbourhoods, sideways moves) recovers part of the
   discretisation tax.  In our basin only `0.71e-6` is left, so it cannot help us; in a new basin
   it would matter.
3. **Polishing the public witness's basin.**  The workspace rules allow it: `AGENTS.md` calls the
   public candidate prior art, says to *cite it when used as a seed* and to compare any claimed
   improvement against it and the board, and forbids only submitting it unchanged or disguised by
   symmetry and presenting a copy as a discovery.  A genuinely better point in that basin is none
   of those, so it may be submitted -- reported as an improvement on a public result, with the
   seed cited.  It was tried once: our round-2 pipeline on the witness file gave `2.948528804`,
   worse than the file itself, so the pipeline does not transfer and this route is open only to a
   better exploitation method, not to the tools we have.

## 6. Key files

| Path | Content |
| --- | --- |
| `solutions/round2_official.json` | submitted candidate, rank 15, `2.948529100731733` |
| `solutions/round1_strict.json` | strictly feasible candidate, `2.948692736906` |
| `solutions/published_rorz.json` | attributed public witness (prior art), `2.948526950912552` |
| `experiments/round2_report.md` | round 2: target sweep, server validator, submission |
| `experiments/round3_ceiling.md` | round 3: ceiling analysis and the corrected basin comparison |
| `experiments/run_tolerance_ceiling.py`, `experiments/run_robust_ceiling.py` | the ceiling measurements |
| `experiments/leaderboard_2026-12-11.json` | redacted board snapshot |

Reproduce the ceiling numbers with

```bash
.venv/bin/python experiments/run_tolerance_ceiling.py --run-id r3_ceiling_ours \\
  --source solutions/round1_strict.json --label ours --achieved 2.948529100731733
.venv/bin/python experiments/run_robust_ceiling.py --run-id r3_robust_ours \\
  --source solutions/round1_strict.json --label ours --area-target 1e-6 --robust-shift 1.5e-6
```

## 7. What kind of problem each layer is

The three layers are three different kinds of problem, and only two of them are searches.

**Choosing a basin is an enumeration problem.**  A basin is a labelled contact graph: which pairs
of shapes touch and on which feature.  Our basin and the witness basin have the same contact-type
counts (6 arc--arc, 20 arc--flat, 4 flat--flat) and are not isomorphic.  Given a jammed contact
graph the configuration follows from solving the contact equations, so "find a better basin" is in
principle *enumerate graphs, solve each, keep the best*.  We never did that: we searched
stochastically (random restarts plus basin hopping), and both rounds landed in the same basin.

**Inside a basin the continuous problem is not an enumeration.**  The tolerance gain is additive to
first order, `dR = sum_k lambda_k * delta_k`, and each contact's allowed penetration `delta_k` is
fixed by its geometry.  One polish with the right per-pair margins therefore lands within about
1 % of the best continuous value; there is nothing to enumerate.

**The six-decimal rounding is a combinatorial search, and that is where the slack is.**  The
continuous optimum is not a grid point: each of the 45 coordinates can be rounded down or up, so
there are `2^45` (about `3.5e13`) rounded states, each with its own areas and its own radius.  The
score depends on which one is chosen, subject to every area staying within `1e-6` after rounding.
Our grid repair plus greedy one-unit descent is a weak heuristic for that search, and it stalls.
The witness basin sits `6.34e-6` above its robust ceiling while our basin sits `0.71e-6` above its
own, and the difference is mostly here: our candidate came out of a grid-level search, the public
packing was optimised continuously and rounded.  A better search over the rounding choices
(annealing with a penalised objective, larger neighbourhoods, sideways moves) is a concrete open
problem that applies to any basin.

## 8. Two traps

- **The server's validator is stricter than the pinned local scorer.**  A candidate at the local
  limit (largest official area `9.99998e-7`) was rejected; the submitted one is capped at
  `9.95618e-7`.  Always check with the server's validation endpoint before submitting.
- **The basin comparison must use identical settings.**  The round-1 claim that our basin is
  strictly smaller compared a lattice-refined candidate with an unrefined polish of the witness
  basin.  Under identical polish and lattice refinement the witness basin is `8.6e-6` better.
