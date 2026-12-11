# Semicircle Packing Research

**Current accepted result after round 6.** The server scores
`solutions/round6_official.json` at **2.948528545771991**, rank 14 of 49,
under `Endpoint-Aware Area Optimization`. Its true semicircles overlap.
Read [round 6](experiments/round6_report.md) for the improvement, and
[round 5](experiments/round5_report.md) for replications, timeouts and the
containment-model diagnosis.

Research workspace for the [Paradigm Shape Packing puzzle](https://www.optimizationarena.com/packing/about):
place 15 freely oriented unit semicircles in the smallest enclosing circle.  The pinned official
scorer, the reproducible Python environment, the validation command, the baseline and a clearly
attributed public candidate are in place. The experiment ledger preserves each search round.

**Competition standing on 2026-12-11 at 11:34 UTC.** The server has accepted
three independently generated files under the strategy name `basin hopping`.
The best submission, `solutions/round2_official.json`, ranked 15th of 49 with
radius `2.948529100731733`. The first-place radius was `2.9485269238856113`.
The strict construction, `solutions/round1_strict.json`, scores `2.9486927369055542`
locally. See [candidate provenance](solutions/SOURCES.md) for all three submissions.
The [round 3 correction](experiments/round3_ceiling.md) supersedes estimates in
[TOP1_BRIEF.md](TOP1_BRIEF.md) of how much either known basin can still improve.

**Round 4 local results.** The [parallel pilot](experiments/round4_report.md)
produced an officially valid file at `2.9485287811255088` and a strictly
feasible file at `2.9486915500841335`. Both await server verification.
An independent archived random start also recovered the contact graph of
the attributed public witness.

**Submission update, 2026-12-11.** The server rejected the original round-4
file at contact (1, 9). A bounded grid repair produced an accepted radius of
`2.948528852472775` under `Six-Decimal Grid Annealing`, placing 14th of 49.
See [provenance and submission ID](solutions/SOURCES.md).

**Round 5 submission.** Grid Phase Refinement improved the accepted score to
`2.948528837136022` and retained rank 14 of 49. The [round report](experiments/round5_report.md)
records three unsuccessful annealing replicates, an incomplete basin comparison
and the small gain from deterministic grid projection of our own construction.

## Start here (for the next agent)

1. [AGENTS.md](AGENTS.md) -- workspace rules, the two standards (officially valid against strictly
   feasible), and the Git scope.
2. [program.md](program.md) -- the experiment loop: predeclare, run one bounded round, record,
   report.
3. [TOP1_BRIEF.md](TOP1_BRIEF.md) -- what the problem actually is now, what has been tried and
   failed, and what can still move the rank.
4. [RESEARCH_PLAN.md](RESEARCH_PLAN.md) -- geometry, research standards, paper outline.
5. The round reports: [round 1](experiments/round1_report.md), [round 2](experiments/round2_report.md),
   [round 3](experiments/round3_ceiling.md).

The project does not configure or store model credentials.  If automatic Paradigm submission is
desired, provide the Puzzles API key to your local agent through a private environment variable named
`PARADIGM_PUZZLES_API_KEY`; never paste it into a tracked file, prompt transcript, command line
argument, or run log.  MiniMax authentication uses a separate credential.

This folder is a subdirectory of the Git repository at its parent path.  Keep agent edits, commits,
resets, and worktrees scoped to `semicircle-puzzle/`; check `git rev-parse --show-toplevel` before
any Git operation.

## What is established

| | our basin | public witness basin |
| --- | --- | --- |
| strict radius (same polish and lattice refinement) | 2.948693367 | 2.948684800 |
| best officially valid radius known | 2.948528980 (submitted 2.948529101) | 2.948526924 |
| tolerance gain actually realised | 1.644e-4 | 1.578e-4 |

- The board's top fifteen all share `2.94852`; their spread is `2.2e-6`, which is the scale of the
  tolerance exploitation and not of the packing.
- The two basins differ by `8.6e-6` in the strict radius (the witness's is smaller) and by
  `5.8e-6` in the realised gain (ours is larger), so they end up `2.1e-6` apart.
- A polish with one fixed penetration margin per contact does not give a usable ceiling, so there is
  no reliable estimate of how much tolerance gain is left in either basin.
- The concrete target for a new basin: strict radius at most `2.948685` with a realised gain of at
  least `1.6e-4`, which would score about `2.9485204`, `6.5e-6` below the record.

## Reproduce

```bash
uv sync --locked --cache-dir .cache/uv
.venv/bin/pytest -q tests vendor/official/tests
.venv/bin/ruff check src tests experiments/*.py
.venv/bin/semipack validate vendor/official/solution.json
.venv/bin/semipack validate solutions/published_rorz.json
.venv/bin/semipack validate solutions/round1_strict.json
.venv/bin/semipack validate solutions/round2_official.json
```

The official baseline scores `3.5`.  The attributed public candidate scores `2.948526950912552` under
the pinned local scorer; it is prior art, not an original result of this project.  The numerical area
lower bound is `sqrt(7.5) = 2.7386127875...`; it does not prove optimality.  See
[solutions/SOURCES.md](solutions/SOURCES.md) and [UPSTREAM.md](UPSTREAM.md) for provenance.

The round-2 and round-3 pipelines, with the exact arguments used, are in
[experiments/round2_report.md](experiments/round2_report.md) and
[experiments/round3_ceiling.md](experiments/round3_ceiling.md); every run directory carries its own
`manifest.json` with the command line.

## Repository map

| Path | Purpose |
| --- | --- |
| `vendor/official/` | Unmodified scorer snapshot at commit `78a78626f098cd236f3a09bb2cb242f72951599d` |
| `src/semipack/` | Research package: exact clearance geometry, penalty model, compiled kernel, basin hopping, tolerance polish, lattice search, submission adapter |
| `tests/` | Regression tests for geometry, scoring parity, the pool, the tolerance target, the area cache and the rounding search; upstream tests stay under `vendor/official/tests/` |
| `solutions/` | Attributed published input, verified candidates, provenance |
| `experiments/` | Predeclarations, round reports, append-only ledger, per-run artifacts, submission records, leaderboard snapshot |
| `paper/` | English arXiv-style paper source and figures |

## Handover notes

- The pools under `experiments/runs/r2_pool_s{43,44}/pool/` hold 11,524 relaxed states (48 MB).
  Only the 150 the ranking consumed are tracked; the rest are regenerable from the seeded run
  manifests.
- The API key is never stored in this repository.  `experiments/tmp/` is gitignored scratch space.
- No TeX engine was available on the machine that produced the paper, so `paper/main.tex` has been
  checked statically (balanced braces and environments) but never compiled; see
  [paper/README.md](paper/README.md).
- A numerical construction is an upper bound; global optimality requires a separate proof, and none
  is claimed.
