# Semicircle Packing Research

Place fifteen freely oriented unit semicircles in the smallest enclosing
circle. This project compares strict nonoverlap with the polygon tolerance
used by [Paradigm Puzzles](https://www.paradigm.xyz/puzzles/packing/about).

[Read the English paper](paper/main.pdf) · [Final validation](experiments/final_validation.json) · [Provenance](solutions/SOURCES.md) · [Ledger](experiments/results.tsv)

## Results after round 11

**Rank 9 of 50 on December 20, 2026.** The server accepted the
[round 9 C construction](solutions/round9_accepted.json) with radius
**2.948527267062812**. See the [redacted receipt](experiments/submissions/submission_20261220T104300Z_a8f716009975.json)
and [post-submission standings](experiments/leaderboard_2026-12-20_after_r9c.json).

| File or reference | Radius | Status |
| --- | ---: | --- |
| [Strict construction](solutions/round11_strict.json) | 2.9486813439337256 | Minimum numerical clearance +2.11697e-9 |
| [Guarded competition file](solutions/round9_guarded.json) | 2.9485271915046716 | Local pass, formal submission rejected for overlap |
| [Best local file](solutions/round9_official.json) | 2.948527007600558 | Local pass, formal submission rejected for overlap |
| [Accepted competition file](solutions/round9_accepted.json) | 2.948527267062812 | Server rank 9 of 50, true overlap |
| [Public control](solutions/published_rorz.json) | 2.948526950912552 | Prior art by R. McMeekin |
| [Public leaderboard](experiments/leaderboard_2026-12-20_after_r9c.json) | 2.9485269238856113 | Leading score on December 20, 2026 |

The [annulus argument](paper/annulus.tex) proves a strict geometric
lower bound above 2.7708. It rules out equality in the elementary
area estimate of 2.7386127875. The optimal radius remains open.

## Reproduce

Use Python 3.11 or later, uv and a C++17 compiler for the grid search.
From this directory run the following commands.

```bash
uv sync --locked --cache-dir .cache/uv
.venv/bin/pytest -q tests vendor/official/tests
.venv/bin/ruff check src tests experiments/*.py
.venv/bin/semipack validate solutions/round9_accepted.json
.venv/bin/semipack validate solutions/round9_official.json
.venv/bin/semipack validate solutions/round11_strict.json
.venv/bin/python experiments/verify_final.py
```

The verifier checks upstream hashes, validates the three latest files and
both controls, runs independent geometric audits and regenerates the
two latest figures. [Paper build instructions](paper/README.md) cover
the compiled manuscript.

## Continue the research

Read [AGENTS.md](AGENTS.md), [program.md](program.md),
[RESEARCH_PLAN.md](RESEARCH_PLAN.md), [UPSTREAM.md](UPSTREAM.md)
and [solutions/SOURCES.md](solutions/SOURCES.md). The Git root is the
parent repository. Restrict edits and Git operations to this puzzle.

The [round 7](experiments/round7_report.md) results introduced smaller
contact polygons and improved the strict construction. [Round 8](experiments/round8_report.md)
jointly solved active constraints. [Round 9](experiments/round9_report.md)
tested angular choices. [Round 10](experiments/round10_report.md) and
[round 11](experiments/round11_report.md) retained the primary incumbent,
triggering the stopping rule. The strict solver improved again in round 11.
Use a new run ID for replay. Historical ceiling estimates in TOP1_BRIEF.md
were withdrawn in [round 3](experiments/round3_ceiling.md).

## Submission status

The server accepted arm C of round 9 after arms B and A failed remote
validation. Subsequent formal submissions of B and A were each rejected
for overlap. The [attempt records](solutions/SOURCES.md#official-submission-on-december-20-2026)
preserve the reported pairs. Arm C retained rank 9 of 50.

With the private environment variable
`PARADIGM_PUZZLES_API_KEY` configured, the following command checks the
verified queue and submits the best server-validated improvement.

```bash
.venv/bin/python experiments/submit_verified.py
```

It skips recorded hashes and non-improvements, respects cooldowns
and stops after one write. If the submission response is ambiguous,
reconcile the existing receipt before retrying. Never put a credential
in a command argument or a tracked file.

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
- The [paper](paper/main.pdf) includes numerical upper bounds and a
  separate geometric lower bound. Global optimality remains open.
