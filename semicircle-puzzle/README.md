# Semicircle Packing Research

An agent-ready research workspace for the [Paradigm Shape Packing puzzle](https://www.optimizationarena.com/packing/about): place 15 freely oriented unit semicircles in the smallest enclosing circle. The pinned official scorer, reproducible Python environment, validation command, baseline, and a clearly attributed public candidate are ready. **Round 1 has been executed and two independently generated candidates have been submitted; see [experiments/round1_report.md](experiments/round1_report.md).**

## Start here

1. Read [AGENTS.md](AGENTS.md) for workspace rules and [program.md](program.md) for the experiment loop.
2. Read [RESEARCH_PLAN.md](RESEARCH_PLAN.md) for the geometry, hypotheses, research standards, and paper outline.
3. Install MiniMax Code yourself, authenticate it for model `MiniMax-M4`, open this directory, and ask it: **"Read AGENTS.md and program.md, verify the baseline, then execute research round 1. Report the round before starting round 2."**

The project does not configure or store model credentials. If automatic Paradigm submission is desired, provide the Puzzles API key to your local agent through a private environment variable named `PARADIGM_PUZZLES_API_KEY`; never paste it into a tracked file, prompt transcript, command line argument, or run log. MiniMax authentication uses a separate credential.

This folder is currently a subdirectory of the Git repository at its parent path. Keep agent edits, commits, resets, and worktrees scoped to `semicircle-puzzle/`; check `git rev-parse --show-toplevel` before any Git operation.

## Reproduce the starting evidence

```bash
uv sync --locked --cache-dir .cache/uv
.venv/bin/pytest -q tests vendor/official/tests
.venv/bin/ruff check src tests
.venv/bin/semipack validate vendor/official/solution.json
.venv/bin/semipack validate solutions/published_rorz.json
```

The official baseline scores `3.5`. The attributed public candidate scores `2.948526950912552` under the pinned local scorer. This candidate is prior art, not an original result of this project. The numerical area lower bound is `sqrt(7.5) = 2.7386127875...`; it does not prove optimality. See [solutions/SOURCES.md](solutions/SOURCES.md) and [UPSTREAM.md](UPSTREAM.md) for provenance.

## Repository map

| Path | Purpose |
| --- | --- |
| `vendor/official/` | Unmodified scorer snapshot at commit `78a78626f098cd236f3a09bb2cb242f72951599d` |
| `src/semipack/` | Research package and official-score adapter |
| `tests/` | Adapter regression tests; upstream tests remain under `vendor/official/tests/` |
| `solutions/` | Attributed published inputs and later verified candidates |
| `experiments/` | Baseline evidence, append-only ledger, and future per-run artifacts |
| `paper/` | English paper source and figures, to be created after results exist |

The final research output should include the best independently generated six-decimal JSON, official and independent validation, a full experiment ledger, figures, and an English arXiv-style paper. A numerical construction is an upper bound; global optimality requires a separate proof.
