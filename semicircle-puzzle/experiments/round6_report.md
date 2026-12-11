# Round 6: endpoint-aware area optimization

The deterministic pilot declared in round6.md improved the pinned official
score to **2.9485285457719907**. Its file is solutions/round6_official.json,
SHA-256 7f0f91fac982bcb34a0960bebfb0727efaf117e2728be169d7855881c989e377.
It derives from our server-accepted round-4 construction. A refined continuous
state followed by six-decimal grid projection produced the winning file.
No public coordinates seeded this search.

## Model correction

Each linear subproblem constrained both diameter endpoints. An arc support
constraint was included where the curved-side branch could be active in the
trust box. Cached area Jacobians were reused after a rejection at the same
base pose. The maximum observed difference between linearized and exact
containment radius at the proposed center was 4.06e-12. Round 5's first
proposal had a difference of 1.06e-5.

The .996e-6 polygon target reached a best continuous feasible radius of
2.9485282798707884. Exact six-decimal projection produced the final
2.9485285457719907. The improvement over the accepted round-5 file is
2.9136403112417497e-7. Re-rounding the input alone had reached only
2.9485287176572674 during this run.

The tighter .990e-6 target failed to produce a feasible continuous state.
The pilot recorded 23 accepted continuous steps, 24 merit-rejected steps,
nine infeasible linear programs and 32 reused Jacobians. Exact final
polygon checks rejected 679 grid proposals, radius checks rejected 241,
and six grid improvements were retained.

## Validation and compute

The exact serialized file passed the pinned CLI and the independent audit.
The largest pinned polygon intersection is 9.957935845641496e-7.
The true-shape intersection upper bracket reaches 9.975678728440746e-7,
so the construction is geometrically overlapping. The smallest signed
clearance is -0.0009902188937776584.

Search used 420.011 seconds wall time and 440.402 reported CPU seconds.
Continuous search ended after about 79.95 wall seconds and projection used
340.061 wall seconds. Post-search validation and tests are additional.
The source- and run-specific manifests preserve exact commands and hashes.
All 71 project and upstream tests passed in a fresh locked environment.
Ruff passed and pinned upstream scorer hashes still match UPSTREAM.md.

The server accepted the file at 2.948528545771991 under
Endpoint-Aware Area Optimization, submission
90402d11-50b3-4512-b77e-6460dae1b3af. The post-submission public leaderboard
placed it 14th of 49. The receipt is
experiments/submissions/submission_20261211T135340Z_7f0f91fac982.json.

## Reproduction and follow-up

From the repository directory, use a fresh run ID.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
  .venv/bin/python experiments/r6_area.py --run-id r6_area_replay
.venv/bin/semipack validate solutions/round6_official.json
.venv/bin/pytest -q tests vendor/official/tests
.venv/bin/ruff check src tests experiments/*.py
```

The next hypotheses are to compare this corrected optimizer on the independent
seed-44 graph, and to optimize area targets per contact while preserving a
server-validation margin. The current single deterministic pilot establishes
an achieved improvement. It does not estimate the global optimum or a basin
ceiling.
