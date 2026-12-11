# Round 5 predeclaration

Start from revision 6539e11 and the accepted file at
experiments/runs/r4_submission_repair/candidate.json, radius
2.948528852472775. Independently recovered witness-graph seed is
experiments/runs/r4a_pool_diverse/candidate_00006.json. Public coordinates are
comparison controls only. All retained files require pinned CLI validation,
hash and independent audit. Server validation gates tournament submission.

Three gpt-6.2-sol agents run independent arms on the shared eight-logical-CPU
host with one numerical thread each. Preserve individual run manifests before
execution, including input and code hashes. Use unique directories. Each run
records CPU time and wall time, including failures. The parent merges the ledger.

* A. The independent seed-44 graph can reach a lower valid radius than our
  original graph with the same tolerance continuation pipeline. Compare the
  round-4 rank-6 and rank-0 pool candidates. Each receives up to 180 seconds of
  continuation polish at target 0.985e-6 and cap 0.996e-6, followed by
  independent 120-second annealing runs at seeds 501 and 502. Maximum 840
  process-wall seconds across both sources. Preserve any better warm-start
  input. Report final graph identity and best official scores.
* B. Multiple ordinary grid-annealing seeds improve the server-accepted
  incumbent. Seeds 503, 504 and 505, 120 seconds each, same initial accepted
  file, cap 0.996e-6 and temperatures 2e-7 to 1e-9. Budget 360 seconds.
  All final files, including unchanged sources, are scored and retained.
* C. Direct polygon-area linearization improves on penalty-based grid search
  near the accepted incumbent. A sequential linear programming pilot uses
  finite-difference polygon-area and containment constraints, bounded trust
  steps, exact area rechecks and six-decimal verification. One deterministic
  300-second pilot. Preserve feasible incumbents and count rejected proposals.
  Compare its verified improvement and compute to B, explicitly noting the
  unequal individual run budgets.

The round's search budget is 1,500 process-wall seconds, plus development,
tests and final validation. At most 120 additional seconds may repair rejected
server contacts using a bounded grid enumeration. Save all unsuccessful
attempts. Stop at this stage boundary and report the next hypotheses.

Submit the best improving independent candidate that passes the server.
Respect the cooldown and compare candidate hashes against submission records.
After tests and a report, create a local commit and push this completed stage
to the configured GitHub upstream as authorized by the user.
