# Round 6 predeclaration

Round 5 found a small accepted grid-projection gain but the area-based linear
program incorrectly predicted containment across a diameter endpoint switch.
This round tests the specific correction with the original round-4 accepted
file as input, preserving the comparison with round 5.

One deterministic pilot, at most 420 seconds of search on one numerical
thread, uses both diameter endpoints as constraints and an arc-support
constraint where its branch can be active inside the trust box. Reuse area
Jacobians at unchanged base poses across trust-radius rejections. Allocate
up to 300 seconds to continuous polish, the remaining time to deterministic
grid projection. Targets start at 0.996e-6 then 0.990e-6 if time permits.

Hypothesis: these endpoint constraints reduce rejected containment steps and
produce a better pinned score than 2.948528837136022 after six-decimal
projection. Compare continuous progress, exact feasible grid scores, accepted
and rejected steps, CPU and wall time. Preserve checkpoints and failures.
Input is experiments/runs/r4_submission_repair/candidate.json. It is
independently generated. Public coordinates remain comparison-only.

Freeze code hashes and settings before execution. Use exact CLI scoring,
independent audit and candidate hash before acceptance. Only an improving,
server-validated file is eligible for automatic submission. This finishes
the current research stage after reports and tests, followed by a GitHub push.
