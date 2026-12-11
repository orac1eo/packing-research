# Server repair and successful submission

The original fourth-round candidate passed the pinned scorer but the server
rejected pair (1, 9). Authentication succeeded. A deterministic enumeration
of 441 joint moves on those two shapes kept every polygon area below 0.996e-6
and required the rejected pair's area to be at most 0.990e-6.

Eleven moves satisfied those caps. The best file scored 2.948528852472775,
passed the independent audit as geometrically overlapping and passed the
server's validation endpoint at exactly the same score. The enumeration took
6.599 seconds wall time and 6.958 CPU seconds, within its 60-second budget.

The submission under Six-Decimal Grid Annealing succeeded with ID
0007a7cc-6d81-4a22-a742-74919c178505 and placed 14th of 49. The previous
accepted radius was 2.948529100731733. Validation, candidate hash and
post-submission leaderboard evidence are saved beside this note.

Reproduce from the repository directory in a fresh copy of this run directory.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python experiments/runs/r4_submission_repair/repair.py
.venv/bin/semipack validate experiments/runs/r4_submission_repair/candidate.json
```

All 66 project and upstream tests passed. Ruff passed for the repair script.
The original candidate and the unsuccessful server check remain documented.
This was a bounded submission repair. No additional research round was run.
