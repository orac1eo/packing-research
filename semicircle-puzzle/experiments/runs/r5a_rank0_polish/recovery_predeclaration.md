# Arm A recovery predeclaration

Both 180-second continuation calls timed out before the 60-round function
returned. Its logs contain intermediate improvements that the original
caller could not persist. The original script is archived as
`solver_snapshot.py`. The drivers were interrupted during final audit before
either could start annealing an unchanged warm start. The timeout artifacts
are finalized separately without another search.

Replay both continuations from their original pool files for up to 24 seconds
each with the same target, cap and initial penetration depths. Use the new
incumbent callback to write each cap-feasible improvement immediately. Feed
the best verified file from each replay to that rank's two anneals. Use seeds
501 and 502, the same cap and temperature schedule, and a matched 107-second
wall budget for each anneal. This change spends the rest of the original
840-process-wall-second allowance on early-state recovery and matched search.
The initial calls consumed 180.002 and 180.633 process-wall seconds. The
planned total with both replays and all four anneals is 836.635 seconds.

```bash
.venv/bin/python experiments/r5_basins.py --rank 0 --prefix r5a_recovery --polish-seconds 24 --anneal-seconds 107
.venv/bin/python experiments/r5_basins.py --rank 6 --prefix r5a_recovery --polish-seconds 24 --anneal-seconds 107
```

Both seed-501 searches wrote their search and checkpoint records before the
drivers were interrupted during post-search audit. Their source revision is
archived as `solver_replay_snapshot.py`. To avoid delaying the remaining
searches behind the audits, run seed 502 directly from the same sealed replay
candidate files. Finalize the four annealing audits after both searches.
The 107-second budgets and all annealing parameters remain the same.

```bash
.venv/bin/python experiments/r5_basins.py --rank 0 --prefix r5a_recovery --anneal-seed 502 --anneal-seconds 107
.venv/bin/python experiments/r5_basins.py --rank 6 --prefix r5a_recovery --anneal-seed 502 --anneal-seconds 107
.venv/bin/python experiments/r5_basins.py --rank 0 --prefix r5a_recovery --finish-run s501
.venv/bin/python experiments/r5_basins.py --rank 6 --prefix r5a_recovery --finish-run s501
.venv/bin/python experiments/r5_basins.py --rank 0 --prefix r5a_recovery --finish-run s502
.venv/bin/python experiments/r5_basins.py --rank 6 --prefix r5a_recovery --finish-run s502
```
