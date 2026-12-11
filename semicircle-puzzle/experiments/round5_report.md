# Round 5 report

Three gpt-6.2-sol agents ran the arms declared in round5.md. All candidates
originate from our independent random starts. The comparison reference is the
server-accepted round-4 repair at radius 2.948528852472775, rank 14 of 49 at
the round-start leaderboard read. The leader remained at 2.9485269238856113.

## Ordinary annealing replication

The accepted file was the unchanged best output in each of seeds 503, 504
and 505. The searches proposed 1,302, 1,122 and 1,196 moves respectively.
Including initialization, wall times were 121.60, 121.43 and 120.85 seconds.
Each loop had a 120-second limit. All three candidates have SHA-256
29a055a9a246caccb403b870c54e7d8a62143f546069e70dfebd1016ade7260d.
Pinned validation and independent audits confirmed the known overlapping,
officially valid geometry. These seeds provide no evidence of improvement.

## Budget and checkpoint correction

The two 180-second tolerance continuations hit their wall deadlines before
the 60 requested polish rounds completed. The original API returned its best
placements only on function completion. The deadline therefore left the
drivers with their original warm starts despite better intermediate scores
in the logs. These timeouts remain in their original run directories.

An optional on_incumbent callback was added to tolerance_polish to persist
every improving, officially valid, cap-feasible placement immediately.
The default calling convention is preserved. A documented recovery allocated
24 seconds per source to replay early iterations, then 107 seconds per
annealing seed. This used the original overall budget with changed stage
allocations. The recovery is exploratory and is reported separately.

All four final annealing files retain thirty contact edges and their
respective source graph at clearances 0.0001, 0.001 and 0.002. The rank-0
files match the round-1 structure. The rank-6 files match the attributed
public witness graph, used only for comparison.

The recovered original-graph source scored 2.948618228209966 and its two
annealing outputs scored 2.9486165113029177 and 2.948614716457032.
The seed-44 source scored 2.9486445920855298 and its two annealing outputs
scored 2.9486414290379557 and 2.9486405971025813. These values are well above
the server incumbent. The originally intended 60-round comparison remains
incomplete. All eight A runs reached their wall deadlines, with saved
warm starts or intermediate checkpoints. Their total search wall time was
836.673 seconds, within the aggregate allowance after replay reallocation.
The exact CLI and independent audits covered 108 checkpoint files and eight
final files. A's post-search validation wall times summed to 1,289.322 seconds
across concurrent processes, additional to its search budget.

## Direct area model and grid projection

The linear programming pilot made 14 proposals and accepted three continuous
steps. Its initial predicted radius was 2.9485268584483397. Exact containment
at the trial center required radius 2.948537459864715. The shape at zero-based
index 1 switched its controlling diameter endpoint. The model used only the
currently farthest endpoint's gradient. Exact validation rejected the step.

One continuous feasible state reached 2.94852881735261. It produced no better
valid six-decimal file. Deterministic rotation/translation phase projection
of the starting independent candidate did find a better grid file at
2.948528837136022. The gain is 0.0000000153367532. It is attributed to
requantization of our own construction. This provides no evidence that the
continuous area method improves the final score.

The search reached its 300-second deadline. A key typo in summary generation
then raised an exception after the candidate, pinned validation and audit had
been saved. Those artifacts recovered the result. Exact total wall and CPU
times were lost. The continuous phase recorded 106.188 wall seconds and
110.756 CPU seconds. The runner was corrected with its executed version
preserved. Across A and B, search wall time was 1,200.554 seconds, plus the
300-second C search and small final-iteration overhead.

The server accepted the C candidate at exactly 2.948528837136022 under
Grid Phase Refinement, submission b8c3f673-2cf8-4f44-8b6b-d7774889d460.
Its independent audit shows overlap. SHA-256 is
fd74b37e49b7ea367d00ade6eeef300d5a4518b34e340d9c75aeb6b79e15b6b3.

## Next hypothesis

Constrain both diameter endpoints in each linear subproblem and cache the
area Jacobian when a rejected step leaves the base pose unchanged. These
changes address the measured failure and repeated derivative cost. Compare
the corrected area method and deterministic grid projection while retaining
the server-accepted file as a fallback.

## Reproduce the submitted grid file

Run from the puzzle directory with the locked environment. This replays the
winning zero-based Halton phase directly and verifies the exact JSON bytes.

```bash
.venv/bin/python - <<'PY'
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

from semipack.io import read_candidate, sha256_file, write_candidate

pilot = run_path("experiments/r5_area.py")
keys = ("x", "y", "theta")
np = pilot["np"]
source = np.array([[p[key] for key in keys] for p in read_candidate(pilot["SOURCE"])])
phases = pilot["Halton"](d=3, scramble=False)
phases.fast_forward(35468)
rows, _ = pilot["rounded_phases"](pilot["State"](source, np.zeros(2), 0.0), phases.random(1))
placements = [dict(zip(keys, row.tolist(), strict=True)) for row in rows[0]]
reference = Path("experiments/runs/r5c_area_slp/candidate.json")
with TemporaryDirectory(dir="/tmp") as scratch:
    replay = Path(scratch) / "candidate.json"
    digest = write_candidate(replay, placements)
    assert replay.read_bytes() == reference.read_bytes()
    assert digest == sha256_file(reference)
    print(digest)
PY
```

For full historical runs, use the commands in the run manifests in a
disposable copy with the output directories available. Restore
`solver_snapshot.py` or `solver_replay_snapshot.py` from
`r5a_rank0_polish` to `experiments/r5_basins.py` for the corresponding Arm A
manifests. The original timeout runs used the base solver revision `6539e11`,
and the recovery runs used the solver with the incumbent callback. Apply
`r5b_ordinary_s503/runner_as_executed.patch` with `patch -p0` from the puzzle
directory to recover the Arm B runner bytes. Restore
`r5c_area_slp/solver_executed.py` to `experiments/r5_area.py` for the original
Arm C run, including its recorded summary error. The snapshot and patch paths
are relative to `experiments/runs/`. Wall-clock runs can evaluate different
numbers of proposals on replay.
