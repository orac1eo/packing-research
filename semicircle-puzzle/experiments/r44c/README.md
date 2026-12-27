# Can repeating template poses escape the known graphs?

The [plan](plan.md) fixes the hypothesis and selection rule. The
independent strict A and B witnesses from round 36 give 15 templates
each. Each pilot uses a single witness. The common 144 rotations and
their compositions with reflection across the horizontal axis give
4,320 vertices. The objective is the sum of squared translative
penetrations. Common rotation preserves clearance, so we only need
to evaluate the first phase in each block of the matrix.

We perturb 6 to 15 of the original template indices by random
dihedral actions. Both treatments start at the same vertices and
visit positions in the same random order for up to 12 sweeps.
Each step replaces one vertex by its best alternative if that
improves the objective by more than 1e-12. The fixed control can
choose only among the 288 poses of the original template. Free
exchange may choose any vertex. A 15-set with maximum penetration
at most 0.32 passes to unrestricted L-BFGS relaxation. This cutoff
allows substantial overlap and is only a construction heuristic.

Each treatment's pool merges sorted centroid distance lists within
0.012 in maximum norm. We polish successful replacements in a pool
of 24 and also consider starts with a radius proxy at most 2.955.
All 158 polished checkpoints are optimizer diagnostics. We use
the numerical enclosing radius, allowing residual pair penetration
up to 1e-6 for print selection. The files in the check directories
contain the actual printed coordinates, pinned CLI results and
independent audits.

| Pilot | Pairs | Lower initial energy after free exchange | Relaxed free / fixed | Polished free / fixed | Printed free / fixed |
| --- | ---: | ---: | ---: | ---: | --- |
| [4421](../runs/r44c_check4421/result.json) | 50 | 48 | 49 / 35 | 43 / 33 | 2.948737498700006 / 2.9487116297537184 |
| [4422](../runs/r44c_check4422/result.json) | 64 | 63 | 64 / 35 | 48 / 34 | 2.948681137848934 / 2.9838868806814185 |

All 113 relaxed free selections used repeated templates. All six
prints passed the frozen scorer with genuine geometric overlap.
The best free checkpoint used 14 templates, with numerical radius
2.9486811314942236 and minimum clearance −2.921e-7. Its [print](../runs/r44c_check4422/reuse_40.json)
remained above the accepted score. The best eligible free checkpoint
whose graph signature differed from both references used 10 templates
at trial 17 of 4421. Its [print](../runs/r44c_refine/distinct.json)
scored 2.9545213139687396. Trial 34 of 4422 was also printed under
the distance criterion, scoring 2.9600010381283157.

The round 35 B graph signature uses pairs and wall distances within
0.0001, followed by five rounds of color refinement. Different
signatures establish different threshold graphs. Equal signatures
alone cannot prove isomorphism. Three eligible checkpoints below
2.948981 matched A and one matched B. Further [linearized contact
steps](../runs/r44c_refine/result.json) brought all four within
0.0014 in sorted centroid distances of a reference, preserving the
respective graph signatures. Residual penetrations of 2.97e-6 to
3.47e-6 exclude these final diagnostics from print selection.
We found no new competitive graph.

## Smaller dictionaries

For each small dictionary, join two vertices if their numerical
penetration is within the chosen limit. Check that the adjacency
matrix is invariant under the two group generators. Every clique
can then be transformed to place a copy of its smallest template
at the identity phase. We enumerate anchored 15-cliques by
greedily coloring the candidate subgraph and branching in reverse
color order. A prefix with fewer colors than missing vertices
cannot complete the clique. Repeated copies remain permitted.

[Enumeration](../runs/r44c_cliques/result.json) completed for both
witnesses and 4, 6 and 8 rotations at limits 1e-8 and 0.015.
Each had just the original anchored clique. At 12 rotations only A
at 1e-8 completed, with the same outcome. Seven larger cases ended
early. Time checks occur every 1,024 nodes and individual two-second
stops can overshoot. The full run used 21.24 of 22 CPU seconds.
This checks finite floating-point graphs only.

## Replay

Run in the puzzle directory. The archived pilots used wall time
and omitted the replay limits below. These commands replay their
actual trial counts. The clique source subsequently received two
lint edits. The included patch restores the run hash.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=experiments
.venv/bin/python experiments/r44c/search.py 4421 experiments/runs/r44c_replay4421 --limit 50
.venv/bin/python experiments/r44c/search.py 4422 experiments/runs/r44c_replay4422 --limit 64
for seed in 4421 4422; do
  .venv/bin/python experiments/r44c/compare.py "experiments/runs/r44c_replay$seed" "experiments/runs/r44c_compare$seed"
done
patch -s experiments/r44c/cliques.py -o /tmp/cliques44.py < experiments/r44c/initial.patch
.venv/bin/python /tmp/cliques44.py experiments/runs/r44c_replay_cliques
# This diagnostic uses the original archived checks.
.venv/bin/python experiments/r44c/refine.py experiments/runs/r44c_replay_refine
.venv/bin/pytest -q tests/test_copies44.py
```

Pilot wall times were 295.76 and 294.75 seconds. Their CPU times
were 167.83 and 175.34 seconds. Checks, small dictionaries and
refinement used 115.96 CPU seconds together. SciPy warned that the
single-thread option was forwarded directly to HiGHS.
