# Reproducing the alternate branch

Run the strict and graph verifiers from the puzzle root with Python 3.11
or later. They need only the standard library. The second command
also checks the strict proofs. It should print 30 edges for each
packing, degree-product sums 583 and 584 and one changed edge.

```sh
python3 -I experiments/r36/verify36.py
python3 -I experiments/r36/graph_certificate.py
```

The strict labels follow round 12. In the grid search, positions in
`alternate.ORDER` index the recentered seed 44 rows from round 35.
The exchange of indices 1 and 3 in round 35 puts the double support at
index 1. The subsequent reflection of the entire coordinate system
in `canonical` aligns the supported block and preserves its geometry.
The partial reflection in `switch.py` changes the packing itself.

## Optimizer replay

Use the locked environment in the root README and the optional
[round 14 dependency](../r14b/README.md). The following commands
read the archived inputs. The scan, search and certificate generators
refuse to reuse run directories. For a complete replay use an isolated
copy with the generated directories moved aside. Run the two
[round 35 B searches and controls](../r35b/README.md) before branch.py.
The original C selection took place during the B search. To reproduce
that exact input list, expose only the six B layouts named in
[r35c_inequalities](../runs/r35c_inequalities/manifest.json) while
running branch.py, then restore layout_6010.json for recheck.py.

```sh
export PYTHONPATH=experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r35/stationary35.py
.venv/bin/python experiments/r35/branch.py
.venv/bin/python experiments/r35/recheck.py
.venv/bin/python experiments/r36/alternate.py
.venv/bin/python experiments/r36/switch.py
.venv/bin/python experiments/r36/tighten.py
.venv/bin/python -I experiments/r36/graph_certificate.py --generate
.venv/bin/python experiments/r36/figure.py
.venv/bin/python experiments/r36/grid36.py 3600 experiments/runs/r36b_control
for i in 3601 3602 3603 3604 3605 3606
do
    .venv/bin/python experiments/r36/grid36.py "$i" "experiments/runs/r36b_s$i"
done
.venv/bin/python experiments/r36/replay.py
for i in 3611 3612 3613 3614
do
    .venv/bin/python experiments/r36/grid36.py "$i" "experiments/runs/r36c_s$i"
done
.venv/bin/python experiments/r36/revalidate.py
```

Shards ran concurrently in each arm. The seed selects a deterministic
partition. Wall limits make the C prefix hardware-dependent. The
[launch patch](launch.patch) recovers the initial sources of the
round 35 A/C runs, round 36 A profile, B pilots and B replay before
formatting and the addition of C. Apply it with `patch -p0 < experiments/r36/launch.patch`
in a disposable copy for source digest comparison. Use the current
grid36.py for C. Absolute script paths in manifests are stored relative
to the puzzle root. The graph verification uses existing axes for
nonedges and pairwise interior witnesses stored in points_a.json and
points_b.json. The generator uses floating-point polygons to propose
points. The checker ignores those polygons and verifies membership
in the actual half disks.
