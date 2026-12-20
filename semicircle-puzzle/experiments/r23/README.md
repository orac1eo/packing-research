# Joint block projection and orientation search

Use a C++17 compiler and the [round 14 geometry dependencies](../r14b/README.md).
Start in the puzzle directory. Use fresh directories for diagnostics.
The pilots use the archived NumPy banks and reject output path reuse.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r19:experiments/r21:experiments/r23:experiments/r24
.venv/bin/python experiments/r23/radius.py experiments/runs/repeat23a
.venv/bin/python experiments/r23/radius_rank.py experiments/runs/repeat23a
.venv/bin/python experiments/r23/projection.py experiments/runs/repeat23projection
.venv/bin/python experiments/r23/calibrate23.py experiments/runs/repeat23calibration
.venv/bin/python experiments/r23/join23.py experiments/runs/repeat23join
.venv/bin/python experiments/r23/rank23.py experiments/runs/repeat23rank
.venv/bin/python experiments/r23/nearby.py experiments/runs/repeat23support
for seed in 2301 2302 2303 2304 2305 2306 2311 2312
do
    .venv/bin/python experiments/r23/pilot23.py "$seed" --run-id "repeat_$seed"
done
```

For a fit B and target y, split the columns into retained integers I
and relaxed coordinates J. Orthogonal projection away from the span
of J minimizes the residual over those coordinates. Compute the
integer transform after projection. Keep pair inequalities independent
of J and balanced wall combinations using only remaining bodies.
Both projected and full searches use finite residual balls and a
limited number of wall combinations. Truncated projections remain
eligible unless the other block has a complete empty list.

The block join logs the angle bank index, tilt branch, distinct AB
keys, AB truncation, distinct BC keys, BC truncation, intersection size,
retention decision, full preliminary count and full corrected count.
Each key is the tuple of common integer increments in original grid
order. The full search runs separately. The calibration compares
the original projection with centering at a vertex of the five fixed
wall inequalities. The latter changes the fitting metric only.

The shared round 19 implementation acquired two default-preserving hooks
during these experiments. Early manifests predate these changes. The
projection routine later exposed its basis for the join. The final
code also normalizes Python import ordering. Pilot coverage varies
with system load. Use the hashes in each run to identify the original
inputs, and the archived counts for the measured coverage.
