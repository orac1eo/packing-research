# Round 17 A · Denser radial certificate

The [weights](../runs/r17a_bound/2.834_210a.txt) exclude every packing
with disjoint interiors at radius **2.834**. They contain 206 positive
weights. The [proof](../../paper/r17bound.tex) also gives a lower bound
of **2.8310566** under exact polygon-area and containment comparisons.
Neither number is a computed competition score.

## Verification

Run from the puzzle directory. Either C++17 checker can verify
the strict bound from the plain-text weights.

```bash
witness=experiments/runs/r17a_bound/2.834_210a.txt
c++ -O3 -std=c++17 experiments/r13a/check.cpp -o /tmp/r17a_verify
/tmp/r17a_verify "$witness"
c++ -O3 -std=c++17 experiments/r17a/replay.cpp -o /tmp/r17a_integer
/tmp/r17a_integer "$witness"
.venv/bin/pytest -q tests/test_r17a.py
```

The first path uses the C library only to propose inverse cosine
indices and checks the inequalities by integer products. The second
uses integer interpolation with 65,536 buckets and eight fractional
bits. The proposed cosine index is between 0 and 1,000,000. Each
positive index must pass the same integer lower bound, even if the
interpolation is inaccurate. Both programs use the same Taylor bounds,
pose intervals and split rule. They share the underlying mathematics.
The [first path](../runs/r17a_bound/2.834_210a.check) completed in
156.74 CPU seconds and 156.80 wall seconds. The [integer replay](../runs/r17a_bound/2.834_210a.replay)
took 183.62 CPU seconds and 183.67 wall seconds. A separate round 13
`-DINTEGER_ONLY`
[bisection replay](../runs/r17a_bound/2.834_210a.integer) terminated
with status 143 before a result or CPU measurement. Both completed
paths give

```
R in microunits 2834000 rings 206 boxes 6823297 leaves 3410796
15 * minimum 20000000003539605 > capacity 19999999996000000
```

The small Python tests check the archived comparison, rational constants
for the polygon transfer and the area of the extremal quarter-turn
intersection by numerical integration. Run the C++ checks separately
for full proof replay.

## Search and ablation

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=experiments/r13a
.venv/bin/python experiments/r17a/weights.py 2.834 210 /tmp/r17a_repeated.txt
cmp /tmp/r17a_repeated.txt experiments/runs/r17a_bound/2.834_210a.txt
.venv/bin/python experiments/r17a/split.py
```

The [manifest](../runs/r17a_bound/manifest.json) allowed adaptive
selection. We stopped after the first successful fit and a separate
integer-count probe. The [fit](../runs/r17a_bound/2.834_210a.log) used
42.56 CPU seconds and 42.64 wall seconds. Each iteration reports
the iteration number, rows, sampled objective, objective divided by
minimum sampled charge, and process CPU seconds. Constraints near
the active set were refined by a contracting two-dimensional mesh.

The [split probe](../runs/r17a_bound/split.log) took 10.66 CPU seconds
and 10.65 wall seconds. At radius 2.836, with 100 trial rings, define
an outer profile by a distance lower cutoff and an orientation upper
cutoff. Let m be its zero-one indicator. If at most k pieces are
outer, charge at least 1 + g(k/15 − m) to each pose for some g ≥ 0.
The total charge is at least 15. For the complementary branch replace
the parenthesis by m − (k+1)/15. Each LP minimizes the sum of ring
weights. A proof would need an objective below 15 on both branches
and full interval verification. All 20 definitions selected k = 10.
The first branch stayed above 15.00050 versus 15.00212 without a
split. No certified bound follows from this probe.

The first execution hashes in the logs precede import sorting by Ruff.
The [replay log](../runs/r17a_bound/reproduction.log) records the
sorted sources. Verification and replay are timed separately from
the original search.
