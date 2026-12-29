# Search order and partial residuals

## Reproduction

Use a fresh checkout without the round 46 outputs and install the
[optional dependency](../r14b/README.md). The [geometry](../r46a/README.md)
and [support](../r46b/README.md) studies have separate drivers.
The integer comparison uses both round 35 charts and the round 45
control archive. It requires no third-party placements.

```sh
export PYTHONPATH=experiments/r45:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:$PYTHONPATH
export PYTHONPATH=experiments/r46:$PYTHONPATH
.venv/bin/python experiments/r46/bench46.py
.venv/bin/python experiments/r46/prefix46.py
.venv/bin/python experiments/r46/limit46.py
.venv/bin/python experiments/r46/coverage46.py
for seed in 4631 4632 4633 4634
do
    .venv/bin/python experiments/r46/pilot46.py "$seed" &
done
wait
.venv/bin/pytest -q tests/test_batch41.py
```

The order comparison determines which basis is used on each branch.
Timing can change this choice. The stored benchmark and visited arrays
preserve the choices and prefixes used here. Pass `--out` with a fresh
path to repeat a pilot from the archived benchmark.

The following commands recover the two batch sources used for the
order and prefix measurements and the four pilots, before adding
the optional depth cap. Both versions have identical default semantics.

```sh
patch -s -o .cache/batch41.order.py experiments/r41/batch41.py <experiments/r46/batch41.patch
patch -s -o .cache/batch.order.cpp experiments/r41/batch.cpp <experiments/r46/batch.patch
sha256sum .cache/batch41.order.py .cache/batch.order.cpp
```

## Preserving the integer problem

Let B = QR be the thin QR factorization of the 31-column matrix mapping
free integer increments into residual coordinates. Reducing the basis
R⁻ᵀ gives a unimodular transform U of the dual lattice. Multiplying B by
U⁻ᵀ and reversing the columns exposes short dual directions first during
back substitution. The implementation checks the inverse against the
identity after rounding to integers. The chosen order affects the tree
size and any results truncated by caps. The comparison hashes sorted
absolute six-decimal layouts after decoding. In a complete run with
the same constraints, both bases should generate the same set.

## Early rejection

For a full norm limit r, decision depth j starting at one, and offset d,
keep the branch only if the squared norm committed so far is at most

```text
r² min(1, (j + d) / 31).
```

The native kernel stores the minimum budget that must remain after each
decision. The reserve decreases with depth. A future decision can spend
the reserve. The default has zero reserve everywhere. A partial screen
can discard real witnesses and must never be used for exclusion claims.
The replay computes the exact minimum radius for membership of each
known integer vector, then checks direct recovery through the kernel.

The solver comparison uses 15 archived layouts at their respective
official scores plus 10⁻⁹. The throughput test uses ranks 1250–1441
and 60000–60191 in each chart, zero based. Elapsed times for that
test exclude the shared matrix factorization. Neither test estimates
the probability of finding a new solution.
