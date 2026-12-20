# Paired completion and quadratic contact search

The [round 37 bank](../r37/paired.py) records signed microradians
and relative coordinates in millionths as ten integers. The reference
used to encode the older offsets is the original round 9 B pose, even
though the new fit uses the refined round 35 B state. The alternate
input follows the mirrored ordering of round 36. The zero-based
branch numbers are 0 for seed 44 and 1 for the established branch.

## Reproduction

Use the locked project environment and the optional
[round 14 geometry package](../r14b/README.md). Run from the puzzle
directory. Use a disposable copy with the generated r37a, r37b and
r38 run directories moved aside to regenerate all results. The two
pilot drivers also accept `--out PATH` for individual replays with
the archived inputs. The separate bounded-repair proof has its own
[commands](../r37c/README.md).

```sh
export PYTHONPATH=experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r37/paired.py
.venv/bin/python experiments/r37/control.py
.venv/bin/python experiments/r37/diagnose.py
for seed in 3701 3702 3703 3704 3705 3706
do
    .venv/bin/python experiments/r37/pilot37.py "$seed"
done
.venv/bin/python experiments/r38/curved.py
.venv/bin/python experiments/r38/compare38.py
.venv/bin/python experiments/r38/accuracy.py
for seed in 3801 3802 3803 3804 3805 3806 3811 3812 3813
do
    .venv/bin/python experiments/r38/pilot38.py "$seed"
done
.venv/bin/pytest -q tests/test_paired37.py tests/test_repair37.py
```

Seeds choose disjoint parts of a sorted block within an arm. The
archived pilots ran concurrently. Each run stores its prefix length
because wall budgets depend on machine load. The comparison script
uses the nearest saved failures from round 37. Use the archived
search.json files for the original comparison. The first diagnostic
has an incorrect wall translation sign. Only r37a_corrected supplies
the fit. The two round 37 patches restore the initial driver before
the shared search function and the superseded diagnostic for historical
source comparisons. Apply them with `patch -p0` in an isolated copy.
The control driver later changed an unused variable from areas to
_areas. To verify its original digest use
`sed 's/q, _areas, _ =/q, areas, _ =/' experiments/r37/control.py | sha256sum`.

## Partial assignments

Let d denote the residual in upper triangular coordinates and write
t = t0 + Vd for the two estimated soft displacements divided by 400.
In each pair row the model asks for

    slack − g d ≥ tᵀ H t.

The solver restricts ‖t‖ to 820/400. A lower bound on the right side
is −h(820/400)² with h the negative part of the smallest eigenvalue
of H. This supplies the initial allowance for the joint linear cuts.
When k residual coordinates remain with squared norm budget L,
their image moves the current t by at most

    ρ = sqrt(L) ‖V[:, :k]‖₂.

The norm is the square root of the largest eigenvalue of a two by
two Gram matrix. The triangle inequality bounds the reachable
displacement. With eight or fewer free coordinates we also use

    (t + e)ᵀ H (t + e) ≥ tᵀ H t − 2ρ ‖Ht‖ − hρ².

The remaining linear slack can increase by at most sqrt(L) times
the norm of its remaining row. At k = 0 the two bounds reduce to the
fitted quadratic test. The 55 balanced wall inequalities stay linear.
Coupling between the two diameter angles uses the earlier discrete
tilt cost. The geometry checks and frozen judge remain separate.
