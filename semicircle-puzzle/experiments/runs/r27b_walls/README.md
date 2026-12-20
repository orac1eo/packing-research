# Omitted wall triples in the round 26 trials

We reran the three deterministic lists of orientation, tilt and residual
radius, keeping one basis cache for each sign of the orientation increment.
The search used the original ten wall triples in its triangular enumeration.
We measured the actual enclosing circle and all 30 local polygon contact
areas of every leaf before the remaining 45 triples could discard it.
The [manifest](manifest.json) pins the scripts, input grids, trial counts
and archived diagnostic prefixes. Those 28 diagnostic leaves matched in
angle, tilt, radius rounded to 12 decimals and area rounded to 14 decimals.
Each replay produced the same leaf count as its original run. Node counts
differ because basis reuse changes enumeration order. Original runs
retained only the prefix geometry, so we cannot compare all leaf identities.

| Frame | Trials | Nodes | Leaves | Passed the 30 local area tests |
| --- | ---: | ---: | ---: | ---: |
| [172](frame_172.json) | 18,441 | 20,681,988 | 281 | 103 |
| [229](frame_229.json) | 17,665 | 42,998,915 | 185 | 142 |
| [345](frame_345.json) | 18,712 | 14,803,012 | 44 | 18 |
| Total | 54,818 | 78,483,915 | 510 | 263 |

Counts include repeats. No leaf passed all wall checks. The local tests
alone cannot establish official validity or strict nonoverlap.

## Which rows reject the leaves?

The initial ten balanced triples omitted bodies 2 and 4 on every leaf.
Each leaf violated 11 to 33 further rows at the 0.0002 microunit pad.
Among all 55 rows, exactly one was violated by every leaf. It balances
walls 0, 2 and 6, index 29 in the original unsorted dual table.
On just the 263 area passes, either (0,2,11) or (2,6,7) would also
suffice. The [minimum cover](result.json) takes a first uncovered leaf,
branches over its violated rows and recursively covers those remaining.
Every cover must take at least one of the rows in this branch list.

The most violated row's three labels matched the active supports at the
directly measured enclosing center on all 510 leaves, using absolute
distance tolerance 10⁻¹⁰. In the frame files, 1+ and 1− (ASCII `1-`)
label the positive and negative tangent endpoints of body 1. Other labels
refer to the curved side of each body. Predicted excess above the target
differed from measured excess by at most 0.000342 microunits. The smallest
observed excess was 0.213429 microunits overall and 0.290440 microunits
among the area passes. The observed errors are empirical. They do not
justify a general exclusion or substituting a single wall row for a final
full check. An ablation should promote (0,2,6) early, retain all final
checks and use new orientations to evaluate transfer.

## Reproduction

Use the [round 23 exports](../../r23/README.md) and the locked project
environment at the puzzle root.

```sh
export PYTHONPATH="experiments/r25:experiments/r26:$PYTHONPATH"
.venv/bin/python experiments/r27/walls27.py experiments/runs/repeat27b
.venv/bin/pytest -q tests/test_walls27.py
```

The run took 99.21 CPU seconds and 99.24 wall seconds. Each frame has
a 43 CPU second cap, so slower hosts may stop early.
