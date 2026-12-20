# A coupled displacement outside the rounding window

The previous bank allowed each of four relative centers to move by
at most two grid steps per component. Consider the eleven-row matrix
M in [the transfer calculation](../r19/transfer.py) at the restored
state. Its unknowns are the relative centers of 2, 8, 9 and 11,
the angle of 9 and the two continuous enclosing-center components.
Body 1 fixes the frame. The angles of 2, 8 and 11 are held fixed
in this diagnostic. Write b for the allowances at radius increment
0.374 microunits, z for the unknowns and s = b − Mz ≥ 0.

For positive weights w and cost ceiling L, the image of the simplex
wᵀs ≤ L has vertices M⁻¹b and M⁻¹(b − Leᵢ/wᵢ). In particular,
at L = 0.15, assigning the entire budget to (1,11) gives the following
[vertex](../runs/r19a_model/transfer.txt), in microunits.

| Center | x | y |
| --- | ---: | ---: |
| 2 | 9.582 | 0.494 |
| 8 | 0.064 | 0.075 |
| 9 | 2.848 | −7.887 |
| 11 | −6.614 | −7.504 |

The simplex statement is exact for this linear block. A vertex need
not satisfy the other contacts or the grid. We use the direction to
choose which offsets to generate.

## Enumeration

The [scan](scan.py) visits every signed orientation of body 1 in the
same range as round 15. Write q for the displacement of body 9 from
its unrounded position in the original Cartesian frame and set
h = 0.33473 qₓ − 0.94231 qᵧ. For its offsets within ±9 steps per
coordinate retain −2.2 ≤ h ≤ 9.2 and projected normal component in
[−0.84, 1.5]. Search the angle of 9 within two steps of nearest.
Body 8 uses a three-step window. For 2 and 11, project (1.14h, 0.05h)
and (−0.79h, −0.89h) respectively onto the grid and search a
three-step box around each. At least one of the eight offsets must
exceed two steps. This covers a selected region of the linear block.

Retain the cheapest such tuple per angle below 0.165, using the
original [round 15 price](../round15_report.md) at 0.36334 above
the unshifted reference. Only the two dominant angle-9 terms enter.
The [independent check](../../tests/test_r20.py) solves the primal
translation problem for all 15,453 tuples. The first check included
two small angular terms absent from the ranking and differed by up to
5.27 × 10⁻⁷ in price units. With the same terms the primal and dual
agree to 10⁻⁸. The test separately bounds the size of both omitted terms
on the saved bank. The integer fit still uses the full derivative.

The [solver](wide.py) performs the three fixed-tilt searches of round
19 on this bank. A separate arm returns to the original bank for a
fourth tilt, using the [measured penalty](../runs/r19d_diagnostic/restored.log)
at either −3141594 or +3141591 microradians. Both searches are
heuristic. For the two interrupted round 19 jobs the earlier driver
was extended with a resume option. Round 20 also exposes the choice
of angle function and solver class to avoid copying the search loop.

## Reproduction

Use the environment from [round 19](../r19/README.md). The archived
bank is sufficient for solving. Regenerate it with
`.venv/bin/python experiments/r20/scan.py` in a checkout without the
r20a_tube output directory. Use a distinct run ID for each replay.

```bash
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r19
.venv/bin/python experiments/r19/transfer.py
.venv/bin/python experiments/r20/wide.py 2001 --run-id repeat_2001
.venv/bin/python experiments/r20/wide.py 2011 --run-id repeat_2011
.venv/bin/pytest -q tests/test_r20.py
```
