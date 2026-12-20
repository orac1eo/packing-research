# Releasing body 0

All four round 30 grids fail the necessary conditions at radius
2.9485269238856113 even if **0, 3, 7, 13 and 14** can each change
both center coordinates and angle by up to 32 integer millionths.
Each of the other ten poses stays fixed. The conclusion applies to
true containment and the ideal 4096-vertex polygon test at area
tolerance 10⁻⁶. It does not certify floating-point scorer behavior
or a global bound. No new competitor was generated.

We used [round 31](../r31b/README.md) for the wall triples and the
13 contact inequalities independent of body 0. The wall rows can now
couple 0 and 7. We discarded all area rows assuming 0 was fixed and
recertified three pairs. Body 6 stays fixed for 0–6. For 0–7 and
3–0 both shapes move, so the proof uses relative rotation and
the larger translation error allowance.

For 3–0 we inscribe a triangle using both diameter endpoints and
arc vertex 2048, with the same inward perturbation as round 31.
In the row with coefficients (a,b,c,e) for relative translation
and the two angles, replace c with s and e with c + e − s.
The coefficient sum for common rotation is unchanged. Each slope
is certified separately by integer clipping at all required rectangle
corners. Bisection supplies a proposed bound and only a successfully
verified bound is retained. We use the original slope and five more
slopes −0.7, −0.4, −0.2, 0.2 and 0.4 in units of F = 10⁹.

The [first run](../runs/r33a_joint/result.json) left relaxation
witnesses for all five inputs. Its small inner polygons at 0–6 gave
a weak inequality. [Enlarging those polygons](../runs/r33a_tight/result.json)
excluded all four rejections by propagation alone. The unchanged
round 15 control satisfies every row at 2.948526931600. A relaxation
witness only passes the listed necessary inequalities.

The [first check](../runs/r33a_check/run.log) stopped because the
solver expected every violated wall row to involve a free pose.
The [replay](../runs/r33a_replay/result.json) handles fixed conflicts
separately. It recomputes the wall and polygon certificates, repeats
propagation and tests the effect of dropping the five extra slopes.
It confirmed all 105 area certificates. The single slope leaves
witnesses on 3001 and 3003 and excludes 3004 and 3011 in 25 and
11 nodes respectively. At the leading radius the incumbent has
a fixed wall conflict on bodies 2, 5 and 11. The four runs used
153.65 CPU seconds and 155.68 wall seconds in total.
Earlier versions are archived as original.txt in the respective run
directories.

## Reproduce

Use fresh output directories. The replay reads the archived tight run.
Run each script from the puzzle root in its own interpreter.

```sh
export PYTHONPATH=experiments:experiments/r25:experiments/r17c:experiments/r29:experiments/r31b
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python experiments/r33a/release.py experiments/runs/repeat33a
.venv/bin/python experiments/r33a/check.py experiments/runs/repeat33check
.venv/bin/pytest -q tests/test_release33.py
```
