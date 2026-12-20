# Rounding the difference of two angles

In the signed angle convention, the integer difference between angles
3 and 0 is near either +3141593 or −3141593. The rounding error in
their difference has two possible fractional parts. The
[isolated pair study](../runs/r19d_diagnostic/README.md) calibrates
three low-cost choices on each branch. All body labels start at zero.
We use the independent round 9 B continuous state and the restored
reference and quadratic coefficients from round 17. The accepted round
15 file sets the cutoff and fallback.

For a given choice add an integer offset to angle 3, then tie its
correction to the correction of angle 0. The columns of LIFT are
the integer basis of this equality. Deleting the row of angle 3
gives the identity, so no other integer restrictions enter. The
projected system has 31 columns. Insert a unit diagonal pivot with
zero target to call the existing 32-variable branch kernel. Its
last coordinate is zero for the search radii below one.

At the root, reduce the allowance of contact (0,3) by the branch
penalty. Allow 0.007 extra microunits during enumeration and at the
quadratic screen. Run the same projected search for all three tilts,
sharing one basis and factorization. As in [round 17](../r17b/README.md),
the pruning tests have heuristic margins. Only the frozen file
validation supplies a competition score.

## Controls

* The positive control reproduces the previous winner in orientation
  37,612. The [calibration](../runs/r19a_model/calibration.txt) tests
  three radii on this frame and the first 50 frames.
* [Support checks](../runs/r19a_model/supports.json) hold the frame
  fixed and relax the cutoff. The rows record branch index, nodes,
  raw leaves, corrected leaves and local area and radius passes.
  No passing leaf moved center 5. Centers 2 and 11 are fixed in
  this frame. The three [supports](../r15_support.py) impose the same
  radius floor. Varying the angle of 5 by the small observed amounts
  leaves its radial support in the arc.
* The three new arc allowances in the additional scan are 0.00035
  microunits on (1,11), (9,11) and (2,9). Small terms for the free
  angles of 2 and 11 were omitted from the frame score. We tested
  whether this might have removed productive orientations. None of
  the previous 200,000 angles enter the additional list.

## Reproduction

From the puzzle root with the [optional dependency](../r14b/README.md)
and a C++17 compiler, run the following commands. The two angular
banks are archived. The extension writes a new bank, so use a fresh
checkout without the r19c_bank output to regenerate it.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b
.venv/bin/python experiments/r19/inspect_rows.py
.venv/bin/python experiments/r19/diagnose.py
.venv/bin/python experiments/r19/calibrate.py
.venv/bin/python experiments/r19/supports.py
.venv/bin/python experiments/r19/run_slices.py 1901 --run-id repeat_1901
.venv/bin/python experiments/r19/run_slices.py 1911 --run-id repeat_1911
.venv/bin/pytest -q tests/test_r19.py
```

Use the four interleaved slices 1901 through 1904 for the original
bank and two slices 1911 and 1912 for the new bank. Wall time affects
the number of frames visited. The first C workers stopped early with
status 143 on the parent shell. The continuation skips the recorded
prefix with `--resume` and starts a new basis. Its output is separate.
Use `--run-id r19c_s1911_resume --replay` for the retained file of that
continuation. The manifest digests record launch versions. Later edits
to the driver added continuation and formatting. The bank manifest
uses a project-relative path in place of the original local path.
