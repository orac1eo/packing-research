# Round 12 — Server agreement and geometric bounds

The December 20 11:02 UTC snapshot places our accepted file at
2.948527267062812, ninth of 50. The leader is at 2.9485269238856113.
The public control is 2.948526950912552. The independent strict reference
is round11_strict.json at 2.9486813439337256. The analytic lower bound
is 2.7708. All starting solutions below have independent provenance.

## Design

| Arm | Hypothesis | Inputs and intervention | Success test |
| --- | --- | --- | --- |
| A | A reproducible transformation or area model explains the disagreements, and a remote check prevents false acceptance | Fit on round 9 A and B error pairs and the accepted C file. Contrast angle wrapping, rounding, precision and polygon models. Test held-out historical and perturbed independent files, then use the public validation endpoint on the exact JSON. | Compare predicted pair sets and complete file verdicts. Keep a mandatory remote decision for server claims even if a local model fits. |
| B | Enlarging the strict search beyond repeated phases lowers the geometric upper bound | B1 contact changes from archived independent basins and strict incumbents, seeds 1201 and 1202. B2 strict active-set and lattice refinement from r7a_strict/continuous_4 and round11_strict, seed 1203. | New strict radius or distinct competitive contact graph. Recheck the best strict JSON with high precision. |
| C | Server-aware discrete refinement can improve the accepted radius | Round 9 independent joint states and serializations, including the rejected controls. Repair identified contacts and compare alternate rounding choices with the same frozen scorer, deterministic grid and seeds 1211 and 1212. | A smaller pinned and remotely validated score than the accepted file. Count remote failures even if they improve the local score. |
| D | A stronger analytic shell estimate raises the lower bound | Refine the existing outer-annulus proof or bound coverage by the geometry of boundary contacts. No empirical packing used as a bound. | Verify a strictly stronger geometric inequality, or record the failed step. |

One process and one numerical thread per numerical pilot, up to 480
search seconds per pilot in this larger round. B1 gets one pilot per
seed, B2 one pilot. A gets one calibration study and one held-out check.
C gets up to four pilots with comparable arms sharing seed sets, plus
a direct replay of any winning phase. Use deterministic order for
calibration and remote checks. Limit public validations to 60 serial
requests across A and C, respect throttling, and retain only derived
public verdicts and reported pairs. No authenticated write in calibration.
D gets one derivation and a separate check. Keep pre-search manifests,
hashes, timings, all improving checkpoints and failures. Post-search
numerical audits, tests and API waiting are accounted separately.
Finish and report this single round before proposing further research.
