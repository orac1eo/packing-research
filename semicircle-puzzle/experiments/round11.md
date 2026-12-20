# Round 11

Test the original 24-choice grid on the next disjoint Halton block
starting at index 2097152. Each arm has 150 seconds of search wall time,
one process, one thread and up to 1048576 phases. No public poses.

| Arm | Initial state and fallback | Hypothesis |
| --- | --- | --- |
| A | r7a_strict/continuous_4 and round7_strict | Analytic clearance linearization with both slopes at parallel contacts improves the numerical strict bound. |
| B | r9b_angles/joint and round9_official | New phases with the polygon target improve the pinned score. |
| C | r9a_angles/joint and round9_guarded | The same phases improve the dense-guarded candidate. |

Recheck strict proposals with all 105 signed clearances. Verify every
retained file under the pinned CLI and dense audit. A second consecutive
round without a better primary competition score triggers the final gate.
