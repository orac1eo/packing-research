# Round 9 results

All arms used 1,048,576 Halton phases from the independently recovered
round-8 B graph. All eight improving files passed fresh CLI and geometric
checks and have positive-area overlap. Only the angular representations
and overlap guard changed. The two option sets also cover slightly
different translation ranges, as predeclared.

| Arm | Best pinned radius | Wall / CPU seconds | Improving files |
| --- | ---: | ---: | ---: |
| A, 24 choices and dense guard | 2.9485271915046716 | 129.62 / 129.35 | 4 |
| B, 24 choices and polygon target | 2.948527007600558 | 133.02 / 132.35 | 3 |
| C, 27 canonical choices and dense guard | 2.948527267062812 | 128.08 / 127.63 | 1 |

B reached its best at phase 1039005. The file trails the public witness by
5.669e-8 and the leader by 8.371e-8. The dense upper estimate for the
largest true intersection is 1.0011842159934408e-6. A has a smaller upper
estimate of 9.998524744200018e-7 and is retained for validation. The
continuous state of B scored 2.9485265605410387 before rounding. Its
rounding loss of 4.471e-7 exceeds the observed gap to first place.

No authenticated request was made because the credential variable was
unavailable. The next experiment will revisit the successful angular
phases and test position-dependent angular grids.
