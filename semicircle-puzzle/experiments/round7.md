# Round 7

The 2026-12-20 public snapshot lists 50 scores, led by 2.9485269238856113.
Our accepted reference is 2.948528545771991. The attributed reference
2.948526950912552 is used only for comparison. All numerical inputs below
come from the independent runs described in rounds 4 to 6.

| Arm | Hypothesis and observation | Source and method | Budget |
| --- | --- | --- | --- |
| A | The seed-44 graph improves the strict incumbent 2.9486915500841335 | Rank 6 from the round-4 pool, or its round-5 continuation, strict constrained polishing and grid repair, seed 701 | 300 s |
| B | Constraining polygon overlap directly closes the gap left by the interrupted seed-44 run | r5a_recovery_rank6_s502, endpoint linearization and grid refinement | 300 s |
| C | The same method on the incumbent graph improves its accepted score | round6_official, same settings as B | 300 s |
| D | A positive lower bound on unused area rules out equality in the area estimate | Analytic outer annulus argument, no random input | One derivation and independent review |

Each numerical arm uses one process with one numerical thread, its own
pre-search manifest and a separate output directory. B and C are deterministic
with the same grid sequence, an area target of 0.996 micro-units or less for
server margin and separate exact checks. The budget covers search, with
verification timed separately. Record even a failed search. Only independent
improvements eligible under the submission policy may be submitted.
