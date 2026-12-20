# Round 13 — Geometric obstructions and the discrete leaderboard

At 11:42 UTC on 20 December 2026 the accepted independent reference
was sixth at 2.9485271135723607. Fifth requires beating 2.948527109885031.
The leader is at 2.9485269238856113. The strict interval starts at
(2.7766, 2.948680783872]. No public witness supplies coordinates.

* A. A weighted combination of radial coverage constraints will prove
  a stronger lower bound. Optimize a radial test function, then verify
  a selected witness against all poses with outward bounds. Deterministic.
* B. An independent geometric argument using restrictions on the boundary
  pieces or pairs should reduce the gap or expose an obstruction to A.
  Keep the derivation or its negative result. Deterministic.
* C. Optimize several assignments per rigid phase with center movement or
  targeted contact repair. Start from the independent round 9 B continuous
  state or round 12 phases. Seeds 1301 and 1302, up to two pilots.
* D. Derive a lower-dimensional parameterization or search exploiting
  the geometry of the signed angular grid and active constraints.
  Compare against the round 12 assignment method on the same source.
  Seeds 1311 and 1312, up to two paired arms (four pilots).

One single-thread process per numerical pilot, 420 search seconds each.
Theoretical studies A and B each have up to 1200 CPU seconds for
exploration and a separate verification. Record unsuccessful studies,
all retained checkpoints, deterministic replay of tiny improvements,
pinned and strict audits. A claim of a new bound needs a proof for
all admissible poses. A leaderboard improvement needs a fresh server
verdict and receipt. At most 16 public checks and one new submission.
End after this round. Report separate geometric and contest conclusions.

### Post-analysis of A

After the 2.830 witness passed, use the remaining A budget to refine
the radial certificate at 2.833, probe paired and integer constraints
on sampled poses, and test whether shrinking the pieces extends the
strict proof to the idealized polygon model. These are exploratory
follow-ups. No further competition pilot is included.
