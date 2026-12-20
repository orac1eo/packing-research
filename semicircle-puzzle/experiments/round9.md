# Round 9

Use the independently generated r8b_joint/joint_1.json as the continuous
starting point and round8_official.json as the serialized fallback. The
objective is a smaller pinned radius after full rounding. Each arm gets one
thread, one process, 160 search seconds and the same deterministic Halton
sequence. Retain validated improvements and record failures. No external
solution coordinates enter these runs.

| Arm | Grid | Hypothesis |
| --- | --- | --- |
| A | Three adjacent angle representatives with a dense area guard | Using the two neighboring integer microradians of each representative reduces the rounding loss. |
| B | Same angular grid with polygon-only overlap targets | Removing the dense guard quantifies the price of validation margin. This diagnostic arm needs a separate server check. |
| C | One canonical angle with a dense area guard | With identical starting phases this control measures the benefit of the extra angular choices. |

For each shape the arc normal is periodic. The choices are ordinary
finite angles in radians within three pi of zero, explicitly rounded to
six decimals. Arm C uses the nearest three positions in each coordinate
and three angles. The other arms use the two bracketing coordinates and
six orientations. These option sets also differ in translational coverage.
Compare the best radius as a joint design comparison, without isolating
causal effects of angle choice. The full scorer remains unchanged.
