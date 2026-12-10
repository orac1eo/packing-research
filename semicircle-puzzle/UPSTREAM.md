# Pinned official scorer

- Repository: https://github.com/benedictbrady/shape-packing-challenge
- Commit: `78a78626f098cd236f3a09bb2cb242f72951599d`
- Local snapshot: `vendor/official/` (all tracked source files, tests, documentation, configuration, and baseline image; no Git metadata)
- Retrieved: 2026-12-11
- Upstream `pyproject.toml` declares MIT licensing; the fetched repository contains no separate `LICENSE` file.

`vendor/official/` is the scoring oracle. Keep it byte-for-byte unchanged. Its own `run.py` rounds all coordinates and angles to six decimal places before calling `validate_and_score`. The project adapter in `src/semipack/official.py` applies the same rounding and exposes the unrounded returned score for research comparisons.

Key SHA-256 checksums of the snapshot:

| File | SHA-256 |
| --- | --- |
| `run.py` | `367d6eb1aab2c9afb89c3af88bf2e19ca3cb615adb369006869a07ffd5025b7b` |
| `src/semicircle_packing/scoring.py` | `4a822c1551cd15f70f040b0fac1a8253570a0474eb1592541ef0875513e58b3c` |
| `src/semicircle_packing/geometry.py` | `e943a1a956815779b25533c436d6eba17b5345d9effd43fcf1d4958c656b2652` |

Before reporting a final result, verify the snapshot against this commit, run upstream tests, and score the exact final JSON from a fresh environment. Store SHA-256 hashes in the final run manifest.

