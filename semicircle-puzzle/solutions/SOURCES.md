# Candidate provenance

## Official baseline

- File: `vendor/official/solution.json`
- Source: https://github.com/benedictbrady/shape-packing-challenge
- Source commit: `78a78626f098cd236f3a09bb2cb242f72951599d`
- Pinned local score: `3.5` (see `experiments/baseline.json`)

## Published Rory McMeekin candidate

- File: `solutions/published_rorz.json`
- Source: https://github.com/rorz/shape-packing-challenge/blob/d27ef1e3b9cbaeeb998c25fc8b76ae1d54ec3a79/solution.json
- Source commit: `d27ef1e3b9cbaeeb998c25fc8b76ae1d54ec3a79`
- Local file SHA-256: `cefac3368caae7f9dea0c4cdc0e87d869f3a9bd76ba75292b1cd4b7fff7c8fb9`
- Pinned official local score: `2.948526950912552` (see `experiments/published_rorz_score.json`)
- Attribution: this is a public prior result, not an original result of this workspace. The source repository reports that it was API-verified on 2026-11-04 and records a then-first-place radius of `2.9485269238856113`; both are historical claims, not a fresh leaderboard read.
- Strict geometric nonoverlap: **not independently established here**. The official scorer's positive overlap-area tolerance must not be confused with a proof of disjoint interiors.

Before claiming a new packing, compare against this witness up to permutation, translation, rotation, and reflection, and cite any use of it as an initialization.
