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
- Attribution: this is a public prior result, not an original result of this workspace. The source repository is a public fork of the challenge repository with no LICENSE file of its own (the upstream declares MIT in its `pyproject.toml`). Its README reports that this packing was API-verified on 2026-11-04, that the author's own submitted entry is `2.948526966725367`, that the leaderboard's first place at the time was `2.9485269238856113` (a different entry, whose coordinates are not public), and that this improved packing has not been submitted. These are historical claims, not a fresh leaderboard read.
- Strict geometric nonoverlap: **not independently established here**. The official scorer's positive overlap-area tolerance must not be confused with a proof of disjoint interiors.

Before claiming a new packing, compare against this witness up to permutation, translation, rotation, and reflection, and cite any use of it as an initialization.

## Round 1 strict candidate

- File: `solutions/round1_strict.json`
- Provenance: generated in this workspace from a random initial state. The basin was found by run `r1_kickonly_s11` (seed 11, kick-only moves, 300 s) and refined on the six-decimal grid by `r1_h4_precision_v2`. The public witness was not used as a seed.
- SHA-256: `4eb5e2db055c0aaff6e9d643b110607374d472256f62486664d5cebd1a39e33b`
- Pinned local official score: `2.9486927369055542`; server score: `2.948692617913918`
- Strict geometric nonoverlap: yes, smallest pair clearance `+2.15e-8` (audit `experiments/audits/round1_strict.audit.json`)
- Submission: `1c9c292f-f99e-4d8a-915b-a8403659a75f`

## Round 1 official-tolerance candidate

- File: `solutions/round1_official.json`
- Provenance: generated in this workspace from the strict candidate's basin by the tolerance polish (`r1_h4_precision_v2`), the tolerance-landscape hop `r1_h5_hop_s32` (seed 32) and the final official-criterion lattice refinement `r1_h5_finalize`.
- SHA-256: `6fef598da6faf19f6b3d22bb586fc4a175927fd09aea4ab0c9064778e0fe5c26`
- Pinned local official score: `2.9485307190661834`; server score: identical
- Strict geometric nonoverlap: **no**. All thirty contacts overlap; the largest true intersection area is at most `9.968e-7` and the largest official polygon area is `9.877e-7` (audit `experiments/audits/round1_official.audit.json`). This is an official-score result, not a strictly feasible packing.
- Submission: `fa75872a-8753-401d-9240-c439331d8528`

## Round 2 official-tolerance candidate

- File: `solutions/round2_official.json`
- Provenance: the round-1 official-tolerance candidate polished again by run `r2_push_safe4`
  (area target `0.985e-6`, continuing from the incumbent's penetration depths, a six-decimal grid
  repair and an official-criterion lattice descent, with the largest official area of the final
  candidate capped at `0.996e-6`).  The basin is the one found in round 1 from a random initial
  state; the public witness was not used as a seed.
- SHA-256: `422e35b392e420c10181890bc0ffc0527ac0b7b3700bb6bba235a88e4d8ecd31`
- Pinned local official score: `2.948529100731733`
- Strict geometric nonoverlap: **no**.  The largest official polygon area is `9.95618e-7`
  (audit `experiments/audits/round2_official.audit.json`).  This is an official-score result, not a
  strictly feasible packing.
- A locally better variant, `experiments/runs/r2_push_t985/candidate.json` at
  `2.948528936333996`, sits at the local tolerance limit (`9.99998e-7`) and the server's validation
  endpoint rejected it: the server's intersection areas differ from the pinned local scorer's by a
  few `1e-9`, pair by pair.  The delivered file is therefore capped just below the largest area the
  server accepted in round 1 (`9.95662e-7`).
- Submission: `a054a394-62f6-4dbf-a9da-314738dd65e9`, server score `2.948529100731733`
  (identical to the pinned local score), rank 15 of 49 on the leaderboard read at 2026-12-11 17:46.
  Record: `experiments/submissions/submission_20261211T094416Z_422e35b392e4.json`.

## Round 4 local candidates

* `solutions/round4_official.json` scores `2.9485287811255088` under the
  pinned scorer. Ordinary lattice annealing from the independently generated
  round-3 file produced it in `r4c_ordinary` (seed 402). The largest official
  polygon intersection is `9.956212724101576e-7`. The true semicircles
  overlap. SHA-256: `ec7c810c1862b4dd074f3ab33a40d1b392025bdab3429777aa553d2370638a0f`.
* `solutions/round4_strict.json` scores `2.9486915500841335` under the
  pinned scorer. Run `r4b_random_s401` refined the independent round-1
  strict file with random kicks and strict polishing. Its smallest pair
  clearance is `1.3658821949036337e-6` in the independent numerical audit.
  SHA-256: `9b5dcd725a2bbeaf9614803d9effb95e2c2f0ee722667e52d1c3d9f4ac8e270e`.

Both exact JSON files were revalidated from a fresh locked environment.
Neither file has a server score or submission ID. See the
[round 4 report](../experiments/round4_report.md).

## Round 4 server repair and submission

The server rejected `round4_official.json` because pair (1, 9) exceeded its
overlap tolerance. A deterministic enumeration of 441 small lattice adjustments
of those two shapes found the accepted file
`experiments/runs/r4_submission_repair/candidate.json`.
It derives entirely from our independent round-4 construction.

* Local and server radius: `2.948528852472775`.
* SHA-256: `29a055a9a246caccb403b870c54e7d8a62143f546069e70dfebd1016ade7260d`.
* Strategy name: `Six-Decimal Grid Annealing`.
* Submission ID: `0007a7cc-6d81-4a22-a742-74919c178505`.
* Server rank after submission: 14 of 49.
* Geometric status: overlapping, independently audited, officially accepted.

The redacted submission record is
`experiments/submissions/submission_20261211T123457Z_29a055a9a246.json`.

## Round 5 grid-phase refinement

* File: `solutions/round5_official.json`.
* Source: deterministic grid projection of the independent round-4 accepted
  candidate, run `r5c_area_slp`. The winning phase uses the starting state.
* Local and server radius: `2.948528837136022`.
* SHA-256: `fd74b37e49b7ea367d00ade6eeef300d5a4518b34e340d9c75aeb6b79e15b6b3`.
* Strict geometry: overlapping, independently audited.
* Strategy: `Grid Phase Refinement`.
* Submission: `b8c3f673-2cf8-4f44-8b6b-d7774889d460`.
* Rank: 14 of 49 at the 2026-12-11 13:25:26 UTC read.

The source is our own independently generated construction. The gain comes
from rounding a slightly rotated and translated version of that construction.
The public witness was used only as an earlier contact-graph control.
Receipt: `experiments/submissions/submission_20261211T132352Z_fd74b37e49b7.json`.

## Round 6 endpoint-aware area optimization

* File: `solutions/round6_official.json`.
* Provenance: direct polygon-area optimization with both diameter endpoint
  constraints, then deterministic grid projection, seeded from our independently
  generated round-4 accepted file.
* Local radius: `2.9485285457719907`. Server radius: `2.948528545771991`.
* SHA-256: `7f0f91fac982bcb34a0960bebfb0727efaf117e2728be169d7855881c989e377`.
* Strict geometry: overlapping, independent audit under `r6_area_slp`.
* Strategy: `Endpoint-Aware Area Optimization`.
* Submission: `90402d11-50b3-4512-b77e-6460dae1b3af`.
* Rank after submission: 14 of 49.

Receipt: `experiments/submissions/submission_20261211T135340Z_7f0f91fac982.json`.

## Round 7

- `round7_strict.json` comes from run `r7a_strict`, rank 6 of the
  independent random pool, seed 44. Pinned radius 2.948681719192283.
  Minimum numerical clearance +4.130814387939357e-9.
  SHA-256 `7e46380eaeddeadc42c50e148123660f9cf4695f029e64da75291c6db5fda06f`.
- `round7_official.json` comes from run `r7c_contacts`, starting from
  our accepted round-6 file. Pinned radius 2.948528357075777 with true
  overlap. SHA-256 `3e90ef8827301829e020e97d85bfdafa37745b64b4eef4f5d45fe121903f0271`.
  Both files passed a fresh locked environment check. No public coordinates
  were used to generate either file.

## Round 8

`round8_official.json` comes from `r8b_joint`, initialized by the
independent round-7 C continuous iterate. Coordinated lattice assignment
at phase 191309 scored 2.9485273744933918 locally. All seven intermediate
files were audited. The final file is geometrically overlapping.
SHA-256 `1301a230e461155f4737a1b1ffe2c504cba7704b3354fe8e016f548f759e62d5`.

## Round 9

The two retained files continue the independent round-8 B construction.
Both pass the pinned scorer and both have true overlap.

- `round9_official.json` from `r9b_angles`, phase 1039005, scores
  2.948527007600558. SHA-256
  `9f64fdff5783ebc21f5c411bfb9eb9ec248dba047a83aa44490c764ca3ec5483`.
- `round9_guarded.json` from `r9a_angles`, phase 421185, scores
  2.9485271915046716. SHA-256
  `01bb5b5aa443f1e547e2a0f9de047f5f3e67c7567b36551992ec85950f56b3ee`.

## Round 11

`round11_strict.json` is the best strict numerical construction. Run
`r11a_block` initialized from `r7a_strict/continuous_4.json`, an independent
seed-44 derivative. Phase 2390899 produced a pinned score of
2.9486813439337256 and minimum signed clearance +2.1169674684059453e-9.
SHA-256 `346d950346eeabaef86f26e0a45a070a955c053bfbf81a5648bc0361eabb6acd`.
The [final checks](../experiments/final_validation.json) also cover the
two retained round-9 files, the public comparator and baseline.

## Official submission on December 20, 2026

The first server-accepted file on December 20 was [round9_accepted.json](round9_accepted.json).
It is byte-identical to the independent [round 9 arm C result](../experiments/runs/r9c_angles/candidate.json).
The pinned CLI and server returned 2.948527267062812. The file has
SHA-256 `a8f7160099752c8e8fe443e9918bfbf92c20d6ca8c0cfd69a303a3597628d726`.
The largest pinned polygon intersection is 9.992842629184793e-7 and
the independent dense geometric upper estimate is 9.99884006282511e-7.
The half disks overlap.

Server validation rejected the two lower local scores from arms B
and A. Arm C passed and was submitted once.
The [redacted receipt](../experiments/submissions/submission_20261220T104300Z_a8f716009975.json)
records ID `e062e0ac-df03-4c9b-9356-95b4bbc8d95a`. The
[leaderboard at 10:43 UTC](../experiments/leaderboard_2026-12-20_after_r9c.json)
matched its score and creation time at rank 9 of 50. The previous
accepted radius was 2.948528545771991, ranked 14 of 50 before this submission.

At 10:53 UTC the original files from arms B and A were each sent once
to the official submission endpoint. The server reported overlap in
both responses. The HTTP 200 status indicates a completed request.
Neither response assigned a competition score or submission ID.

| Attempt | UTC | Local radius | Pairs reported by the server |
| --- | --- | ---: | --- |
| [9B](../experiments/submissions/submission_20261220T105332Z_9f64fdff5783.json) | 10:53:32 | 2.948527007600558 | (2, 10), (3, 13), (7, 12), (8, 9), (10, 14) |
| [9A](../experiments/submissions/submission_20261220T105338Z_01bb5b5aa443.json) | 10:53:38 | 2.9485271915046716 | (4, 5), (5, 12), (8, 9) |

The public leaderboard at 10:53:46 UTC still showed the accepted arm C
score and creation timestamp at rank 9 of 50. Both rejected hashes are
excluded from automated resubmission.

## Round 12 on December 20, 2026

The [accepted file](round12_official.json) is byte-identical to
[the wider search with seed 1212](../experiments/runs/r12c_wide_s1212/candidate.json),
phase 2215945. Its source is the independently optimized [round 9 B
continuous state](../experiments/runs/r9b_angles/joint.json). No public
coordinates were used in these searches. SHA-256 is
`2d9bc4db965490d33d247aceb9d598c01a0a867e3fdd43a84209fe7e03da9c29`.
The frozen scorer, [public validation](../experiments/runs/r12c_wide_s1212/server_validation.json)
and [submission](../experiments/submissions/submission_20261220T112539Z_2d9bc4db9654.json)
all returned 2.9485271135723607. Submission
`4610e570-27c1-4151-a167-cc21b5c9097c` matched the [leaderboard](../experiments/leaderboard_r12_end.json)
at rank 6 of 50 by score and creation time. This packing has geometric
overlap despite passing the competition polygon test.

The [six-decimal strict file](round12_strict.json) is byte-identical to
[the strict search result](../experiments/runs/r12b2_strict/candidate.json)
from round 7's independent continuous state. Original global phase 394990
gave a pinned score of 2.9486813311765308. SHA-256 is
`a286baef462f38cefe511c0df2b3d052a6df6273eedb4bad109e5555735c3868`.
Its [certificate](../experiments/runs/r12b2_strict/certificate_strict.json)
uses the printed angles and proves containment at 2.948681331177.
Rewriting the angles to the signed grid loses strict separation.

The [full-precision file](round12_continuous.json) contains the first
placement array in [the strict continuous states](../experiments/runs/r12b2_strict/continuous.json),
with named fields. SHA-256 is
`4e8b1a35fba30f57150e490b4de455e152b6199bc138b6ecfb3b82304e7fac10`.
Its [certificate](../experiments/runs/r12b2_strict/certificate_continuous.json)
uses the origin and radius 2.948680783872. Use the [rational verifier](../experiments/r12_certificate.py)
on the original decimals. Competition serialization changes this witness.

## Round 14 on December 20, 2026

The [competition file](round14_official.json) has SHA-256
`75bb8d05538a22cfe899965c116ca7922b7f58182c709adbf2201ae734231430`.
It is byte-identical to the [near 1411 winner](../experiments/runs/r14b_near_s1411/candidate.json)
and the other three integer-search winners. The round 9 B continuous
state, round 13 derivatives and round 14 C orientation pools supplied
the search inputs. The public control served only as a comparison.
[Submission bf847ee4-102d-43b0-a78c-83a2a29348f3](../experiments/submissions/submission_20261220T124017Z_75bb8d05538a.json)
scored 2.948526963603269 and placed fourth at 12:40 UTC. The signed grid
angles passed unchanged. This placement has true overlap.

## Round 15 on December 20, 2026

The [competition file](round15_official.json) has SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
The [winning run](../experiments/runs/r15b_s1501/result.json) used
the independent round 9 B continuous geometry and a profiled angular
frame, ranked 37,612. The previous round supplied the cutoff.
[Submission d2981e0b-8ab3-4200-add4-c562ed4dca95](../experiments/submissions/submission_20261220T125546Z_3faebd23c662.json)
scored 2.948526931599013 and placed second at 12:56 UTC, with the same
score as third place. This file improves on the published comparison
file. It has true positive-area intersections.

## Round 36 strict constructions

[Branch A](../experiments/runs/r36a_strict/a.json) contracts and refines
the independent round 12 full-precision witness. [Branch B](../experiments/runs/r36a_strict/b.json)
first reflects twelve bodies about the radial line of body 6 and then
undergoes a separate fit. The final decimals in each file certify
R ≤ 2.948680774624 with positive separation. Do not round these files.
The [verifier](../experiments/r36/graph_certificate.py) checks both
proofs and distinguishes the two near-neighbor graphs. See the
[report](../experiments/round36_report.md) for the separate six-decimal
competition results. The accepted file remains round15_official.json.

## Round 40 on December 27, 2026 UTC

The [new competition grid](round40_official.json) is byte-identical to
[trial 0006](../experiments/runs/r40c_s4002/incumbents/0006.json).
Its SHA-256 is `adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
The independent established model, phase ranking and second opposed
tilt produced this grid. No public seed was used. The pinned scorer and
[public validation](../experiments/runs/r40c_s4002/server_validation.json)
agree at 2.9485269315990124. [Submission b696b1a9-cb49-4111-9b2a-47c546be5266](../experiments/submissions/submission_20261227T163721Z_adf79c98faff.json)
was accepted at the same score and placed [second of 52](../experiments/leaderboard_r40_submitted.json). The [exact radius check](../experiments/runs/r40d_equality/result.json)
proves equality with the round 15 geometric radius. Both grids have
true overlap. After common translation, only angles 3 and 7 differ.
