# Experiment evidence

`baseline.json` and `published_rorz_score.json` are direct outputs of `semipack validate` on the pinned inputs. The published candidate is a labeled control, not an original experiment.

Each future run belongs in `runs/<run_id>/` and should contain:

| File | Required content |
| --- | --- |
| `manifest.json` | Hypothesis, method, seed, budget, hardware, scorer commit, solver revision, input hashes, exact command |
| `run.log` | Complete stdout and stderr, with secrets redacted |
| `candidate.json` | Best exact 15-object six-decimal submission found in that run |
| `score.json` | Official validity, full floating-point radius, MEC center, errors, and candidate SHA-256 |
| `audit.json` | Independent overlap and containment findings, with clearly stated precision and limitations |
| `notes.md` | Outcome, failure modes, and next hypothesis |

Append a row to `results.tsv` for **every** run, including invalid candidates, timeouts, and crashes. Keep old rows and artifacts. A round report should cite run IDs and include the complete method comparison, not just its winner. No experiment run has been recorded yet.
