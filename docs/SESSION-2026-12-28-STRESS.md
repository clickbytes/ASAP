# Research session — 28 December 2026, stress tests of the headline results

[What is left standing and next steps](NEXT-STEPS.md) · [Scripts and replay](../analysis/p0143/README.md) · [Input data](DATA-INPUTS.md) · [Licence terms](DATA-LICENCES.md) · [Earlier session of the same day](SESSION-2026-12-28.md)

This is a second session on the same date, separate from the six-hour programme. Start 13:01 UTC, one hour of coordinated work to 14:01 UTC, then a documentation pass and the first push. Baseline 7b07c36. Branch `research/p0143-transfer-feasibility`; the name records its first question, GAMA transfer, and most of the work went further.

## Scope and working rules

The task was to review the repository, then iterate on it with coordinated agents. Rules set at the start and kept in the records:

* English in repository records; earlier records are changed only by adding dated notes or new rows.
* Input data are copied, never moved or deleted.
* No GAMA or DESI emission-line or metallicity values are queried or read. This was broken once, see below.
* No push during the hour. The push followed a separate request from the repository user.

One lead agent coordinated, made every repository change and ran the final checks. Nine subagent roles, at most five at a time, wrote only to their own working folders: data copy and pins, support gates and clean-clone tests, selection and indicator stress tests, literature and feasibility, replication and red team, power and licences, independent review, aperture measurement, and line spacing. All agents were instances of one model.

## What was done

| Record | Question | Outcome | Standing |
|---|---|---|---|
| [I-0133](../iterations/I-0133.md) | Does the SDSS sign reversal survive variants and selection? | O3N2 sign stable in 54 variants; selection-robust N2 bounds span zero | Exploratory |
| [I-0134](../iterations/I-0134.md) | Can GAMA DR4 test it? | No: 0 of 13 classes with its own spectra | Covariates only |
| [I-0135](../iterations/I-0135.md) | Is the image-guided field rule better than simple baselines? | Comparator can lose to uniform choice; no established gain at equal cost | Post hoc |
| [I-0136](../iterations/I-0136.md) | Does the mixing sign depend on the indicator? | Yes; positive by construction with N2 | Post hoc |
| [I-0137](../iterations/I-0137.md) | How large can the fibre aperture term be? | Comparable to the contrast, share not identified | Exploratory |
| [I-0138](../iterations/I-0138.md) | Does DESI DR1 have covariate support? | Yes, in 2 of 12 files | Covariates only |
| [I-0139](../iterations/I-0139.md) | Why is the [O III] spacing offset −1,875 ppm? | Depends on weighting and continuum; negative sign goes away in a continuum fit | Post hoc |
| [I-0140](../iterations/I-0140.md) | What is the same-exposure calibration? | One constant offset | Reproduction |
| [I-0141](../iterations/I-0141.md) | Aperture share in the matched SDSS classes | 0.39 for O3N2, frozen reading undetermined | Preregistered on development data |

Claims [C-0074 to C-0086](../claims/README.md). Protocols: [P-0143](../protocols/P-0143.md), a DESI design rejected by [red-team review](../analysis/p0143/transfer/P-0143-review.md) and never registered; [P-0144](../protocols/P-0144.md), committed before any map of its galaxies was downloaded (commit 277a95c) and run without changes.

Supporting work: [input manifest](../research/inputs-manifest.json) with [fetch](../tools/fetch-inputs.py) and [verify](../tools/verify-inputs.py) tools, [licence table](DATA-LICENCES.md), [workflow draft](../.github/workflows/check.yml) and line-ending rules.

## Predictions that failed

* The artificial-redshifting plan in I-0133 had predictions that did not hold; they are reported there.
* P-0144 predicted a minor O3N2 aperture share. The reading was undetermined.
* The continuum-subtraction test in I-0139 expected the highest-contrast third to change little. It moved by more.

## Errors and disclosures

* **GAMA line query.** While reproducing the calibration, an agent sent the committed pilot query to GAMA DR4. It returns GAMA fits of SDSS spectra at z < 0.12 that the pilot had already used; GAMA's own spectra and the far shell were not read. The instruction to that agent had not repeated the rule. [I-0140](../iterations/I-0140.md)
* **GAMA feasibility was not blind.** The earlier B0 pilot had used GAMA line fluxes, and one agent saw pipeline-difference oxygen values. [I-0134](../iterations/I-0134.md)
* **GAMA portal defect.** The server cut a query at `<` followed by a non-space character. One earlier count in [D06](round2/06.md) was wrong, 178,590 for 86,674, and carries a dated correction.
* **Licence claim.** The input manifest said a JADES file header states CC BY 4.0. It does not; the entry was corrected.
* **Calibration constants** in I-0136 were first written from memory, then checked against the papers.

## Review

Results were reviewed by a separate agent in successive passes, and a second agent red-teamed the DESI design and audited the branch. Reviews found overstated titles and sentences, missing qualifiers, one false statement about what an interval excluded, one looser-than-stated gate, and an unfair reading of an in-sample control. The defects were fixed in the records before or in follow-up commits. The review reports are working files and are not packaged. **Limits:** reviewers are the same model as the authors and received the lead's framing. No person and no outside group has reviewed these results.

## Checks

Run on 28 December 2026 from the branch head before the documentation commit: Windows 10, Python 3.14.7, Node 24.19.0, five jobs in parallel. All exit codes were 0.

| Command | Seconds | Result |
|---|---:|---|
| `node tools/check.mjs` | 4.2 | 156 assertions, 3092 relative links (3153 with the documentation commit) |
| `node tools/check-submodules.mjs` | 1.7 | pass |
| `python -B tools/check-round2.py` (ACT replay not requested) | 19.7 | pass |
| `python -B tools/check-followup.py` | 1.2 | pass |
| `python -B analysis/nebulae/verify.py` | 2.5 | pass |
| `python -B analysis/nebulae/reproduce.py` | 44.6 | 25 products matched |
| `python -B analysis/selection-distortion.py` | 1.3 | pass |
| `python -B tools/verify-inputs.py <input copy>` | 11.9 | 587 of 587 checked files match |

Twelve result files were regenerated by their [scripts](../analysis/p0143/README.md) and matched the committed JSON; the three power tables were rewritten without change. The GAMA and DESI gate scripts were not rerun, because they query remote archives. A clean local clone passed the offline checks with both line-ending settings earlier in the session. The first push triggered the workflow, but the hosting service did not start the job and no step ran, so it remains untested. Linux and Node 20 were not tested.

## Not done

* The complete input set was not fetched through the fetch tool; a sample of 41 entries was.
* No off-machine backup of the inputs.
* No seeing model for the aperture test, no continuum template variation for the line-spacing test, no DESI line analysis.
* The repository has not been migrated to release tooling; no tag or release.
