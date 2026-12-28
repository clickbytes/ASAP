# Round 2 evidence and replay guide

28 December 2026 · Retrospective documentation of revision [4786060](https://github.com/clickbytes/ASAP/commit/4786060102486bf6458d2a2517057e502ec103ff). The [archive](ROUND2-ARCHIVE.md) fixes the order of every commit and identifies the program and result for each protocol. The [UTC log](ROUND2.md) describes the decisions. The [claim ledger](../claims/README.md) records bounded statements. The [source registry](../sources/README.md) points to the original reading notes.

## Where the records start and stop

- The [six-hour register](SESSION-REGISTER.md), [earlier archive](SESSION-ARCHIVE.md) and [input replay notes](SESSION-REPLAY.md) cover the earlier work. The [flow graphs](DISTORTION-FLOWS.md) and [I-0128](../iterations/I-0128.md) are the bridge to this round.
- The two-hour session ran from 10:24:31 to 12:24:31 UTC. Six specialists rotated through three worker slots. The coordinator reviewed and integrated results. Execution time per command can overlap between workers. Adding those timings would not give elapsed research time.
- The current archive is the difference from 467ba24 to 4786060. This guide and later analysis are outside it. Git records publication, not when someone first saw data. The analysis reused the SDSS sample and historical templates. A new protocol on known data does not turn them into a blind external validation.
- A local Polish HTML explanation and interactive calculator were produced outside Git. Their numerical inputs come from [I-0129](../iterations/I-0129.md), [I-0130](../iterations/I-0130.md) and [I-0131](../iterations/I-0131.md). The sliders set proper duration, maximum integrated supply relative to initial slow inventory and final input-free time. The lower and upper curves use the [closed and last-allowed injection bounds](round2/04.md). The numerical example at five Gyr with unit supply cap and zero hiatus is 0.0015807973–0.0689731688. The local translation, interactive layout and build-drive logs are not part of the frozen Git archive.

## What can be verified without a new observation

Use a repository-root shell, Node.js and Python with NumPy, pandas and SciPy. Leave Python assertions enabled. Use a single OpenBLAS thread for comparable resource use. If running on the project Windows machine, follow the build-drive instructions in [AGENTS.md](../AGENTS.md) for temporary files and reports. The first command needs full Git history, the second checks gitlinks, and the third can operate on an exported source tree.

```sh
python -B tools/round2-archive.py --check
node tools/check.mjs
python -B tools/check-round2.py
```

| Scope | Command or evidence | What it establishes |
|---|---|---|
| Archive | [Generator](../tools/round2-archive.py) | 48 original commits, 251 paths, 16 protocol/program/result chains. First recorded versions remain visible when a later commit adds execution metadata. |
| Core | [Original checker](../tools/check.mjs) | Original assertions, figures, demo, links and gitlinks. A passing numerical control does not change a failed physical gate. |
| Saved results | [Round checker](../tools/check-round2.py) | Cross-solver comparisons, support counts, synthetic controls, stored ray interpolation, high-precision boundary checks, figure regeneration. No new sky fit or integration. |
| Additional ACT replay | `python -B tools/check-round2.py --act` | Adds the [retrospective compression check](round2/02.md) using the separately staged historical ACT input. Default mode explicitly skips it. |
| Figures alone | `node tools/round2-figure.mjs --check` and `node tools/round2-inventory.mjs --check` | [Oxygen plot](round2/oxygen.svg) and [inventory plot](round2/inventory.svg) against the committed inputs. |

**Export check after the session.** A Git archive of 4786060 with automatic CRLF conversion disabled included analysis, docs, protocols, results, research, tools, iterations, sources, claims, README and HYPOTHESIS. It had no Git metadata or external catalogue stage. The plain round checker passed on Windows with Python 3.14.7, NumPy 2.5.4, pandas 3.1.2, SciPy 1.18.1 and Node 24.19.0. The first shell timing wrapper referenced an uninitialized stopwatch. The underlying checker exited zero. Repeating with a fresh stopwatch took 21.492 s. These versions document one successful environment, not minimum versions. This test does not certify fresh downloads, every optional scoring path or Linux execution.

## What a full replay adds

Do not overwrite a published result to compare a replay. Use a separate output directory. Original commands and run times, including failed attempts, are in the linked branch notes. A replay of fixed seeds or the same galaxies is numerical replication. When comparing JSON, ignore measured runtime fields but check physical units, row selection, gate status, all denominators and unresolved cases.

| Tests | Inputs and execution | What remains outside the check |
|---|---|---|
| P-0125–0127 | [D05](round2/05.md). Run each of `pilot.mjs`, `stress.mjs`, `incomplete.mjs` under `analysis/round2/05` with Node. The explicit `--score` flag repeats the historical campaign. | A matched formation twin is observationally identical by construction. The incomplete estimator can inherit a cubic bias. |
| P-0128–0134 | [D03](round2/03.md). Stage the Tinker, NYU and historical spectrum metadata using the documented fetchers. Verify [catalogue](../analysis/round2/03/metadata-audit.json), [spectrum](../analysis/round2/03/spectrum-coverage.json) and [comparison pins](../analysis/round2/03/multiplicity-pins.json). Each primary program in the archive takes a stage path and explicit `--score`. Follow the individual notes for support-only modes and alternate solvers. | Missing native inputs cannot be replaced by the saved contrasts. Unexplained rows, provisional labels, survey selection, shared calibration and within-group support limit interpretation. No GAMA oxygen outcome was scored. |
| P-0135 | [Inventory calculator](../analysis/round2/inventory.py), [LP review](../analysis/round2/01/inventory-review.md), [80-digit check](../analysis/round2/01/high-precision-inventory-review.md). All use stipulated inputs. | No independent conserved tracer or initial inventory was measured. Equal yields and a finite source cap are assumptions. |
| P-0136 | [D05](round2/05.md) and [D02](round2/02.md). Use `paired-drift.py --score` with the historical P-0077 paired rays. The original eigen solver missed its exploratory precision target in extreme covariance ratios. The [separate QR audit](../analysis/round2/drift-precision.py) isolates numerical conditioning. | One observer meridian, synthetic covariance, no source-acceleration measurements. |
| P-0137–0138 | [P-0083 metadata pins](../research/quasar-astrometric-drift-inputs.json) and [preparation](../protocols/P-0083.md). The two primary mask programs use `--score`. The P-0083 manifest points into local Git metadata and pins Windows checkout bytes for the ray file. The round checker verifies the LF and CRLF representations separately. | Repeating the mask calculation requires that local input. Measured quasar motion and drift values were never fitted. |
| P-0139–0140 | [I-0131](../iterations/I-0131.md). Use `--check` on `offgrid.py` and `transfer.py` for saved rays. Use `--score` only for full two-worker integrations. Check homogeneous controls, all step refinements and raw velocity as well as centered velocity. | Separate arithmetic reviewers reuse the same metric and light-cone solver. They do not independently validate the physics. |

### Other evidence across the six directions

| Direction | Positive information | Unresolved dependency |
|---|---|---|
| [01](round2/01.md) | [Carbon transitions](../analysis/round2/01/real-carbon-pair.md), [ESO exposure audit](../analysis/round2/01/eso-identity-status.md), supernova cadence and profile controls. | Exposure-level calibration and profile selection. A stable isotope mixture alone is not a clock. |
| [02](round2/02.md) | Angular rank, sensitivity to plate offsets, ACT template compression, second projection solvers. | Finite calibration precision and physical independence of the observables. |
| [03](round2/03.md) | Exact joins, parent roles, [luminosity support](../analysis/round2/03/luminosity-support.json), simulation membership checks. | The brightest rank exactly aliases the reference indicator among multirow objects. No luminosity-adjusted oxygen fit was run. Membership alone does not determine a descendant trajectory. |
| [04](round2/04.md) | Local elapsed-time bounds, lens and aperture examples, bounded production and finite hiatus. | Physical constraints on the intervening history. Angular aperture matching is not sufficient for line-response transfer. |
| [05](round2/05.md) | Scale controls, [chemical octant sensitivity](../analysis/round2/05/chemical-spatial-sensitivity.json), sky-cell and plate audit, drift templates. | Chemical category comparability and a physical second tracer with a distinct calibrated response. |
| [06](round2/06.md) | CEERS configuration ceilings, GAMA instrument and catalogue lineage, same-emitter velocity requirements. | Source masks, calibration, spectrum selection, previous-object overlap and realistic matched-source covariance. |

### What must not be silently promoted

The 14 CEERS pointing/source rows are a conditional metadata ceiling, not 14 verified spectra. The 162,377 GAMA metadata matches precede scientific cuts. A discrepancy in the prevalence of a stellar tag is not an abundance difference in dex or a measure of life. Atmospheric or astrophysical systematics, source acceleration and past production can be degenerate with a desired signal. Preserve the sub-threshold size result, the failed sky design and the raw-velocity counterexample in any subsequent summary.

## After the archive · I-0132 and the English report

[The assessment](ROUND2-ASSESSMENT.md) follows the archived session. [I-0132](../iterations/I-0132.md) gives the later protocols, recorded execution times and failure history. Its tables and the [interactive report](round2/report.html) use the saved results. The historical session did not have these two follow-up scores.

- Run `python -B tools/check-followup.py` from the repository root with assertions enabled. It checks the stored interpolation, scalar endpoint reductions, figure, projection identities, report links and all 24 displayed sky scores. It does not integrate new photon paths or read the original quasar file.
- Open `docs/round2/report.html` in a browser with the two adjacent SVGs. Alternatively, run `python -B tools/round2-report.py --out <external-report.html>` with a path in the chosen build directory. This [bundler](../tools/round2-report.py) embeds both figures. Use `--revision` with the full published commit to pin the outbound evidence links. The calculator runs offline. Its five-Gyr example uses the fixed laboratory inputs and conditional supply model in [I-0130](../iterations/I-0130.md).
- To repeat the expensive calculations, run `python -B analysis/redshift-grid.py --score --workers 6` and `python -B analysis/monopole-mask.py --score`. Store standard output in separate external JSON files. The first command reuses P-0077 nodes. The second needs the [pinned metadata](../research/quasar-astrometric-drift-inputs.json) and original fixtures. Compare numerical values and row identities, excluding run times. Keep all existing scored files intact.
- A separate numerical reduction can expose arithmetic errors. Shared solutions, masks and modelling choices still limit independence. The quasar calculation provides no measured drift or fitted distance to a centre.
