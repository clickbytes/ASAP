# Two-hour research log

The [frozen archive](ROUND2-ARCHIVE.md) closes at 4786060. The [literature assessment](ROUND2-ASSESSMENT.md) and [I-0132](../iterations/I-0132.md) were completed afterwards and are excluded from the two-hour record.

2026-12-28 · 10:24:31–12:24:31 UTC research window. Starting point [I-0128](../iterations/I-0128.md), revision 467ba24. Six GPT-6.1 Sol specialists rotated through three worker slots. The lead coordinated, integrated, tested and performed additional calculations. Reanalyses remain exploratory. A separate implementation is software verification. Shared data and model assumptions count once.

## Read the results

[All 48 commits and 251 paths](ROUND2-ARCHIVE.md) · [What can be reproduced](ROUND2-REPLAY.md) · [Central claims](../claims/README.md) · [Sources](../sources/README.md)

1. [I-0129 · SDSS](../iterations/I-0129.md). The multirow contrast fell below its registered threshold. Within multirow groups the catalogue role is also brightest-member status.
2. [I-0130 · Population histories](../iterations/I-0130.md). A synthetic isotope clock can have two separated duration branches. The accompanying predictive audit finds a 0.059% MSE gain from SDSS catalogue role after excluding shared plates.
3. [I-0131 · Geometry](../iterations/I-0131.md). A numerical acceleration artifact can be removed. New direct ray comparisons support improved directional interpolation in this model. Zero of six trial axes meets the design threshold at either offset.

| Protocols | Type and decision | Evidence |
|---|---|---|
| [125](../protocols/P-0125.md), [126](../protocols/P-0126.md), [127](../protocols/P-0127.md) | Synthetic scale recovery improved from 82 to 400 guarded trials of 400 under the first matched quadratic model. Missing samples cut complete-case recovery. The available-point fit also recovers the shared formation twin. Identification remains blocked. | [Trials, controls, failed attempts](round2/05.md) |
| [128](../protocols/P-0128.md), [129](../protocols/P-0129.md), [130](../protocols/P-0130.md) | SDSS size gate failed. Continuous adjustment and plate offsets reduce the difference. | [Selection](round2/03.md), [solver](round2/02.md), [alternative](round2/06.md) |
| [131](../protocols/P-0131.md), [132](../protocols/P-0132.md) | Role contrast persists on narrower support. Reference versus singleton alone becomes uncertain. | [Full and restricted populations](../iterations/I-0129.md) |
| [133](../protocols/P-0133.md), [134](../protocols/P-0134.md) | Small internal improvement, including plate-disjoint folds. External usefulness unresolved. | [Folds](../analysis/round2/05/fold-support.json), [summary](../iterations/I-0130.md) |
| [135](../protocols/P-0135.md) | Conserved-inventory condition can exclude one age branch in a synthetic example. No measured reference supplied. | [High precision checks](../analysis/round2/01/high-precision-inventory-review.md) |
| [136](../protocols/P-0136.md), [137](../protocols/P-0137.md), [138](../protocols/P-0138.md) | Linked acceleration does not yield sufficient sensitivity. Real coordinates, synthetic drift signals. | [Grid, sky mask, interpolation](../iterations/I-0131.md) |
| [139](../protocols/P-0139.md), [140](../protocols/P-0140.md) | Both direct integration sets favor the dipole-preserving rule on both directional measures. Raw velocity error worsens at z=0.3. | [Ray review](round2/04.md) |

### Reproduction levels

Run `node tools/check.mjs` for the established programme and `python -B tools/check-round2.py` from the repository root for stored comparisons, offline controls, ray arithmetic and figure verification. Use Python with NumPy, pandas and SciPy and enable assertions. Add `--act` only with the pinned local ACT input. Some data-dependent analyses require separate staged catalogues and are documented in the six records below. The checker does not rerun observational scoring or integrate new rays. Original commands, inputs, runtime and limitations are recorded by stage. Keep the two survey cohorts and the simulated references separate.

### Decisions for the next iteration

1. **Numerical priority.** Vary redshift node spacing alone. Compare absolute velocity residuals with angular residuals after removing the same monopole. Retain the two existing checks as historical evidence. Reserve different positions and a second curvature profile for the next validation. Reusing the 32 rays to select a grid would make them development data.
2. **Observational priority.** Establish which actual objects have both a stable spectrum and a usable astrometric trajectory for the same emitter. A foreground absorption feature need not track the quasar. Without this support, scaling source counts cannot establish a detection.
3. **Chemistry priority.** Keep the initial failed prediction. Validate brightest-member labels, paired aperture effects and overlap exclusions before an external GAMA comparison. Report tag disagreement across stellar surveys before using any local fingerprint. Do not rank biological targets from these data.
4. **Clock priority.** Establish a physically conserved reference and yield budget or retain the set of allowable histories. A numerical interval without an observational normalization is still conditional.

No experiment in this session identifies a universal centre, converts the observable horizon into a boundary, infers a decay-rate variation from chemical enrichment or establishes life. The new numerical evidence does support testing a specific interpolation correction under more physical models.

| Direction | First dependency | Follow-up decision |
|---|---|---|
| 01 clocks | Cross-survey calibration | Test identifiability of shape under selection |
| 02 spatial | Compression loss | Compare spatial summaries with nuisance projection |
| 03 chemistry | Group labels and completeness | Verify joins before abundance access |
| 04 gravity | Endpoint ambiguity | Test whether independent constraints reduce the span |
| 05 scales | Curvature power | Require shared-formation controls |
| 06 measurement | External field metadata | Verify aperture and wavelength support before flux access |

## What changed the next experiment

| Record | Evidence and limit | Next discriminating observation |
|---|---|---|
| [01 · Clocks](round2/01.md) | The [carbon pair](../analysis/round2/01/real-carbon-pair.md) has opposite isotope shifts. A mixture measurement requires exposure-level relative wavelength calibration. Stable carbon alone provides no decay age. | Link the actual science exposures to their calibrations and measure inter-order errors before fitting the isotope mixture. |
| [02 · Direction](round2/02.md) | Arbitrary plate offsets preserve all eight angular modes algebraically but leave just 1.64–4.78% of each original centered mode norm in this footprint. This is a geometric conditioning test. | Use external calibration or repeat observations across plates. A common direction would still need competing velocity and selection models. |
| [03 · Chemistry](round2/03.md) | The [SDSS association](../iterations/I-0129.md) falls below the registered size benchmark. Splitting catalogue roles reveals opposite signs in the original fit. | Validate the role definitions against a documented group finder, then compare predictive gains in a separate survey. |
| [04 · Gravity](round2/04.md) | Endpoint rates do not determine elapsed proper time. Quantitative restrictions on intermediate histories shrink the allowed integral. | Obtain a dynamical bound or an independent integral. Report an interval over admissible histories. |
| [05 · Scale](round2/05.md) | Improved synthetic curvature recovery also recovers a matched formation confounder. In the separate stellar analysis, dropping any one supported octant leaves a 5.45–7.22 percentage-point cross-survey discrepancy in the near-minus-far chemical tag contrast. | Require a different observable for geometry and joint stellar calibration for a local chemical fingerprint. Neither result identifies life. |
| [06 · Measurement](round2/06.md) | Only 14 CEERS pointing/source rows meet both the prospective strict width and three-nod configuration requirements. The lower bound on usable spectra remains zero. A separate GAMA metadata join has 162,377 candidates before scientific cuts. | Verify source masks, common aperture response and prior-object exclusions. Freeze a separate survey protocol before reading line outcomes. |

### Decision path

```mermaid
flowchart TD
    A[Observed light and catalogue metadata] --> B{Which quantity is identified?}
    B --> C[01 isotope ratio or light-curve shape]
    B --> D[02 sky modes after calibration]
    B --> E[03 chemical proxy conditional on selection]
    C --> F[04 integrate a bounded local history]
    D --> G[05 test scale recovery against formation twins]
    E --> H[06 check independent measurement support]
    F --> I{Can competing histories still agree?}
    G --> I
    H --> I
    I -->|Yes| J[Publish the ambiguity and request a different observable]
    I -->|No under stated assumptions| K[Freeze a prediction and test on independent data]
    J --> A
    K --> L[Retain failed tests and review transfer limits]
```

## Log in UTC

The [SDSS research record](../iterations/I-0129.md) separates the registered size benchmark from subsequent diagnostics. The other directions retain their own execution notes and limitations.

- 10:24 · Launched 03, 05 and 06. Initial priorities are group support, estimator power and third-field metadata. Second rotation covers 01, 02 and 04. Later cycles depend on the first findings.
- 10:32 · 03 found 559,028 rows and an apparent group schema mismatch. 06 recovered complete MAST pagination and is checking custom aperture metadata with transport provenance. 05 tested local polynomial estimators and identified missing-corner sensitivity. Keep calibration and outcomes closed.
- 10:35 · 03 and 05 finished first pass. The 05 reviewer reproduced 03 with staged metadata. 01 and 02 launched. Next checks include DR7/DR8 bridge coverage and missing-stencil bias. 06 recovered 313 medium MSA IDs, with 306 numeric matches per grating. Source identity remains unresolved.
- 10:36 · 04 launched. Offline integration via python -B tools/check-round2.py passed 03 (1.489 s), 05 (0.175 + 0.109 s) and 06 (0.154 s). See [03](round2/03.md), [05](round2/05.md), [06](round2/06.md).
- 10:44 · Registered P-0125 in 50149fc for a paired fresh-seed pilot after reviewing the exact quadratic variance. 01 found that a band center restriction does not guarantee common spectral support. Do not equate catalogue summary dates with the actual metadata envelope.
- 10:50 · 01 and 02 finished. Offline replay passed in 0.130 s and 8.953 s respectively. [Clock metadata](round2/01.md) and [projection audit](round2/02.md) show that selection and compression require explicit controls. 03 resumed on identity support. 05 implementing the registered pilot before scoring.
- 10:53 · P-0125 implementation 7c7cad0, one fresh-seed score in 3.418 s. Recovery 400/400 versus 82/400 under original synthetic assumptions. F-shared passed identically. 02 independently reviewed the implementation and counts. DR7 bridge mapped 141,984 B0 IDs but NYU reruns disagree. 06 and 02 resumed for identity and covariance work.
- 10:58 · P-0126 registered in 9f9bd3b before fresh runs. 01 found 1,472 quadrant rows represent 23 exposure opportunities. 06 located source positions in MSA configuration metadata after catalogue pointing centers proved unusable. The 316 matches share release ancestry. Keep source fluxes closed.
- 11:04 · All six flows passed offline checks. 04 analytic and ODE checks took 0.880, 1.151, 0.839 and 0.801 s. 05 P-0126 recovered 400/400 with either noise prescription and 125/400 with missing stencils. All 125 supported cases passed. P-0127 registered in 91489cc. 06 aggregate consistency verified. 04 returned for physical precision bounds and 03 for NYU identity.
- 11:08 · P-0127 implementation 6a67c9d. The available-point fit recovered 400/400 versus 118/400 complete-case. Exact cubic perturbation shows an extra bias under asymmetric missingness. Do not equate polynomial recovery with model identification. All offline controls passed in portable mode. ACT replay separated behind --act. 02 next computes partial calibration bounds.
- 11:14 · 03 recovered 107,243 conservative metadata matches. Under complete group metadata 14079 provisional multirow galaxies motivated P-0128, committed a3a3703 before measuring this contrast. Both the historical outcome and catalogue limitations are known. 01 and 04 reviewed isotope rank, 06 checked support and estimator controls.
- 11:18 · P-0128 outcome access released for the primary calculation after independent preflight agreed on 79,572 retained objects in 377 classes and 101 blocks. Implementation commit 1393a72 includes the masked support and second implementation. Defaults leave the outcome closed.
- 11:21 · P-0128 primary score 28.464 s. Both implementations agree within 4e-16 dex on +0.00302620 [0.00199495, 0.00405745] dex. The prediction failed the 0.005 dex benchmark. P-0129 predefines a separate exploratory decomposition and residual balance test. 05 examines tracer selection, 04 checks a lensing alternative.
- 11:25 · Halfway review. Six branches now have repeatable controls. P-0129 primary calculation reached JSON serialization but NumPy bool failed after 91.189 s. Second implementation finished. Restrict repair to serialization, keep sample, model and thresholds fixed. Next priorities are independent comparison, plate calibration and spatial support.
- 11:30 · Serialization repair 2942901 passed. P-0129 adjusted difference +0.002043 dex, P-0130 +0.001941 after fitting 1,886 plate intercepts. Published-size prediction remains failed. P-0131 predefines a within-group role diagnostic. The [contrast figure](round2/oxygen.svg) uses only committed summaries.
- 11:34 · P-0130 independent Schur check agreed within 1.3e-16 for interval endpoints. P-0131 detected opposite signed role associations. Other minus reference +0.005619 dex, 95% spatial interval [0.003199,0.008039]. Requested an alternative numerical implementation and a within-group support audit before interpreting it.
- 11:40 · Only 32 groups support an exactly within-stratum role comparison. P-0132 restricted to common classes with 53,540 rows. No within-group claim. Design 334f5af and implementation 8b111be before scoring. The six-direction summary distinguishes identification, precision and catalogue selection.
- 11:42 · P-0132 one score, 91.128 s wall. The narrower population gives +0.004429 dex [0.001577,0.007282] with quadratic terms. Requested Schur verification. Earlier integrated check python -B tools/check-round2.py --act passed in 34.830 s.
- 11:49 · P-0133 f1a6b86, primary code 41a4bcf and alternative abb2695. Primary released after its code commit, alternative after both. All 101 training designs supported. Requested an audit of shared plate rows and group versus object block membership. Aperture controls show why matched angular sizes are insufficient across surveys.
- 11:52 · P-0133 scored in 36.934 s, numerical replication 61.515 s. MSE down 0.05960%, 67/101 positive. python -B tools/check-round2.py --act passed in 31.762 s. A small gain is not a useful predictor by itself. P-0134 de59f7c tests whether removing test plates from training is feasible and changes this finding.
- 11:57 · P-0134 metadata cleared all folds. Frozen code 706d389, primary 62.229 s. Zero shared group, plate or row IDs. Role MSE improvement 0.05907%, still 67 blocks positive. Alternative 24bfed3 released. 01 and 04 found disjoint synthetic duration intervals. P-0135 0295516 introduces an independently calibrated conserved inventory. New conditional region computed in 0.224 s internally via python -B analysis/round2/inventory.py. Independent review requested.
- 12:01 · Independent LP review reproduces seven inventory cases. python -B tools/check-round2.py --act passed in 17.793 s after the plate check and clock extension. P-0134 second implementation ran for 118.528 s. The separate GAMA review finds 7,856/70,002 grouped rows sensitive to centre choice. In SDSS all 416,156 self-rooted labels point to the strictly brightest entry. Centre semantics need to follow the parent catalogue. Additional work on yield uncertainty, angular calibration and linked drift nuisances.
- 12:06 · Remote a1472f8 verified after 156 assertions and 2,672 links (node tools/check.mjs 6.236 s), extended checker 34.344 s. The first local Polish report update failed due to multiline quoting. Corrected serialization, added a generation failure guard and tested both viewports plus the live isotope calculation. P-0136 447f057 and verifier 670010c6. Reviewer 04 confirmed units. Coordinator set zero absolute tolerance for tiny derivative tests, repeated python -B analysis/round2/05/paired-drift.py (114 checks, 0.070 s internal) and python -B analysis/round2/02/verify-paired-drift.py (0.019 s) without fixture scoring.
- 12:12 · P-0136 failed the (1,1) design benchmark. Primary wall 0.384 s, alternative 0.195 s. Mixed-unit eigensolver missed exploratory 1e-9 agreement in extreme covariance ratios. Analytical variance normalization plus QR (python -B analysis/round2/drift-precision.py, 0.047 s internal) agrees within 4.11e-14 relative across 216 joint norms. Verifier initially compared LF bytes to a Windows pin. Now checks both representations. P-0137 ca99fef scored in 27.675 s, checked in 33.414 s, both offsets zero of six axes. P-0138 f86048c addresses cosine interpolation while keeping these failed tests.
- 12:21 · P-0138 d290165 ran in 83.599 s wall. Unit axial dipole residual falls below 8.1e-14 without meeting the sky benchmark. P-0139 8e89459/d5f5adc and P-0140 d060e04/702b3d5 fresh direct integrations ran in 123.163 and 93.410 s internally. All eight directional RMS comparisons improve, while raw velocity worsens at z=0.3. Separate scalar review passed 124 checks per set. python -B tools/check-round2.py --act passed in 27.183 s. The local interactive report passed 390 and 1200 px layout and numerical controls. No hypothesis status changed.
- 12:23 · Remote dedfd53 verified. node tools/check.mjs passed in 3.952 s (156 assertions, 2,792 links and 16 pinned gitlinks). The second configuration python -B tools/check-round2.py without --act passed in 16.456 s with the ACT replay explicitly skipped. The two configurations used the same checkout. High-precision review covered seven finite boundaries and three log thresholds. Final report interaction checks reproduce the five-Gyr bounds. Publication and clean tracked-state review conclude the session.
