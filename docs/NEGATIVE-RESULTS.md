# Negative results and scope of exclusions

## 2026-12-28 · Indicator, aperture, line-spacing and calibration checks

- [I-0136](../iterations/I-0136.md): the negative gas-mixing difference does not carry over between abundance indicators; with N2 it is positive by construction.
- [P-0144](../protocols/P-0144.md), [I-0141](../iterations/I-0141.md): the aperture share reads undetermined. The O3N2 prediction of a minor share was missed.
- [I-0137](../iterations/I-0137.md): the exploratory MaNGA maps cannot be reweighted to the SDSS classes.
- [P-0143](../protocols/P-0143.md): a DESI design was rejected before registration; at the expected effect it could almost never return support.
- [I-0139](../iterations/I-0139.md): the −1,875 ppm [O III] spacing offset is not a usable physical measurement. In the continuum-subtraction test one of the stated expectations failed.
- [I-0140](../iterations/I-0140.md): the calibration result is agreement between pipelines from one constant offset, not accuracy.

## 2026-12-28 · Transfer, selection and tooling checks

- [I-0134](../iterations/I-0134.md): GAMA DR4 spectra cannot support the near-versus-far oxygen comparison; 0 of 13 classes have enough galaxies on both sides with AAOmega spectra alone.
- [I-0133](../iterations/I-0133.md): the SDSS sign reversal stays negative in 54 rebinned and re-cut variants, but its sign is not identified under a worst-case estimand without [O III]. The N2 indicator gives one third of the value.
- [Correction to D06](round2/06.md): the GAMA portal truncated a bounded query; 178,590 should be 86,674.

## 2026-12-28 · After the two-hour session

- [P-0141](../iterations/I-0132.md) reduced raw velocity errors with a reference common to all angles. Its contribution to centered velocities vanishes. Adding a redshift knot separately increased centered RMS by 3.39% at scale 1 and redshift 0.45.
- [P-0142](../results/monopole-mask.json) retains zero passing directions for both offsets once the known redshift-only correction is represented in the fit. Three apparent crossings at the larger offset were sensitive to omitting that column. The pure background never crossed the threshold. No sky drift was measured.

## 2026-12-28 · Two-hour follow-up

- [P-0128](../iterations/I-0129.md) missed the 0.005 dex SDSS size gate. Splitting catalogue roles changed the estimand. The [small predictive improvement](../iterations/I-0130.md) does not reverse the failure.
- [P-0125–0127](round2/05.md) recover a shared formation twin as readily as the intended geometry. Including incomplete stencils does not identify a physical cause.
- [P-0135](../iterations/I-0130.md) retains two branches even at exact normalized slow inventory 1.15. Better precision alone need not select a history.
- [P-0136–0140](../iterations/I-0131.md) found an interpolation artifact and failed the sky design. Correcting the axial dipole did not make an axis pass. The raw velocity counterexample at z=0.3 excludes uniform numerical improvement.

## Earlier exclusions

The [Pantheon+ directional residual screen](../iterations/I-0014.md) failed its fixed threshold (p = 0.550 with full covariance). This excludes a positive detection in the chosen three-template test. The analysis did not fit a displaced-observer metric.

The [stellar synthesis redistribution test](../iterations/I-0015.md) found a pair of populations with identical age and metallicity marginals and a total variation difference of 0.253 in formed-mass allocation. Its whitened spectral separation was 0.0214 under the stated S/N 50 noise and continuum model. Recovery of one strong mode cannot establish recovery of the joint population history. Transfer across SSP families is a separate question.

The [nebular observing experiments](../iterations/I-0010.md) found an unresolved advantage for spectral feedback in PHANGS, a failed cross-survey transfer of an Hα-assisted estimator, and higher held-out error for adaptive sampling relative to a simple Hα allocation. They constrain the tested algorithms at the registered virtual-field cost. Ordinary photometric allocation remains a strong baseline for future scheduling.

The laboratory preserves failures and counterexamples rather than replacing them with a more flexible theory after each result. A negative computational result is conditional on the assumptions and data; a logical counterexample rejects an unconditional implication; neither is an observational exclusion of all alternatives.

| ID | Claim tested | Evidence | What fails | What remains open |
|---|---|---|---|---|
| N01 | Aging in different environments implies cosmic drift | Re/Dy empirical ionization controls; H0/H1 | Conflation of local state and laws | Matched-state drift with independent field response |
| N02 | Frozen alpha-only linear drift crosses three selected Q thresholds at 8 Gyr | I-0002, 0/3; 28 assertions | Threshold crossing in selected surrogate and stated interval | Real derivatives, other channels, nonlinear/correlated trajectories, rate shifts without crossings |
| N03 | Smooth mass-parabola optimum shifts by whole proton counts in same envelope | I-0002, 0/235 rounded shifts | Large continuous-valley displacement in that approximation | Shells, pairing, true thresholds; no all-nuclide claim |
| N04 | One population abundance uniquely determines age | I-0002/I-0003, same survival at two rates/durations | Uncalibrated age inversion | Independent rates, formation priors, multiple clocks |
| N05 | All chronometers identify time and coupling drift | I-0002, equal response rows | Rank-deficient inverse | Distinct calibrated sensitivities with sufficient rank |
| N06 | Apparent ensemble aging implies intrinsic nuclear aging | I-0002, mixtures of constant hazards | Single-state inference from pooled hazard | Matched pure-state H3 experiment |
| N07 | Cosmic age equals mean matter age universally | I-0003, renewal saturation and newborn reset | Monotone global clock from mean age | Calibrated tracer-specific records, relational clocks |
| N08 | Equal tracer age uniquely fixes cosmic age | I-0003, 3 example FLRW histories | Age-only geometry inference | Independently known formation and expansion history |
| N09 | A launch origin necessarily produces age gradient | I-0004, simultaneous ballistic launch | Logical implication from origin alone | Specific delayed formation/front/profile models |
| N10 | An age dipole yields center distance directly | I-0004, D=5 vs 10 Gly with formation nuisance | Unique inverse without independent curvature and formation constraints | Joint calibrated clock/geometry inversion |
| N11 | Radial curvature in observed age proves physical radial age gradient | I-0004 homogeneous uncorrected lookback | Conflation of past light cone and spatial slice | Joint light-cone model and directional residuals |
| N12 | A local age map determines global spatial extent | I-0004, arbitrary exterior truncation of same toy field | Unconditional local-to-global inference | Independent boundary/topology or global dynamical assumptions |

Also imported (not new ASAP results): BABE I-0014 liquid-drop RMS 3.313 MeV limits absolute low-Q prediction; NICEIL I005 disagreements between mass-model separation masks limit confidence in extrapolated boundaries; BABE previously refuted its simple center-outward expansion variants. These results remain in their originating projects; ASAP does not reverse them.

All empirical-looking numerical inputs are dated and identified in the [sources](../sources/README.md). No all-isotope scan, definitive new clock, discovery of varying constants, physical center or finite global size has been achieved.

## I-0006 additional negative controls

N13: counting commutative monomials or cancellation roots as distinct laws/evidence fails because all dimensionless products in this model reduce to three groups. N14: constant inward field magnitude does not imply accelerated expansion. N15: local gradient/Hessian center inference is insufficient: nonspherical fields yield false centers, and a cubic perturbation can be indistinguishable from the radial scalar at a single point to second order. The 32 guard assertions illustrate these explicit counterexamples. [P0-F](FRACTAL-FIELD.md) retains the need for independent multi-patch null tests; no exclusion of all inhomogeneous cosmologies follows.

## I-0007/I-0008 — additional failed gates

N16: the fixed local multi-scale derivative guard fails its registered sensitivity target: 76/400 strong radial candidates versus required >=80%. N17: homogeneous ages without lookback correction pass that guard 400/400; observer-centered age gradient can be observational. N18: the pooled quadratic estimator fails to accept the nonquadratic radial R2 family (0/400, exploratory, not a failed required performance gate). N19: even matching two fields over disjoint patches does not identify physical geometry when shared formation produces identical observations (F-shared and R1 exactly paired in both methods). [Full report](B4F-CENTER-BENCHMARK.md). These are synthetic conditional results and explicit nonidentifiability counterexamples, not exclusion of all geometry models.
