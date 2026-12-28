# Which inferences survive the six-direction review?

28 December 2026 · Post-session analysis. The [archive](ROUND2-ARCHIVE.md) records the original evidence before this review. [Reading levels and sources S59–S69](../sources/README.md) identify a focused literature check, chiefly abstracts plus selected methods and equations. No new empirical observations entered this review. [I-0132](../iterations/I-0132.md) describes the follow-up numerical test separately.

## What moved forward

The clearest technical gain is a check for false angular structure. The clearest observational finding is a small internal association that carries little information for predicting an individual galaxy. The most useful constraint on the original clock idea is an explicit example in which exact measurement of a ratio admits two histories. Those results have different evidence and different failure modes.

### 01 · Isotope clocks

A limited source budget fixes how much material can be added. It need not tell us when the material arrived. In [I-0130](../iterations/I-0130.md) an old population with late replenishment can give the same parent ratio as a much younger population. A toy reference capable of separating some cases would require both a calibrated initial abundance and preservation after emission. The redshift dates an emission event under a cosmological model. The proper time along a constituent's worldline since preparation is a different quantity.

[Otsuki et al.](https://arxiv.org/abs/astro-ph/0207596) showed why apparent agreement among lighter r-process elements does not imply a uniquely fixed actinide yield. Their U/Th comparison concerns elemental production models. It cannot be used as a measurement of the assumed initial ²³⁵U/²³⁸U ratio in P-0135. For the [carbon example](../analysis/round2/01/real-carbon-pair.md), the immediate observable is an isotope mixture. It could help diagnose a line shift but cannot alone provide a decay time.

**Decision.** Report ranges of possible later compositions conditional on the source, ionization, mixing and time model. Only attempt branch selection after independently bounding these terms. The 80-digit computation constrains numerical rounding and leaves the physical assumptions untouched.

### 02 · Directional structure and the idea of a centre

[Quercellini, Quartin and Amendola](https://arxiv.org/abs/0809.3675) proposed using changing angular separations to constrain observer displacement in specified inhomogeneous models. [Heinesen](https://arxiv.org/abs/2107.08674) describes links between angular and redshift drifts in nearby-source cosmography. These are precedents for the idea. A fitted direction alone does not determine the distance to a symmetry centre. A centre of a particular radial model is not a universal point of origin.

[Gaia EDR3](https://arxiv.org/abs/2012.02036) measured the apparent proper-motion dipole associated with Solar System acceleration at 5.05 ± 0.35 µas/yr. It supplies a real foreground example. The synthetic P-0138 unit test was axial, whereas a real vector need not align with the radial model. Multiplying its residual norm by Gaia's amplitude would not estimate real contamination. [Mignard and Klioner](https://arxiv.org/abs/1207.0025) give the vector-harmonic context. A partial sky, a frame rotation, source selection and nonuniform weighting can mix components.

**Decision.** Preserve the analytic angular response of the fitted nuisance terms. Validate any candidate geometry on a sky mask with real calibration covariance, a separately specified observer velocity model and control geometries. Retain the null sensitivity result in [I-0131](../iterations/I-0131.md).

### 03 · Catalogue role, gas chemistry and prediction

The signed full-sample role contrast has precedent. [Pasquali, Gallazzi and van den Bosch](https://arxiv.org/abs/1206.3458) found a higher gas-phase metallicity among satellites relative to equally massive centrals in an SDSS sample grouped by another algorithm. ASAP's comparison uses a different estimator, selection and role definition. Both analyses have SDSS ancestry. The similarity in sign offers context, not independent replication or numerical equivalence.

The 0.05907% plate-disjoint MSE reduction in [P-0134](../analysis/round2/03/predict-plate-result.json) corresponds to an RMSE change of only 0.00001354 dex. In contrast, the +0.005619 dex in [P-0131](../iterations/I-0129.md) is a difference of conditional means for two role categories. Confusing the two would greatly overstate prediction performance. The reference flag also encodes brightness rank. Adding the same rank as a control cannot separate its contribution. Continuous luminosity provides a different covariate and has only undergone a support audit.

**Decision.** An external comparison in GAMA should freeze a parent brightest-member definition and a secondary iterative definition, cross-match prior objects, match dimensionless aperture response and document changes of mass estimator before scoring. Treat a null or sign change under transfer as information about operator dependence. Do not select the best role definition after looking at line outcomes.

### 04 · Local time, light paths and predictions about the present

[Koksbang and Heinesen](https://arxiv.org/abs/2205.11907) study drift along nonradial light paths in an inhomogeneous geometry. Tracking the same source is essential. The saved fixed-worldline solver re-solves the ray endpoint as the observation time changes. That convention gives a derivative in a model. It does not expose the later state of a distant galaxy.

For a proposed population forecast, specify the emitting region, its possible descendants, the time slicing and the source and removal histories. A galaxy can exchange gas and merge between epochs. A comparison of ratios on the original cohort is different from a comparison of all matter now in a region. The [gravity and history checks](round2/04.md) illustrate why one endpoint correction cannot replace an integral.

**Decision.** Keep the numerical propagation problem separate from the population model. Couple them only through an explicit distribution of proper durations and source histories, then check against later simulation snapshots not used in development. No present-epoch abundance map follows from the drift experiment.

### 05 · Scale dependence and Galactic chemical analogues

A more sensitive spatial estimator recovers both the imposed geometry pattern and its exact formation twin. Improving precision cannot discriminate two hypotheses with identical predicted observations. A second tracer helps only when its responses to geometry and formation can be constrained separately. This is the issue demonstrated by the [tracer control](../analysis/round2/05/tracer-identification.mjs).

For the stellar analogue problem, [Ness et al.](https://arxiv.org/abs/1701.07829) compared field stars with cluster members. [Manea et al.](https://arxiv.org/abs/2310.15257) found that adding neutron-capture elements lowered their chemical doppelganger rate from 2.2% to 0.4% in a specific near-solar-metallicity sample. That statistic measures a different population and event from ASAP's 6.21 percentage-point cross-survey discrepancy in a near-minus-far tag contrast. The figures cannot be subtracted or used to define a life threshold.

**Decision.** A useful candidate experiment would calibrate abundance scales on overlapping stars, keep sky fields separate for evaluation and require reproducibility of the chemical similarity ranking after including measurement covariance. Test whether heavy elements add information above age, metallicity and selection. Even [planetary oxygen can have abiotic explanations](https://arxiv.org/abs/2104.06463). Nebular O3N2 and stellar abundance similarity are even further removed from a biological measurement.

### 06 · Measurement and attainable precision

[Cooke](https://arxiv.org/abs/1912.04983) found different peculiar-acceleration budgets for dense neutral gas and low-density absorption systems in simulations. [ESPRESSO SB2](https://arxiv.org/html/2603.02318v1) reports 3.56 m/s per year uncertainty for a particular slope fit, or 3,560 cm/s per decade. This is a unit conversion, not the forecast for any given galaxy. The low-redshift quasar mask uses hypothetical single-source precision of 1 or 10 cm/s per decade. A foreground absorber and the astrometric quasar need not be the same object. The CEERS configuration check concerns a separate line-reconstruction study and cannot close this gap.

**Decision.** Before another survey sensitivity claim, identify actual repeated spectra, epochs, calibration history, emitter correspondence and the angular reference frame. Do not assign a spectrograph stability specification or a stacked limit to every row.

## Priority

1. **Numerical work.** The [two follow-up tests](../iterations/I-0132.md) reduced raw interpolation RMS by roughly 95% without changing any centered velocity on the same grid. Three apparent threshold crossings vanished after allowing for the common redshift correction. Test any new background model on held-out redshifts and several radial shapes before interpreting a change in direction-only sensitivity.
2. **Observational work.** The most concrete available population test is independent catalogue transfer with harmonized aperture and group definitions. It directly tests the observed effect and can fail without a cosmological interpretation.
3. **Clock work.** Require a defensible production and conservation prior before inferring an age. Continue looking for chemical analogues as a separate task with a measurable survey-agreement criterion.

These conclusions do not change H0–H6. Their value is to specify which observations could distinguish hypotheses that currently predict the same data.
