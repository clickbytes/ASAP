# What the six-hour ASAP investigation established

**28 December 2026 · Research window 03:17:10–09:17:10 UTC · Scientific record through I-0127.** This retrospective explains the conclusions in terms of the assumptions and samples that support them. The original prediction files and thresholds govern the individual decisions. The session produced forecasts in simulations, measurements of selected data and tests of measurement sensitivity. A reconstruction of the present state of a real distant galaxy remains open.

[All 117 experiments and controls](SESSION-REGISTER.md) · [57 input records and 280 commits](SESSION-ARCHIVE.md) · [Run log](SESSION-2026-12-28.md) · [Decision graph](SIX-HOUR-RESEARCH-FLOW.md) · [Replay](SESSION-REPLAY.md) · [Claims](../claims/README.md)

## Questions and answers

| Question | Strongest supported answer | What would move the investigation forward |
|---|---|---|
| Can we forecast a later galaxy from earlier light? | Extra information improves simulated oxygen forecasts under specific error models. A spectrum taken today samples one emission epoch per source. | Establish how well a real spectrum measures the required state and validate forecasts on independent simulations and population observations. [Forecasts](#later-galaxy-composition) |
| Can missing information in a spectrum be recovered? | The answer depends on the tracer. A calibrated physical profile beats the chosen neighbor predictor for sulfur in both JADES fields. The oxygen result favors neighbors by point estimate. | Test both predictors in a third field with the same masks and apertures. [Measurements](#what-the-telescope-measures) |
| Can a half-life tell us what is there today? | A specified closed cohort has a computable survival ratio. Unknown production, ionization, removal and mixing allow multiple histories. | Obtain independent constraints on those histories and isotope-specific measurements. [Clocks](#isotope-clocks-and-local-history) |
| Does time affect the shape of the signal? | DES widths broaden with redshift. The measured rise versus decline contrast is sensitive to filter treatment. | Repeat with independent rest-frame coverage, wavelength control and population selection. [Light curves](#supernova-time-profiles) |
| Can we identify a Solar-like region or life? | Repeat spectroscopy can improve prediction of a chemical tag. Instrument transfer and planet-detection completeness still limit interpretation. | Validate the tag against independent measurements, then calibrate detection and false positives on comparable targets. [Analogues](#chemical-analogues-and-kepler) |
| Can we locate a cosmic center? | Homogeneous FLRW has no preferred spatial center. In specified radial alternatives the tested observations cannot resolve the proposed offsets. | Predict an independent signal that survives calibration, formation history and plasma uncertainty. [Geometry](#observer-position-and-causal-reach) |

### Reading the numbers

- **O/H** denotes an oxygen-to-hydrogen number ratio. **Dex** denotes a base-ten logarithmic difference. An abundance shift of $d$ dex multiplies the ratio by $10^d$. An emission-line flux divided by Hβ is a different dimensionless measurement.
- **MAE** is the mean absolute value of prediction minus target in the stated units. A positive gain means the comparator loss exceeds the tested method's loss. A **gate** is the decision threshold in the associated protocol. Results can improve while still missing that threshold.
- **Coverage** is the fraction of target values inside a predictive interval. A bootstrap interval for a score, a range over simulation volumes and a range over alternative assumptions quantify different kinds of uncertainty. Only the recorded resampling unit enters each interval.
- **Support** counts the eligible objects or independent groups left after matching and selection. Repeated exposures, simulated draws and alternate analyses of one sample share information. The register gives the primary evidence type for each step. [Terminology and units](GLOSSARY.md)

## From a photon to a forecast

Three time coordinates enter the original question. Cosmic epoch $t_U$ labels a slice of a specified cosmology. Proper time $\tau$ accumulates along the source trajectory. Preparation age is the proper time elapsed since a specified state was created. A sample can contain material of many preparation ages with different histories. The same redshift can describe galaxies with very different histories. [Hypotheses](../HYPOTHESIS.md) · [Time mapping](REDSHIFT-MATTER-EVOLUTION.md)

In a homogeneous expanding model the emission lookback is

$$
t_0-t_{\rm emit}=\int_0^{z_{\rm cos}}\frac{dz}{(1+z)H(z)}.
$$

Velocity, gravity, clock exposure and the wavelength calibration enter at different stages. In the specific weak-field grid, the largest U/Th change from shifting the emission epoch is 0.002161 dex. The accumulated proper-time contribution reaches only 0.0000237 dex. The extrema occur at different redshifts. Both numbers depend on the imposed speeds and exposure history. [I-0090](../iterations/I-0090.md)

```mermaid
flowchart TD
    O[Observed spectrum and redshift] --> E[Emission epoch under a specified geometry]
    O --> M[Line measurements with aperture, errors and selection]
    M --> V{Does the measurement predict a masked observable?}
    V -->|No| R[Revise the observation model and test a new sample]
    V -->|Yes| A[Check an independent abundance reference]
    E --> F[Follow a population over an explicit time interval]
    A --> F
    F --> D[Separate descendant availability from its composition]
    D --> Q[Score distributions, errors and interval coverage]
    Q --> U[Conditional forecast for a defined population]
    O --> S[Repeat and cross-instrument chemistry tests]
    S --> K[Verify planet recovery on matched targets]
    E --> G[Compare radial and homogeneous light cones]
    G --> N[Project out calibration, plasma and formation effects]
    N --> H[Ask which geometric parameters remain identifiable]
```

The diagram is a dependency map. Several steps have only synthetic support. The galaxy, stellar and geometric branches use different populations. Their separate success criteria prevent a good line fit from being interpreted as an age, a detection of life or a location in the Universe.

## Later galaxy composition

**Prediction target.** The forecast concerns gas oxygen to hydrogen abundance on an identified simulated descendant. A branch can merge, cease star formation or lose a valid label. The first question is whether a comparable label exists. The second asks for its distribution conditional on availability. Both use a time-specific population definition. [I-0039](../iterations/I-0039.md) · [I-0045](../iterations/I-0045.md) · [I-0049](../iterations/I-0049.md)

**Why gas information matters.** A synthetic reservoir with identical oxygen concentration can have a different oxygen inventory and future inflow. In local catalogue pairs similar in optical oxygen proxy, stellar mass and star formation, the median absolute CO luminosity difference is 0.147 dex for 458 overlapping detection pairs. A smaller atomic-gas comparison gives a median lower bound of 0.350 dex for 49 pairs. Shared objects and upper limits preclude treating these as independent precise differences. Transferring a CO-based predictor to ALLSMOG subsequently missed its target in both sky blocks. [I-0016](../iterations/I-0016.md) · [I-0026](../iterations/I-0026.md) · [I-0029](../iterations/I-0029.md) · [I-0082](../iterations/I-0082.md)

**Which information transfers.** Adding gas mass missed the original 0.01 dex improvement in TNG. The first direct TNG fit lost to simple persistence in all six Astrid horizon and volume comparisons. A new TNG distribution test passed, and offset calibration improved both joint and persistence forecasts in Astrid. Common global relaxation retained gains in SIMBA, while the preferred Astrid matched aperture lost in SIMBA. These changes explain why later tests used several comparators. [I-0030](../iterations/I-0030.md) · [I-0034](../iterations/I-0034.md) · [I-0037](../iterations/I-0037.md) · [I-0038](../iterations/I-0038.md) · [I-0065](../iterations/I-0065.md) · [I-0080](../iterations/I-0080.md)

**How much would a second measurement help?** The Astrid experiment follows complete simulated lineages across 8.229 Gyr. A hypothetical measurement 2.693 Gyr after departure reduces mean absolute error from 0.10942 to 0.09352 dex. The three volumes contribute 155, 126 and 153 objects, only 39.9–42.9% of each eligible early population. A telescope observing that galaxy once cannot supply the later measurement used in this experiment. [I-0089](../iterations/I-0089.md)

With independent Gaussian midpoint errors, log-score gains stay positive at 0.07 dex in both seeds and turn negative at 0.08 dex. The experiment brackets a change on the tested grid. Real aperture bias, unresolved regions and selection have different error distributions. A separate noise-calibration experiment recovered 79.38% and 78.97% coverage at nominal 80% for two specified horizons. Extrapolating earlier in time had produced only 39.52% coverage at z ≈ 1.48. [I-0096](../iterations/I-0096.md) · [I-0079](../iterations/I-0079.md) · [I-0069](../iterations/I-0069.md)

### Why the 60/40 rule was tried

A nine-line update gains 0.05703 nats on the synthetic single-zone case and loses 0.05205 on the mixture. A hard rule for accepting a spectral update missed its required gain over a direct forecast. The next protocol tested a mixture of two normalized predictive densities at each possible later abundance $y$. [I-0104](../iterations/I-0104.md) · [I-0116](../iterations/I-0116.md) · [P-0115](../protocols/P-0115.md)

$$
p(y)=0.60\,p_{\rm direct}(y)+0.40\,p_{\rm spectrum}(y).
$$

The weights apply to densities. A gain in nats is the average reduction in negative natural log density assigned to the available label. It cannot be read as a percentage of galaxies predicted correctly. Central interval coverage reports how often the nominal 80% interval contains the simulated value. Interval width is in dex. A wider interval can increase coverage.

| Comparison | Complete evaluation lineages | Gain over direct, nats per label | Positive volumes | Coverage, direct → mixture | Width, direct → mixture |
|---|---:|---:|---:|---:|---:|
| Astrid, weight chosen on calibration volumes | 434 | +0.09902 | 3/3 | 78.05% → 82.84% | 0.255 → 0.292 dex |
| TNG, same weight fixed in advance | 393 of 401 | +0.02354 | 2/3 | 84.90% → 87.92% | 0.573 → 0.636 dex |

Astrid CV6–8 chose the global weight from 0 to 1 in steps of 0.1. CV9–11 supplied the score. The proposed two-weight refinement missed its own gate by losing 0.00105 nats to the global rule. TNG used CV0–2 for endpoint fits, CV3–5 for component calibration and CV9–11 for evaluation. Removing 4, 1 and 3 out-of-range lineages left 141, 124 and 128. Gains over direct were +0.03029, −0.00776 and +0.04811 nats. The blend beat always updating in all three, by 0.07795 nats on average. [Astrid result](../iterations/I-0117.md) · [TNG protocol](../protocols/P-0117.md) · [TNG result](../iterations/I-0119.md) · [Per-volume data](../results/camels-tng-midpoint-density-transport.json)

Each volume has equal weight. The two synthetic spectral families and four error draws per lineage share the underlying labels. Earlier work used these volumes, and TNG supplied the endpoint model. The observed transfer is conditional on the observation generator. A new phase, independently specified observation errors and a verified abundance reference would test generalization.

### Can stochastic histories put a lower bound on forecast error?

Six Butterfly realizations share an initial phase. Matching a single most-bound particle gave 7, 2 and 5 candidates after identity, position and mass cuts. None met the complete close-state requirement. The follow-up read particle IDs in 42 bounded responses totaling 134,528,031 bytes, checked the native-to-tree keys and replayed the aggregate exactly. A first loader assumed every particle belonged to a group. The repair validates the grouped prefix and permits ungrouped trailing IDs. [I-0109](../iterations/I-0109.md) · [I-0122](../iterations/I-0122.md)

| Stage | Runs 0/1 | Runs 2/3 | Runs 4/5 |
|---|---:|---:|---:|
| Mutual unique maxima with any overlap | 2,299 | 2,255 | 2,252 |
| Of those, eligible departures on both sides | 304 | 309 | 315 |
| All candidates after Jaccard ≥ 1/3 | 380 | 358 | 373 |
| Of those, eligible departures on both sides | 0 | 0 | 0 |
| All candidates after position and mass | 368 | 339 | 355 |

For two sets of 64 IDs, $J=k/(128-k)$ requires at least 32 common IDs. That cut removes every eligible pair before geometric filtering. The half-box shift retains zero candidates. Neither the empty comparison nor the looser set estimates stochastic divergence. The next test must independently check the particle ordering and offsets and quantify false matches before using abundance outcomes. [I-0127](../iterations/I-0127.md) · [Stage counts](../results/camels-butterfly-support-audit.json)

## What the telescope measures

A gas abundance is inferred from a spectrum through a model of emission, dust, excitation and aperture. The age and metallicity distribution of the stars is a separate inference. In two stellar synthesis libraries a particular change involving about a quarter of formed mass leaves very little integrated-light contrast, while another change is easily distinguishable. In the corresponding designed control 30 paired labels with 80% accuracy per feature reach 91.60% balanced accuracy. The pairing carries information missing from the separate marginal distributions. [I-0015](../iterations/I-0015.md) · [I-0019](../iterations/I-0019.md) · [I-0020](../iterations/I-0020.md)

| Question | Measurement or control | Implication |
|---|---|---|
| Can aperture alone change the oxygen proxy? | The median absolute change is 0.03606 dex on PHANGS regions and 0.01251 dex on 47 MaNGA seeing-selected hosts. | The 0.03 dex magnitude criterion does not transfer across these samples. [I-0059](../iterations/I-0059.md) · [I-0066](../iterations/I-0066.md) |
| Do two observing modes agree? | For paired JADES [O III]/Hβ, the high-minus-low median mode shift is +0.01404 dex in GOODS-N and +0.04212 dex in GOODS-S. | Neither meets 0.05 dex. The original aperture comparison required amendment when release columns were missing. [I-0073](../iterations/I-0073.md) |
| Are nine strong and weak lines measurable to design precision? | Among 1,826 JADES galaxies, 1,324 have finite positive errors for all nine in both apertures. Zero meet joint nine-line precision, 21 pass seven-line precision and 216 pass the four-line S/N test. | Error availability and diagnostic precision impose different cuts. [I-0100](../iterations/I-0100.md) |
| Does increasing signal help a wrong physical model? | With JADES error shapes and artificial mixtures, improving every line changes MAE from 0.16669 to 0.17132 dex. Single-zone error improves to 0.08303 dex. | Further precision can amplify model error. [I-0101](../iterations/I-0101.md) · [I-0114](../iterations/I-0114.md) |
| Can a simulation calibrate its own uncertainty? | Matched mixture calibration gives 81.3% coverage in both synthetic sets at about 0.637 dex width. Using single-zone residuals gives 60.4% and 64.6%. | Calibration depends on the mixture and obscuration assumptions. [I-0102](../iterations/I-0102.md) |
| Do selected real regions show the same effect? | On PHANGS coadds, the equal-Hβ comparison adds 0.00014 dex MAE. In the constructed MAPPINGS mixtures the seven-line joint contrast adds 0.03107 dex, below 0.06 required. | These sample definitions test different contrasts. Reused model corner spectra limit independence. [I-0110](../iterations/I-0110.md) · [I-0115](../iterations/I-0115.md) |

### The masked-line test on real JWST spectra

The task is to predict an existing line while excluding its flux from the fit. Use the JADES DR4 medium-grating three-pixel extraction. Hβ, Hα, [O III] 5007 and [N II] 6584 must each have S/N ≥ 5. A target needs finite signed flux and positive finite error. The oxygen target is the [O II] 3727 blend. The sulfur target is the sum of [S II] 6718 and 6732. Each target has its own mask. Both are divided by observed Hβ. The 219 galaxies come from one aperture and two bins. The 216 four-line objects above required both aperture extractions. [P-0118](../protocols/P-0118.md) · [P-0119](../protocols/P-0119.md)

1. The raw one-zone profile loses to the opposite-field median in all four cells for each tracer. Equal-cell gains are −0.22886 and −0.11151 Hβ units for oxygen and sulfur. [I-0120](../iterations/I-0120.md) · [I-0121](../iterations/I-0121.md)
2. A new protocol calibrates each profile on the other field in the same redshift bin. For each slope from 0 to 2 in 0.05 steps, the donor median residual sets the intercept. Donor absolute error chooses the slope. Predictions are bounded below at zero and observed signed labels are retained. The corrected gains over the median are +0.07724 and +0.12427. Three sulfur fits reach the upper slope limit. [I-0124](../iterations/I-0124.md) · [Coefficients](../results/jades-masked-line-calibration.json)
3. A one-ratio comparator using [O III]/Hβ gives essentially the donor median in seven of eight comparisons. The full empirical comparator instead takes the median target of 11 nearby donor spectra in the space of visible ratios scaled by donor interquartile ranges. The physical fit also uses the measurement errors. [I-0125](../iterations/I-0125.md) · [P-0122](../protocols/P-0122.md)

Positive gain below means neighbor MAE minus calibrated profile MAE is positive. Units are flux divided by Hβ flux. Brackets give descriptive paired 95% bootstrap intervals within the cell, with 20,000 resamples. Low covers 2.05 ≤ z < 3.5 and middle covers 3.5 ≤ z < 5.25. [I-0126](../iterations/I-0126.md) · [Full cell losses](../results/jades-spectrum-neighbors.json)

| Field and bin | Targets | Oxygen gain [interval] | Sulfur gain [interval] |
|---|---:|---:|---:|
| GOODS-N low | 67 | +0.01856 [−0.05423, +0.08915] | +0.01732 [−0.01940, +0.05524] |
| GOODS-N middle | 31 | −0.09875 [−0.22161, +0.02103] | +0.03621 [+0.00652, +0.07029] |
| GOODS-S low | 84 | −0.03377 [−0.09969, +0.03072] | +0.02346 [−0.00790, +0.05747] |
| GOODS-S middle | 37 | −0.04598 [−0.10129, +0.00931] | +0.15809 [+0.03572, +0.37286] |
| Equal-cell mean | 219 distinct targets | −0.03999, one cell won | +0.05877, four cells won |

The frozen criterion requires a gain ≥ 0.05 with at least three wins. Sulfur passes and oxygen fails. The largest sulfur contribution is in GOODS-S middle. For oxygen, both methods have very large mean absolute errors in GOODS-S low, 11.81 and 11.78. That cell remains in the score. All four oxygen intervals and two sulfur intervals include zero. The same two fields supply calibration and testing in opposite directions, and earlier aggregate failures informed the later questions. This result measures line prediction on a reused sample. Independent oxygen abundance and future composition are still unmeasured.

**External check.** CEERS programme 1345 was selected as a candidate. The official yield table and six aperture requests timed out. Two secondary metadata queries returned only prism entries for CEERS in their footprints. The medium-grating roster and the line, aperture and wavelength overlap remain unverified. A prospective transfer test needs a frozen donor pooling rule, deduplication, explicit grating and aperture compatibility and a separate abundance reference. [Acquisition and limitations](THIRD-FIELD-CLOSURE.md) · [Source reading levels](../sources/README.md#external-field-for-masked-line-validation)

## Isotope clocks and local history

Under fixed conditions, a closed population with decay rate $\lambda=\ln 2/T_{1/2}$ has surviving fraction $\exp(-\lambda\Delta\tau)$. A conditional isotope inventory with time-dependent production $Q$, removal $L$ per unit time and decay rate $\lambda$ obeys

$$
\frac{dN}{d\tau}=Q(\tau)-[\lambda(\tau)+L(\tau)]N.
$$

At the synthetic 4.5 Gyr half-life point a closed inventory has 0.5000 units. Nine specified open histories give 0.2033–1.4738. The clock readout therefore depends on which population is tracked. A single measured ratio cannot uniquely solve for elapsed time, the production ratio and a rate perturbation. [I-0011](../iterations/I-0011.md) · [I-0013](../iterations/I-0013.md)

### Uranium and thorium

For the **same closed comoving cohort**, U-238 and Th-232 half-lives of 4.469 and 14.0 Gyr give

$$
\Delta\log_{10}(U/Th)=-\log_{10}(2)\left(\frac{1}{4.469}-\frac{1}{14.0}\right)\Delta\tau_{\rm Gyr}.
$$

The reference calculation takes a flat matter-plus-Λ cosmology with H₀ = 70 km/s/Mpc and Ωₘ = 0.3. The final column is the full scenario span under the velocity and cosmology variations in the protocol. It has no probability interpretation. The percentage column is 100 times ten to the power of the displayed dex change, rounded. [P-0029](../protocols/P-0029.md) · [I-0031](../iterations/I-0031.md)

| z | Elapsed Gyr | Ratio change in dex | Later U/Th relative to emission | Scenario span in dex |
|---:|---:|---:|---:|---:|
| 0.01 | 0.139 | −0.00636 | 98.55% | 0.00183 |
| 0.10 | 1.301 | −0.05967 | 87.16% | 0.00661 |
| 0.21 | 2.537 | −0.11633 | 76.50% | 0.01220 |
| 0.54 | 5.318 | −0.24388 | 57.03% | 0.02695 |
| 1.50 | 9.266 | −0.42493 | 37.59% | 0.05365 |

At 8 Gyr the half-life uncertainty contributes about 0.040 Gyr in the reference calculation. A 0.09 dex measurement error contributes 1.96 Gyr and an illustrative 0.10 dex production uncertainty 2.18 Gyr. These are separate scales with different covariance assumptions. An ideal second U-235/U-238 ratio narrows the feasible envelope at several ages, but dilution, rapid loss and blending undermine practical measurement. Production uncertainty can leave even the ancient fraction of surviving thorium unrestricted. [I-0027](../iterations/I-0027.md) · [I-0032](../iterations/I-0032.md) · [I-0063](../iterations/I-0063.md) · [I-0088](../iterations/I-0088.md) · [I-0094](../iterations/I-0094.md)

### Why the Re-187 example gives about 284 days

The reference neutral half-life is 42.3 ± 1.3 Gyr and the fully stripped value is 32.9 ± 2.0 years. In a closed cohort with the same bare residence for every nucleus, replacing neutral residence by bare residence changes cumulative hazard by $(\lambda_b-\lambda_n)t_b$. Equating that extra hazard to one neutral Gyr gives

$$
t_b=\frac{10^9\ {\rm yr}}{T_n/T_b-1}\simeq 0.778\ {\rm yr}.
$$

Here both half-lives in the ratio use years. The endpoint corners give 0.709–0.851 years. The 284 days describe an equivalent **additional depletion**, with survival compared to a reference population. Varying the distribution of residence across nuclei changes mean survival even at the same mean exposure. The laboratory charge-state mechanism is established prior knowledge. The calculation supplies neither the abundance of bare nuclei in space nor a cosmic drift in decay laws. [Laboratory source and model](../protocols/P-0106.md) · [I-0106](../iterations/I-0106.md)

A separate check of wavelength calibration found that one or two doublets can be completely confounded by calibration curvature in the chosen model. DESI supplied 12 usable repeat pairs from 59 matches, below 20 required. A planning model at 1,700 ppm needs 124 independent pairs for 80% equivalence power. The larger census hit archive-capacity errors. The evidence cannot identify a changing fundamental constant. [I-0042](../iterations/I-0042.md) · [I-0052](../iterations/I-0052.md) · [I-0061](../iterations/I-0061.md) · [I-0067](../iterations/I-0067.md)

## Supernova time profiles

The DES width proxy follows $w\propto(1+z)^b$. The fit uses raw observer times, 251 spectroscopically confirmed Type Ia events across ten fields and z = 0.1053–0.8500. Each field is excluded from the training of its own wavelength correction. The 95% intervals below repeat calibration while leaving out fields. A common time stretch multiplies rise and fall equally and therefore cancels in $\log(w_{\rm fall}/w_{\rm rise})$. [I-0047](../iterations/I-0047.md) · [I-0107](../iterations/I-0107.md)

| Statistic | Events | Fitted slope | Field interval |
|---|---:|---:|---:|
| Overall width exponent | 251 | +1.224 | [+0.956, +1.491] |
| Rise exponent | 251 | +1.483 | [+1.086, +1.879] |
| Decline exponent | 251 | +0.964 | [+0.686, +1.243] |
| Paired decline minus rise | 251 | −0.518 | [−0.945, −0.091] |
| Same contrast, nearest rest band at 4500–5500 Å | 213 | −0.959 | [−1.660, −0.257] |
| Same contrast, observer-band fixed effects | 250 | −0.345 | [−1.212, +0.521] |

The paired fit uses full precision before rounding and preserves covariance. The width interval includes the standard exponent of one. The primary shape test passed, while the observer-band variant includes zero. Its 28 field–band cells reuse the same survey. Wavelength response, population evolution, selection and fitting remain possible explanations. [I-0108](../iterations/I-0108.md)

**What cadence alone could reproduce.** A first series recovered a median exponent difference of 0.9873 for a unit difference in 32 paired trials. A second series imposed common dilation on 325 event schedules using synthetic fluxes. The fitted shape slopes had median −0.0258 for fixed shape and −0.0177 for heterogeneous shape. The 5th–95th percentile ranges were [−0.1562, +0.1087] and [−0.2060, +0.0926]. Neither arm reached −0.518 in 16 repeats. These repeats share one schedule. The count cannot be read as a probability of a cosmological anomaly. A later deterministic control recovered slopes zero and +0.4 across six artificial fields. [I-0048](../iterations/I-0048.md) · [I-0118](../iterations/I-0118.md)

The separate late-time Co-56 exercise used visit times, errors, filters and field information. Under the assumed signal normalization the score norm dropped from 5.137 with fixed deposition to 0.00760 once gamma escape and local band evolution were free. A new measurement needs independently constrained energy deposition and color evolution, or sustained late-time bolometric coverage. [I-0078](../iterations/I-0078.md)

## Chemical analogues and Kepler

The phrase “like our environment” was operationalized in several ways. Each definition has its own sample and outcome. None of the analysed catalogues supplies a biological label.

| Sample | Meaning of similarity | What was scored |
|---|---|---|
| GALAH repeat visits | Within ±0.15 dex in [Fe/H] and ±0.10 dex each in [Mg/Fe], [Si/Fe], [Ca/Fe] and [Ni/Fe] around the Solar reference | Probability of meeting the chemical criterion on another night. [P-0092](../protocols/P-0092.md) |
| GALAH, APOGEE and Gaia | Cross-instrument agreement on the five-element box or a separately registered Fe/Ca reduction | Jaccard overlap of positive assignments, the size of the intersection divided by the union. [I-0075](../iterations/I-0075.md) · [I-0113](../iterations/I-0113.md) |
| Galactic shells | Weighted chemical-tag fractions at 250–500 and 750–1,250 pc in comparable temperature, gravity and latitude strata | Near-minus-far contrasts by survey with donor calibration outside the test octant. [P-0113](../protocols/P-0113.md) |
| Kepler and PAST II | Absolute [Fe/H] ≤ 0.15 dex, absolute [alpha/Fe] ≤ 0.08 dex and thick-to-thin disk probability ratio below 0.1 | Artificial transit recovery, then prevalence of selected pipeline candidates in a separately matched comparison. [P-0034](../protocols/P-0034.md) · [P-0082](../protocols/P-0082.md) |

**Repeatability.** Among 17,363 different-night dwarf pairs, 6,458 were positive on the last visit. Across five sky folds, mean squared probability error (Brier loss) dropped from 0.19878 for the hard first label to 0.16404 for the common probability model. The extra bins improved by 0.00047 against 0.002 required. Joint empirical residuals beat shuffled residuals but did worse than the common Gaussian model in both seeds. The prediction concerns a repeated measurement with shared instrument and calibration. [I-0097](../iterations/I-0097.md) · [I-0111](../iterations/I-0111.md)

**Transfer.** Calibration raised GALAH–APOGEE dwarf Jaccard from 0.53227 to 0.59810, just below the required 0.60. All 18,818 requested Gaia IDs were returned in 76 batches. Joint five-coordinate quality left zero of 7,788 dwarfs and only 32 of 11,030 giants. Reducing the label to Fe/Ca restored 775 dwarfs and 3,488 giants. In dwarfs, GALAH–APOGEE agreement was 0.7665. The two comparisons involving Gaia were 0.4619 and 0.4584, with three-way Jaccard 0.3944. [I-0112](../iterations/I-0112.md) · [I-0113](../iterations/I-0113.md)

**Spatial inference.** Same-star comparisons had sufficient overlap in just two of eight octants. A broader design used paired stars for calibration and survey-specific targets for the comparison. Seven octants qualified, with 39,859 near and 26,837 far GALAH rows and 20,752 near and 3,125 far APOGEE rows. The near-minus-far contrasts were +3.728 and +9.935 percentage points after alignment. Their 6.207 point difference exceeded the 3 point ceiling. The paired octant bootstrap gave a descriptive 3.783–8.440 point interval for the discrepancy. Shared Gaia distances, targeting and remaining selection effects limit any Galactic map. [I-0105](../iterations/I-0105.md) · [I-0123](../iterations/I-0123.md) · [Full counts](../results/overlap-calibrated-chemical-regions.json)

### How to read 36 versus 24

The unit is a matched **star** with at least one vetted DR25 pipeline candidate scoring at least 0.90 in the window of 5–30 days and 2–4 Earth radii. Each group contains 4,115 stars. One pair is positive on both sides. The matched counts reconstruct the reported difference. [I-0086](../iterations/I-0086.md)

| Proxy star | Control positive | Control negative | Total |
|---|---:|---:|---:|
| Positive | 1 | 35 | 36 |
| Negative | 23 | 4,056 | 4,079 |
| Total | 24 | 4,091 | 4,115 |

The rates are 0.875% and 0.583%. The difference of +0.292 percentage points has paired bootstrap 95% interval [−0.073, +0.656] and misses the 0.5 point threshold. The outcome counts candidates in a selected window. Intrinsic occurrence would also require reliable detection completeness, geometry and false-positive treatment. Only seven injections on these stars met the same period and approximate radius cuts, three in the proxy group and four in controls. All seven recovered, with no stratum reaching ten per group. The separate Earth-irradiation visibility work involved hypothetical planets. These data cannot estimate the prevalence of habitable planets or life. [I-0040](../iterations/I-0040.md) · [I-0055](../iterations/I-0055.md) · [I-0070](../iterations/I-0070.md) · [I-0091](../iterations/I-0091.md)

## Observer position and causal reach

A center can be specified in a radial model with an origin selected by its matter distribution or expansion history. A homogeneous FLRW model gives no preferred spatial center. The observer sits at the vertex of the received light cone in either case. Distances of 0.1 and 0.5 in units of $c/H_0$ were **inputs** for sensitivity tests.

The earlier synthetic benchmark predates this session. The local estimator accepted 76 of 400 strong radial examples. The pooled method accepted all 400 and also accepted all 400 paired shared-formation controls. The construction gave identical observables to the two explanations. Independent information is necessary to distinguish them. [Original benchmark](B4F-CENTER-BENCHMARK.md) · [Negative controls](NEGATIVE-RESULTS.md)

The session implemented central, axial and nonradial light cones for two specific inhomogeneous dust models with a cosmological constant. Homogeneous-limit checks agreed with independent distance calculations. At scale factor 0.01 the nonconstant bang-time case reached 99.8143% absolute density contrast and the simultaneous-bang curvature case 0.08823%. The dust calculation has limited early-time physics. Later tests concentrated on the curvature example. [I-0017](../iterations/I-0017.md) · [I-0021](../iterations/I-0021.md) · [I-0028](../iterations/I-0028.md) · [I-0036](../iterations/I-0036.md)

| Channel | Data actually used | Decision |
|---|---|---|
| Pantheon+ | The directional outcome screen uses 1,431 rows for 1,353 distinct supernovae with covariance. Later design tests use metadata and covariance. | The three-term screen gives p = 0.550. At 1% test size, fixed-profile power is only 1.79–2.48% across six directions for the 0.5 offset. [I-0014](../iterations/I-0014.md) · [I-0025](../iterations/I-0025.md) |
| Drift, chronometers and BAO | Modeled drift, chronometer redshifts and errors, and survey covariance | Formation gradients can absorb the joint signal. Joint BAO and supernova distance sensitivity reaches 1.72 noise units under the stated shared-density design. [I-0041](../iterations/I-0041.md) · [I-0044](../iterations/I-0044.md) · [I-0056](../iterations/I-0056.md) |
| Cluster measurements | Ten published velocity estimates | A fixed template is disfavored in the sample. With 300 km/s dispersion and a free zero point, Δχ² falls below 9. [I-0064](../iterations/I-0064.md) |
| ACT-like microwave comparison | 1,586 eligible clusters before axis coverage and assumed 30 µK independent noise. Temperatures were excluded. | For the reciprocal displacement test, fixed-depth cluster residuals are 0.770–1.173 noise units. Hemisphere pairs retain 0.00320–0.01135. Zero of six axes reach 3. [I-0092](../iterations/I-0092.md) |
| Astrometry | Synthetic angular drift with a quasar sky selection | Full rank leaves at most 0.0345 noise units after the stated uncertainty model. [I-0081](../iterations/I-0081.md) · [I-0087](../iterations/I-0087.md) |
| Spectral distortions | Modeled scattering and an external limit | The reference extension to z = 7 yields y around 8 × 10⁻⁷, about 5.3% of the FIRAS comparison limit. [I-0095](../iterations/I-0095.md) · [I-0099](../iterations/I-0099.md) |
| Fast radio bursts | 63 host redshifts and assumed scatter. Measured dispersion values were excluded. | A permitted electron history differing by 0.05–8.29% mimics the specified derivative. The remaining norm is 0.0126 after nuisance projection. [I-0103](../iterations/I-0103.md) |

No observer displacement can be estimated from these sensitivity failures. A numerical solver can reproduce its inputs accurately while realistic uncertainty and nuisance terms make the fitted parameter unidentifiable.

### Which distant present could we ever observe?

For the causal example, “now” means the comoving slice $a=1$. This calculation uses H₀ = 67.4 km/s/Mpc and Ωₘ = 0.315, which explains the different lookback at z = 1.5 compared with the isotope table. In the constant-Λ example the finite future conformal time permits the arrival of light emitted at that slice only for comoving sources now seen below z ≈ 1.86887. A prompt round trip has the stricter bound z < 0.69065. At z = 1.5 the emission at that slice arrives about 36.375 Gyr into the observer's future. At z = 2 it never arrives in this model. A second expansion history with the same past and a dust-like future removes the finite limit. This illustrates why an observable horizon does not establish a physical edge. [P-0051](../protocols/P-0051.md) · [I-0053](../iterations/I-0053.md)

## Review, reproducibility and remaining decisions

The six-hour window describes elapsed research time. The 117 entries include support checks, repairs, synthetic controls and repeated use of earlier samples. Three concurrent worker roles were used alongside the integration lead, with successive assignments for the planned six functions and follow-up review. The evidence below describes internal checks. The findings still require independent scientific review and external replication. [Original plan](SIX-HOUR-RESEARCH-FLOW.md) · [Session record](SESSION-2026-12-28.md) · [Draft PR 8](https://github.com/clickbytes/ASAP/pull/8)

| Review area | Check and disposition |
|---|---|
| Time and geometry | Independent integrations reproduced the reach thresholds. Review checked both the reciprocal geometry projection and shared-pair covariance. The first off-center interpolation gate failed and the new mesh was tested on fresh knots. [I-0053](../iterations/I-0053.md) · [I-0074](../iterations/I-0074.md) · [I-0083](../iterations/I-0083.md) · [I-0092](../iterations/I-0092.md) |
| Forecast scoring | Review identified a coefficient unpacking defect before evaluation and verified the decomposition. A later check confirmed equal weighting, matched labels and the loss of stratification to the global mixture. [I-0049](../iterations/I-0049.md) · [I-0117](../iterations/I-0117.md) |
| DES | Normalizing filter names restored valid bands. A reviewer identified a missing deterministic slope assertion. A separate control fit 72 synthetic events per arm in six fields using the frozen measurement pipeline. [I-0047](../iterations/I-0047.md) · [Control and outcome](../iterations/I-0118.md) |
| Spectroscopy | Review verified that target lines were excluded and calibrations used only the opposite field. The calibrated and neighbor scores reproduced their saved scientific outputs after excluding time fields. The sulfur coefficient ceiling and repeated two-field use limit inference. [I-0124](../iterations/I-0124.md) · [I-0126](../iterations/I-0126.md) |
| Catalogue matching | The Butterfly aggregate replayed byte-for-byte. The subsequent audit reproduced each nested match count and checked tree keys. The Gaia format repair recovered the requested IDs but the joint quality gate remained empty for dwarfs. [I-0122](../iterations/I-0122.md) · [I-0127](../iterations/I-0127.md) · [I-0112](../iterations/I-0112.md) |

### Reproduction route

1. Start at the [register](SESSION-REGISTER.md). Select a record, read its objective and exclusions, and consult the linked design, including dated amendments. The [archive](SESSION-ARCHIVE.md) identifies the first protocol version and later diffs. The published branch includes later repairs, so use the implementation revision recorded in each iteration for historical replay.
2. Follow the input references and source links. External native archives are local to the original run. Retrieve matching versions separately and compare the stored digests, including prior model outputs where required. The [replay guide](SESSION-REPLAY.md) records tracked byte-format requirements for P-0120–P-0123. A working-tree newline conversion can change a digest.
3. Run the synthetic checks declared by the selected script. The session used Python, NumPy, SciPy, Astropy, h5py and Node.js as required by individual analyses. The h5py dependency was also installed in the user environment during setup. The documented Butterfly replay used the isolated session dependencies. Check the original notes for thread settings, command flags, failures, retries, elapsed time and seed handling.
4. Use the recorded scoring command only with the corresponding inputs. Keep fresh results separate from the archived files. Compare denominators, gates, units, observed versus synthetic labels and numerical values. Treat runtimes as metadata. If a data product cannot be obtained, preserve the unresolved comparison.
5. Run `node tools/check.mjs` for repository controls, stored model examples, figures and local links. Its 156 research assertions cover the existing model checks. Reproducing individual Python studies requires their own inputs and procedures. The [execution log](SESSION-2026-12-28.md) records the historical counts and timings at publication.

### Which result would change each decision?

| Priority question | Evidence required to change the decision |
|---|---|
| Can the line calibration generalize? | Freeze both JADES predictors and evaluate compatible, independent field data. Preserve every failed support cell and report paired uncertainty. Assess chemical accuracy against an independent abundance reference. [Third-field plan](THIRD-FIELD-CLOSURE.md) |
| Does a spectral update improve a later population forecast? | Test the fixed mixture on unseen phases with correlated errors, missing lines and a separately specified observation generator. Check availability, calibration and loss against direct and always-update baselines. |
| Can we estimate randomness of individual histories? | Verify particle ordering and counterpart purity independently. Score abundance divergence only after sufficient close-state matches exist in a new protocol. |
| Can an isotope residual be assigned to new physics? | Fix the dimensionless observable, independently constrain production, local state and preparation history, and test the preregistered response against a constant-physics baseline. |
| Does the supernova shape trend persist? | Use a separate survey and a frozen rest-frame window with explicit filter, cadence and population controls. |
| Can an analogue map support a planet claim? | Establish cross-instrument chemistry and common sky support, then quantify matched recovery and false-positive rates for the actual planet window. |
| Can a displacement be identified? | An independently predicted shape must survive realistic calibration, plasma and velocity uncertainties with useful power against alternatives, including no preferred center. |

These are open research decisions. The [original hypothesis definitions](../HYPOTHESIS.md), [negative results](NEGATIVE-RESULTS.md), [model parameter roles](MATTER-EVOLUTION-PARAMETERS.md) and [observation protocol](OBSERVATION-PROTOCOL.md) remain the basis for future tests.
