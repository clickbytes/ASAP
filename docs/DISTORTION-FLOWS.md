# Six research flows for ASAP

**Follow-up · [First completed diagnostics for all six flows](../iterations/I-0128.md).** The design below preserves the starting evidence and proposed tests.

**Proposed design · 2026-12-28 · evidence through [I-0127](../iterations/I-0127.md).** These diagrams organize future work. The [completed session](SESSION-2026-12-28.md), protocols, thresholds and hypothesis statuses stay as recorded. No new prediction has been registered or scored here. [P0 and B0](REDSHIFT-MATTER-EVOLUTION.md) remain the primary observational programme.

**What changes when the observation, the source history or the location changes, and which of those changes can we distinguish?** Start with a difference relative to a named reference. Use [information distortion](INFORMATION-DISTORTION.md) for a systematic effect of observation, selection or reconstruction. Use the actual physical quantity for time dilation, enrichment or gravitational shifts. An unexplained residual can have several causes.

| Flow | First comparison | Decision product |
|---|---|---|
| [01 · Time and clocks](#01-time-and-clocks) | Common stretch versus a change in light-curve shape | Clock-specific residual or ambiguity range |
| [02 · Spatial patterns](#02-spatial-patterns) | Isotropic, angular, local and radial models through the same sky mask | Predictive map and sensitivity by direction |
| [03 · Chemical populations](#03-chemical-populations) | Matched galaxies in groups and in isolation | Abundance contrast, conditional forecast or stellar similarity score |
| [04 · Gravity and propagation](#04-gravity-and-propagation) | Endpoint shift, elapsed source time and intervening mass | Separate corrections and their covariance |
| [05 · Structure across scales](#05-structure-across-scales) | Local environment alone versus additional spatial scales | Reproducible range of useful scales |
| [06 · Information and measurement](#06-information-and-measurement) | Same exposures under different reductions, then unseen fields | Transfer error and usable domain for each tracer |

## Joint decision process

```mermaid
flowchart TD
  A["Define target, units and<br/>reference"]
  B["Trace data and reserve<br/>independent tests"]
  C["Simulate nulls and known<br/>signals"]
  D{"Can the design<br/>distinguish them?"}:::choice
  E["Improve data or report the<br/>sensitivity limit"]:::limit
  F["Freeze tests, controls and<br/>search budget"]
  I["Information and measurement"]
  T["Time and clocks"]
  S["Spatial patterns"]
  H["Chemistry and selection"]
  G["Gravity and propagation"]
  M["Structure across scales"]
  J["Compare residuals with shared<br/>errors"]
  K{"Does a shared model<br/>predict new data?"}:::choice
  L["Keep separate findings and<br/>limits"]:::limit
  N["Test a new observable<br/>independently"]:::outcome
  A --> B
  B --> C
  C --> D
  D -->|No| E
  D -->|Yes| F
  F --> I
  F --> T
  F --> S
  I --> H
  T --> G
  S --> M
  I --> J
  T --> J
  S --> J
  H --> J
  G --> J
  M --> J
  J --> K
  K -->|No| L
  K -->|Yes| N
  classDef choice fill:#fff1cb,stroke:#9b6609,color:#422c06
  classDef limit fill:#f9e9e9,stroke:#a74e51,color:#572128
  classDef outcome fill:#def5ec,stroke:#218066,color:#0a4335
```

Arrows between flows carry data or checks. Each branch can report a result independently. At a join, evaluate each incoming test on its own terms. Blue boxes describe work, yellow diamonds ask a question, pink boxes record limits or trigger review, and green boxes identify the next admissible output.

### Order of work

1. **Start 06 and 03 together.** Build a source, exposure and aperture ledger before opening new target fluxes. In parallel check whether group membership and survey completeness support the B0 comparison. Either task can advance while a different archive is inaccessible.
2. **Develop 01 and 04 in parallel.** Use clock sensitivity to set the required precision of the gravity calculation. Return the resulting uncertainty to the clock fit. Reuse one set of sources only with its covariance.
3. **Run 02 and 05 on controlled residuals.** Develop their null skies immediately. Wait for the measurement and population controls before interpreting real structure. Keep direction and scale searches inside the same simulation of the search procedure.
4. **Attempt a joint explanation only when it predicts something new.** Freeze which populations, signs, amplitudes, sky regions and redshift ranges should agree. Compare joint predictions with separate ordinary models on unused blocks. Require a second probe with distinct dominant errors for physical interpretation.

### Rules for every decision

- **Define the comparison.** Specify the reference population, observable, units, sign, nuisance parameters, domain and one falsifier. Link the [observation protocol](OBSERVATION-PROTOCOL.md) and [parameter catalogue](MATTER-EVOLUTION-PARAMETERS.md). Separate epoch of emission, elapsed proper time, preparation age and local history.
- **Test the design.** Use development data and labelled simulations. Inject no effect, known effects and plausible confounders through selection and fitting. Estimate false positives, recovery, interval coverage and the minimum detectable effect. Reserve complete objects, fields, surveys or simulation volumes according to shared ancestry.
- **Freeze before evaluation.** Register the primary outcome, effect of interest, power and error targets, exclusions, split, baselines, search space, multiplicity correction and stopping rule. Commit each new prediction separately before results. Pin code and inputs before scoring. Never choose a calibration from its performance on the reserved sample.
- **Score once.** Preserve paired errors and shared covariance. Repeat the entire discovery search on null simulations, including any selection of axes, bins, features, tracers or scales. Compare the selected statistic with that search distribution. Report effect size, uncertainty, sample losses and sensitivity alongside the decision.
- **Distinguish outcomes.** Missing support or poor recovery means unresolved. A sensitive null bounds the tested effect over the covered domain. A dependence on the reduction or population limits interpretation to that setting. A surviving effect earns an independent replication test. If the replication fails, retain both records and design a fresh test on unused data.

## 01 Time and clocks

**Question.** Does a clock measure the intended interval after we account for how it was prepared, observed and transported? The transient and nuclear branches have separate starting events and separate controls.

```mermaid
flowchart TD
  A["Choose the event and time<br/>interval"]
  B["Separate emission epoch and<br/>proper time"]
  C["Fit supernova rise and decline"]
  D["Model isotope production and<br/>charge"]
  E["Inject known stretch and<br/>filter changes"]
  F["Recover ages of controlled<br/>cohorts"]
  G{"Is the chosen clock<br/>identifiable?"}:::choice
  H["Bound ambiguity and seek an<br/>extra clock"]:::limit
  I["Test the frozen residual on<br/>new sources"]
  J{"Does the residual<br/>replicate?"}:::choice
  K["Report the dependence or<br/>sensitivity limit"]:::limit
  L["Publish a clock-specific<br/>residual"]:::outcome
  A --> B
  B --> C
  B --> D
  C --> E
  D --> F
  E --> G
  F --> G
  G -->|No| H
  G -->|Yes| I
  I --> J
  J -->|No| K
  J -->|Yes| L
  classDef choice fill:#fff1cb,stroke:#9b6609,color:#422c06
  classDef limit fill:#f9e9e9,stroke:#a74e51,color:#572128
  classDef outcome fill:#def5ec,stroke:#218066,color:#0a4335
```

**Starting evidence.** The observer-frame width exponent in DES was 1.224 with a 95% interval [0.956, 1.491] ([I-0047](../iterations/I-0047.md)). In the same 251 events the paired decline-minus-rise slope was −0.518 [−0.945, −0.091] ([I-0107](../iterations/I-0107.md)). With observer-band controls it was −0.345 [−1.212, +0.521] in 250 events ([I-0108](../iterations/I-0108.md)). Zero of 16 synthetic trials reached the original point estimate on a shared schedule ([I-0118](../iterations/I-0118.md)). That leaves other selection and population effects open.

1. **Transient test.** Reserve a different survey. Specify a common rest wavelength window, event cuts and cadence model. Fit the slope of log width against log(1+z) and separately that of log(fall/rise). A shared stretch cancels in the ratio. Inject pure stretch, altered shape, filter changes and missing visits. Recover both slopes jointly, omitting whole fields for uncertainty.
2. **Material clock test.** Use known-age cohorts and dimensionless parent/reference ratios. Model production, mixing, loss, resets, charge and excitation along source proper time. Vary preparation age at fixed epoch and compare matched histories across epochs. Keep decay energy, width and surviving population separate. In a closed Re-187 model, 0.778 years fully stripped in place of neutral residence mimicked one extra neutral Gyr of depletion ([I-0106](../iterations/I-0106.md)). The calculation assumes that history.
3. **Decision.** If distinct histories fit the same ratio, report the allowed ages and identify a second independently calibrated clock that separates them. If a slope survives across surveys, send its signed residual, wavelength dependence and covariance to 04 and 02. An interpretation in terms of changing nuclear physics would require a distinct matched-state test under [H0–H3](../HYPOTHESIS.md).

## 02 Spatial patterns

**Question.** Can a pattern learned in one part of the sky predict observations elsewhere? A centre is one possible parameter in a particular radial model. An angular axis alone gives no distance.

```mermaid
flowchart TD
  A["Build sky, redshift and survey<br/>masks"]
  B["Match populations within<br/>shells"]
  C["Inject isotropic and<br/>structured skies"]
  D{"Can the footprint<br/>recover each pattern?"}:::choice
  E["Map blind regions and report<br/>limits"]:::limit
  F["Compare local, angular and<br/>radial models"]
  G["Freeze the winning shape and<br/>search penalty"]
  H["Predict separate sky blocks<br/>and shells"]
  I{"Does the pattern repeat<br/>after controls?"}:::choice
  J["Report survey dependence or a<br/>null"]:::limit
  K{"Do independent<br/>distances identify a<br/>radial origin?"}:::choice
  L["Report the supported spatial<br/>pattern"]:::outcome
  M["Constrain the model origin and<br/>uncertainty"]:::outcome
  A --> B
  B --> C
  C --> D
  D -->|No| E
  D -->|Yes| F
  F --> G
  G --> H
  H --> I
  I -->|No| J
  I -->|Yes| K
  K -->|No| L
  K -->|Yes| M
  classDef choice fill:#fff1cb,stroke:#9b6609,color:#422c06
  classDef limit fill:#f9e9e9,stroke:#a74e51,color:#572128
  classDef outcome fill:#def5ec,stroke:#218066,color:#0a4335
```

**Starting evidence.** Along an axis learned at lower redshift, the higher-redshift SDSS coefficient was +0.00122 dex with a sky-clustered 95% interval [−0.00159, +0.00402] ([I-0009](../iterations/I-0009.md)). A separate Pantheon+ directional screen gave p = 0.550 ([I-0014](../iterations/I-0014.md)). In an ACT-like design zero of six axes separated two stipulated offsets at the required sensitivity. That test used metadata and assumed noise ([I-0092](../iterations/I-0092.md)).

1. **Map what is visible.** Define disjoint sky blocks and redshift shells. Match mass, formation proxies, aperture, depth and completeness. Apply the same footprint and velocity model to every simulated sky. Rotate injected patterns relative to the mask and repeat with survey-specific offsets and local formation histories.
2. **Compare alternatives.** Fit a homogeneous reference, dipole, quadrupole, one or several local regions and an explicit displaced radial profile. Fit the axis and profile only on development blocks. Score held-out signed abundance residuals in dex and distance-modulus residuals in magnitudes with separate observation models. Compare predictive likelihoods with shared covariance. Repeat after excluding each survey.
3. **Escalate conditionally.** Require the radial model to beat local and nonradial alternatives, predict an independent distance or velocity observable on its own light cone and separate observer offset from profile radius, amplitude and motion. Test recovery of the position and interval coverage in mocks. If identifiable, report a model-specific displacement in Mpc and its uncertainty. Otherwise release the supported angular or local pattern and any sensitivity limits. A finite structure, a horizon and a universal centre are distinct claims. See the [power study](../iterations/I-0025.md) and [geometry controls](B4F-CENTER-BENCHMARK.md).

## 03 Chemical populations

**Question.** Which chemical differences persist for comparable populations, and what can they tell us about subsequent evolution or similarity to the local Galactic environment?

```mermaid
flowchart TD
  A["Define the population and<br/>chemical target"]
  B["Calibrate line fluxes and<br/>abundance labels"]
  C{"Comparable samples and<br/>usable labels?"}:::choice
  D["Report exclusions and missing<br/>measurements"]:::limit
  E["Match mass, formation and<br/>aperture"]
  F["Compare groups and isolated<br/>galaxies"]
  G["Track descendants in<br/>simulations"]
  H["Test stellar tags across<br/>instruments"]
  I["Estimate abundance contrast<br/>and uncertainty"]
  J["Score availability, forecast<br/>and coverage"]
  K["Check repeatability and survey<br/>selection"]
  L{"Does this result<br/>transfer to another<br/>sample?"}:::choice
  M["Restrict the claim to its<br/>measured domain"]:::limit
  N["Release the validated<br/>comparison or forecast"]:::outcome
  A --> B
  B --> C
  C -->|No| D
  C -->|Yes| E
  E --> F
  E --> G
  A --> H
  F --> I
  G --> J
  H --> K
  I --> L
  J --> L
  K --> L
  L -->|No| M
  L -->|Yes| N
  classDef choice fill:#fff1cb,stroke:#9b6609,color:#422c06
  classDef limit fill:#f9e9e9,stroke:#a74e51,color:#572128
  classDef outcome fill:#def5ec,stroke:#218066,color:#0a4335
```

### Galaxy comparison at emission

Use the [SDSS selection study](../iterations/I-0009.md) to design a group-minus-isolated comparison of the same gas oxygen proxy, 12 + log₁₀(O/H). Obtain group labels with membership uncertainty and an explicit completeness model. Match redshift, stellar mass, D4000, emission class and physical aperture. Report raw, common-support and reweighted contrasts in dex with group and sky-block uncertainty. Check sensitivity to the abundance calibration from 06.

Compare a redshift-only predictor, a matched population baseline and the same baseline with environment added. Require incremental performance on disjoint groups and an independent survey before extending the inference. If group membership and the sky mask cannot be separated, record exactly which cells are missing. Feed controlled residuals into 02 and 05.

### Conditional descendants at the present epoch

Use a specified cosmology to map emission to a model interval. Predict the probability of a traceable descendant and of a usable abundance measurement, then the abundance distribution conditional on those events. Include mergers, inflow, enrichment and loss. A descendant distribution at model z = 0 answers the question about “today” conditionally. Direct observations constrain the emission epoch.

- **Simulation evidence.** On 434 complete Astrid lineages the exact midpoint oxygen update reduced mean absolute error from 0.10942 to 0.09352 dex versus a direct forecast ([I-0089](../iterations/I-0089.md)). On held TNG phases the fixed 40% spectral density mixture gained 0.02354 nats per observed label on average over direct prediction, with a gain in two of three volumes and wider intervals ([I-0119](../iterations/I-0119.md)).
- **Next comparison.** Verify native particle offsets and false matches while final oxygen labels remain closed. The frozen overlap cut removed every eligible Butterfly pair ([I-0127](../iterations/I-0127.md)). Where lineage is supported, compare direct, midpoint and fixed-mixture forecasts by volume using availability, log score, error in dex, 80% interval coverage and width. A real intermediate measurement requires a separate observation model and abundance validation.

### A local chemical fingerprint

Freeze a reference neighbourhood, element list and error covariance. Predict a second spectrum's tag probability and score it by Brier loss ([I-0097](../iterations/I-0097.md)). Withhold whole stars and Galactic regions. Match temperature, surface gravity, distance selection and measurement quality across surveys. The five-element near-minus-far contrasts differed by 6.207 percentage points between surveys, above the 3-point ceiling ([I-0123](../iterations/I-0123.md)).

Report similarity only within validated coverage. Test planet occurrence separately using matched targets and injection recovery. The Kepler candidate-yield difference was +0.292 percentage points [−0.073, +0.656] and only seven relevant recovery injections remained ([I-0086](../iterations/I-0086.md), [I-0091](../iterations/I-0091.md)). Detection completeness remains unresolved. Extending chemical similarity to a claim about life would require independent biological evidence and abiotic alternatives.

## 04 Gravity and propagation

**Question.** How much of a clock or sky residual could arise from the source environment, observer motion or the path of light?

```mermaid
flowchart TD
  A["Specify source, observer and<br/>intervening mass"]
  B["Model velocities and endpoint<br/>potentials"]
  C["Integrate proper time along<br/>source histories"]
  D["Predict lensing along each<br/>light path"]
  E["Propagate redshift errors into<br/>epoch"]
  F["Compare matched clocks at<br/>fixed epoch"]
  G["Test foreground order and<br/>random lenses"]
  H{"Is the predicted effect<br/>measurable?"}:::choice
  I["Publish the minimum detectable<br/>effect"]:::limit
  J["Test against independent mass<br/>estimates"]
  K{"Does standard gravity<br/>explain the data?"}:::choice
  L["Propagate the correction and<br/>its uncertainty"]:::outcome
  M["Audit alternatives and seek<br/>replication"]:::limit
  A --> B
  A --> C
  A --> D
  B --> E
  C --> F
  D --> G
  E --> H
  F --> H
  G --> H
  H -->|No| I
  H -->|Yes| J
  J --> K
  K -->|Yes| L
  K -->|No| M
  classDef choice fill:#fff1cb,stroke:#9b6609,color:#422c06
  classDef limit fill:#f9e9e9,stroke:#a74e51,color:#572128
  classDef outcome fill:#def5ec,stroke:#218066,color:#0a4335
```

**Starting evidence.** The largest absolute epoch-assignment term in the weak-field scenarios was 0.002161 dex. The largest accumulated proper-time term was 0.0000237 dex. These maxima belong to different configurations of the [controlled calculation](../iterations/I-0090.md). Neither is a measured universal correction.

| Channel | Controlled calculation | Failure test and output |
|---|---|---|
| Source and observer | Inject known velocities and endpoint potentials. Infer emission redshift and propagate its uncertainty to epoch and the chosen abundance proxy. | Swap velocity and potential contributions at fixed net redshift. Report degeneracy in fractional redshift and the induced epoch interval in Gyr. |
| Source history | Integrate clock rate along histories with different exposure durations but matched endpoints. Hold production and preparation fixed. | Compare recovered proper-time differences and log abundance ratios with the injected truth. Return the range compatible with the same endpoints to 01. |
| Intervening mass | Use foreground mass estimates independent of the measured background shapes. Predict tangential shear by angular separation and source redshift. | Use random lens positions, cross shear, rotated shapes and reversed lens–source order. Report dimensionless shear and covariance by bin to 02 and 05. |

**Decision.** First recover the injected signals under realistic velocity, mass, redshift and calibration errors. If the expected effect falls below sensitivity, state the necessary precision. Otherwise test on withheld foreground systems. Propagate supported corrections with their errors. For a persistent discrepancy, compare ordinary alternatives before a new gravity interpretation. Formation delays and electron histories are examples of competing explanations in [clock drift](../iterations/I-0041.md) and [radio dispersion](../iterations/I-0103.md). A separate [synthetic astrometry experiment](../iterations/I-0081.md) illustrates a different observable.

## 05 Structure across scales

**Question.** Does structure measured on multiple scales improve prediction beyond local environment, and can it distinguish formation history from geometry?

```mermaid
flowchart TD
  A["Choose tracers, distances and<br/>scale range"]
  B["Simulate survey windows and<br/>clustering"]
  C["Measure tracer counts across<br/>scales"]
  D["Add independent mass profiles<br/>if available"]
  E["Estimate covariance across<br/>nested regions"]
  F{"Are scales resolved and<br/>effects recoverable?"}:::choice
  G["Mark unresolved scales and<br/>blind modes"]:::limit
  H["Compare environment alone with<br/>added structure"]
  I["Test separate sky patches and<br/>tracers"]
  J{"Does held-out gain<br/>survive the scale<br/>search?"}:::choice
  K["Bound added value in the<br/>tested range"]:::limit
  L["Publish a reproducible scale<br/>range"]:::outcome
  A --> B
  B --> C
  B --> D
  C --> E
  D --> E
  E --> F
  F -->|No| G
  F -->|Yes| H
  H --> I
  I --> J
  J -->|No| K
  J -->|Yes| L
  classDef choice fill:#fff1cb,stroke:#9b6609,color:#422c06
  classDef limit fill:#f9e9e9,stroke:#a74e51,color:#572128
  classDef outcome fill:#def5ec,stroke:#218066,color:#0a4335
```

**Starting evidence.** The [historical scan](../iterations/I-0006.md) is exploratory. The guarded derivative test recovered 76/400 reference mocks ([I-0007](../iterations/I-0007.md)). A restricted pooled test accepted 400/400 radial mocks and 400/400 observationally identical shared-formation mocks ([I-0008](../iterations/I-0008.md)). A second field with the same confounder supplies no discrimination.

1. **Define the scales.** Specify the tracer, distance convention, radii in comoving Mpc, boundary rule and minimum independent volumes. Estimate the tracer count slope D₂ from pair counts within radius r. Estimate D_M from enclosed mass only where an independent mass profile exists. Distinguish both from the number of spatial dimensions n and the number of variables k. Follow the [multiscale definitions](FRACTAL-FIELD.md).
2. **Measure sensitivity.** Generate homogeneous, clustered, nonradial, radial and shared-formation skies on the selected light cone. Include redshift-space distortions, finite volume, sparse sampling and the true mask. Quantify covariance between nested radii and overlapping patches. Remove unresolved scales by frozen design rules.
3. **Test added value.** Predict held-out oxygen using the 03 environment baseline with and without the selected scale descriptors. Score paired error reduction in dex across independent sky blocks and tracers. Repeat the entire radius search in null skies. Require uncertainty and generalization across patches before identifying a useful range.
4. **Interpret the gain.** A stable gain can improve population forecasting even if geometry is unresolved. Return the selected scales and correlations to 02 for a new independent test. A geometry claim additionally needs a physical probe that responds differently to matched formation and geometry. Preserve all [B4-F gates](B4F-CENTER-BENCHMARK.md).

## 06 Information and measurement

**Question.** At which step does an observation acquire a bias or lose the ability to distinguish physically different inputs?

```mermaid
flowchart TD
  A["Select a reference and a<br/>target quantity"]
  B["Repeat reductions on the same<br/>exposures"]
  C["Inject a known signal through<br/>the pipeline"]
  D["Vary aperture, noise and<br/>selection separately"]
  E["Measure bias, scatter and<br/>missing data"]
  F{"Is the target<br/>recoverable on common<br/>support?"}:::choice
  G["Document information loss and<br/>coverage gaps"]:::limit
  H["Train corrections on donor<br/>fields only"]
  I["Mask a measured line in a new<br/>field"]
  J["Compare physical and empirical<br/>predictions"]
  K{"Does the correction<br/>transfer for this<br/>tracer?"}:::choice
  L["Keep the baseline and map<br/>failures"]:::limit
  M["Pass calibrated errors to<br/>other branches"]:::outcome
  A --> B
  A --> C
  B --> D
  C --> D
  D --> E
  E --> F
  F -->|No| G
  F -->|Yes| H
  H --> I
  I --> J
  J --> K
  K -->|No| L
  K -->|Yes| M
  classDef choice fill:#fff1cb,stroke:#9b6609,color:#422c06
  classDef limit fill:#f9e9e9,stroke:#a74e51,color:#572128
  classDef outcome fill:#def5ec,stroke:#218066,color:#0a4335
```

**Starting evidence.** Zero of 1,826 JADES galaxies met the full paired nine-line precision requirement ([I-0100](../iterations/I-0100.md)). In a different task on 219 spectra, the calibrated physical profile beat empirical neighbours by 0.05877 Hβ units for masked sulfur. For oxygen, neighbours beat the physical profile by 0.03999 Hβ units. All four oxygen cell intervals and two sulfur cell intervals included zero. These were reused two-field comparisons ([I-0124](../iterations/I-0124.md), [I-0126](../iterations/I-0126.md)).

1. **Locate the loss.** Pair reductions by source and exposure. Vary aperture, spectral resolution, noise, selection and aggregation order one at a time, then test interactions. Measure signed paired bias, dispersion, exclusions and interval coverage. Use known injections to measure absolute recovery. Two reductions of one exposure measure disagreement.
2. **Verify external support.** Follow the [third-field plan](THIRD-FIELD-CLOSURE.md). Enumerate CEERS source IDs, apertures, gratings, wavelength coverage and duplicate extractions before viewing target fluxes. Earlier metadata requests timed out. Treat external coverage as unknown. If modes are incompatible, publish the missing combinations and select a compatible field under new rules.
3. **Test transfer.** Freeze JADES-only donor training and matching. Mask [O II] and [S II] separately in otherwise usable spectra. Keep signed measured fluxes, uncertainty, covariance with Hβ and the number of usable targets per bin. Compare paired mean absolute errors in Hβ units for the physical profile and empirical neighbours, with pointing-level uncertainty. Check calibration boundaries and leakage from adjacent lines.
4. **Pass results by tracer.** If the empirical estimator wins for oxygen, retain it as the oxygen comparator. Sulfur performance cannot validate oxygen. A successful flux test permits a separate abundance comparison with independent labels. Send the error distribution, exclusions and support mask to 03. If the target remains indistinguishable, identify the additional line or exposure most likely to separate the competing inputs.

## Joining results and documenting decisions

**Example of a discriminating test.** Suppose a chemical residual appears in one sky region. First ask 06 whether changing aperture recreates it. Then ask 03 whether matching formation history removes it. Use 02 to predict a new region and 05 to predict the scale dependence. If a gravitational explanation is proposed, require 04 to predict a separate distance, velocity or lensing observation. Bring in 01 only if that explanation also predicts a clock effect large enough to resolve. A failed clock test below the predicted sensitivity cannot decide the explanation.

| Stage | Responsibility | Required record before moving on |
|---|---|---|
| Design | Question owner | Link previous evidence, classify prior knowledge, name the alternative and its falsifier. Document the independent unit and reserved data. |
| Registration | Protocol author | Commit the prediction, effect and error targets, controls, search budget, exclusions and stopping rule separately. Record the commit. |
| Implementation | Analyst | Pin source versions, hashes, licences, code, seeds and data splits. Record command, runtime, units, simulation assumptions, failed runs and repairs. |
| Evaluation | Analyst | Save aggregate results, denominators, missingness, uncertainty, covariance, thresholds and decisions. Retain nulls and failed gates. Keep restricted inputs local. |
| Review | Separate reviewer where available | Check provenance, target leakage, actual independence, sign conventions, control recovery and replay. State any limits on review independence. |
| Publication | Coordinator | Link protocol, computation, aggregate and dated iteration. Record each atomic claim with evidence reading level, status, lineage and falsifier. Update the manifest and roadmap, run repository checks and verify the remote commit. |

If a test fails, preserve the original decision and identify the first failed step. Change one assumption in the next design, document why it matters and reserve fresh validation data. The [research tree](RESEARCH-TREE.md), [negative results](NEGATIVE-RESULTS.md) and [handoff](AGENT-HANDOFF.md) provide the programme context.
