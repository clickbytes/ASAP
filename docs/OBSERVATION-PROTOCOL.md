# Joint observation protocol — proposed, not yet executed

Goal: define data and a fair null so that forward stability, reverse clocks, and CMAT can be tested without circular calibration. This document proposes the next experiments; it is not a sealed prediction or a data analysis.

## 1. Data contracts and sources

| Layer | Candidate inputs | Required records |
|---|---|---|
| Nuclear anchor | Pinned AME, NUBASE, ENSDF evaluations | Release/checksum, measured vs extrapolated flag, Z,N,state, mass/excitation, covariance, charge convention, branch/width and uncertainty |
| Nuclear response | Independent chiral EFT/light nuclei, HFB/EDF or other heavy-state calculation, atomic binding response | Dimensionless parameter basis, derivative convention/reference, numerical error, model discrepancy, shared training-data ancestry, valid range |
| Population | Stellar evolution, nucleosynthesis, mixing and transport histories | Formation/reset distribution, neutron flux, charge-state exposure, temperature/density, selection, feeding, priors, uncertainty |
| Laboratory clocks | Optical/atomic/nuclear frequency comparisons; matched decay datasets | Time interval/reference, differential sensitivity, covariance, state and environment; do not import absolute dimensional drift alone |
| Historical probes | Oklo, meteoritic Re/Os and other radiometric chronometers | Actual measured functional, response and history model, independent dating information, covariance |
| Distant clocks | Quasar absorbers, selected passive galaxy ages, U/Th abundances if available | Source identifiers, sky coordinates, z and uncertainty, spectra/age likelihood, metallicity, selection, calibration and production-ratio model |
| Geometry | CMB, BAO, SNe, kSZ, independent H(z) and distance observations | Published likelihood/data, masks and selection, covariance, nuisance and shared-source lineage |
| Candidate dynamics | FLRW reference and specified regular inhomogeneous alternatives | Metric, matter stress-energy, boundary/initial conditions, geodesic solver, correspondence limits, physical priors |

Record raw dataset release and license before copying. Use explicit missing values; extrapolated masses or unmeasured channels never become stable by default. Keep an observation separate from derived quantities used in the likelihood to avoid double counting.

Minimum machine schema for an age observation: obs_id, source_id, provenance_root_ids, sky position, redshift likelihood, tracer type, state or population definition, age observable/units, formation/reset model, response model id, environmental history or nuisance prior, calibration id, selection id, covariance group, independent/held-out flag, data checksum. Minimum state-channel schema: state id, parent and daughter states, Q reference, charge convention, uncertainty, source root, response vector, response covariance, width model, scope and evidence class.

## 2. Generative model

For an [information distortion](INFORMATION-DISTORTION.md) comparison, specify the target population, measured quantity and reference. Identify which step changes, which objects or exposures are shared, and how uncertainty in their difference is estimated. A same-exposure refit tests a processing choice. Reweighting a population changes the population contrast. To attribute a wavelength offset to an instrument, compare against an independent calibration.

Start with a fixed-coupling FLRW H0 plus known environmental effects, realistic formation/reset and observer selection. An alternative changes only a declared subset of parameters and uses the same nuisance flexibility. Denote expansion/geometry parameters η, coupling trajectory θ(x), population parameters ψ, and calibration/systematic variables ν. For each model solve the past light cone and material histories, then forward-predict the actual measured quantities, not a pre-corrected cosmological age.

For isotope state i, use Q and partial rates from a validated response kernel. Model population evolution with conservation and appropriate reaction stoichiometry; rate ratios are dimensionless. For chronometer j predict the integrated hazard or clock phase along its history. For a stellar tracer model the elapsed time since formation and population inference. For CMAT sample a physically specified radial profile if used, and integrate appropriate null geodesics. Compare measured redshifts, distances, chronometers and independent geometry jointly.

Schematic likelihood: p(data|η,θ,ψ,ν,H). Shared data roots and calibration covariance require a joint likelihood or a clearly justified deduplication. Never combine a pooled measurement with its member as independent. Posterior uncertainty includes model discrepancy and formation priors, not just measurement noise. A narrow statistical interval under a fixed profile is not a robustness bound.

## 3. Three next benchmarks

### B1 — present-day mass/decay atlas

Pin a verified public release (do not assume AME2026 is the right source without checking). Select exact atomic/nuclear mass conventions; validate Q_beta−, Q_beta+, EC, alpha and one/two-particle separation energies against official data. Split measured/extrapolated cases. Test source covariance, threshold classification and missing channels. Report coverage and denominators before selecting candidate nuclei; do not rank on unreliable estimated near-zero energies. Use model response uncertainty before making any cosmic threshold claim. B1 precedes a full atlas.

### B2 — multi-clock inference under realistic nuisances

Generate synthetic H0 with several formation cohorts, charge histories, detector/calibration offsets and known decay rates. Generate finite alternatives with injected coupling perturbation, independent response rows and independent ages. Before fitting register fixed seed(s), parameter support, held-out clock or population, error metrics and acceptance thresholds. Compare H0 against H2 with identical nuisance structure. Report singular values/rank and condition number of sensitivity matrix, recovery bias, variance, coverage, false-positive rate under H0 and power across amplitude. Include equal response and unknown formation controls. A clock fit with unconstrained formation may be nonidentifiable; report it, do not choose a stronger prior simply to create a signal.

### B3 — geometry mock catalog

Construct a null FLRW mock survey on its light cone, with sky mask, selection, redshift errors, metallicity and age-model correlations, formation delays and known source histories. Inject a finite alternative profile with explicit geometry and independent clocks; no fixed FLRW correction in a test of another geometry. Fit both using the same nuisance model. Use actual predicted age observables plus distances and redshifts, not ages derived from the null itself. Hold out a sky region and redshift shell before inspection; rotate/permutate under the proper null, account for multiple directions/profiles and survey mask. Evaluate recovery, coverage, spurious center probability and profile/formation degeneracy. Include β=0, observer at symmetry center, known/nonknown curvature, same dipole alternative and finite-sample anisotropy. A real-data analysis is blocked until a regular relativistic model and independent catalogues exist.

## 4. Required decisions before a claim

- H2: specify a finite candidate trajectory, parameter matching and nuclear response; propagate systematic uncertainty; demand registered held-out observable improvement over H0 and consistency with independent probes.
- H3: compare matched fresh/aged state cohorts at one epoch, randomize measurement schedule, control detector/feeding/state mixtures and standard nonexponential regimes; no inferred age effect from a mixed population alone.
- H4: test whether an internal clock has usable monotonic range and readable origin; compare independent calibration; a proposed local memory coupling needs a covariant action, conservation, GR limit and falsifiable difference.
- H5: require common coherent residual across independent calibrated populations and geometry probes, rule out formation and selection nuisances; establish boundary/topology separately before global extent. Test CMB and kSZ constraints, regularity, early-time behavior and shell crossings for any LTB alternative.

A candidate that only changes coordinate conventions, fits with arbitrary functions or requires the same dataset to both define and confirm its reference has failed the identifiability gate. A negative result is an acceptable deliverable. No significance level or effect threshold for future empirical analysis is sealed here; preregister it before the relevant result.

## Primary P0 benchmark B0

The owner prioritizes redshift-conditioned prediction of matter populations. Before the more speculative joint tests, compare redshift-only, environment-only, unconditional and joint models with independently held-out abundance or spectral targets, keeping calibration and nuisance models comparable. See [P0/B0](REDSHIFT-MATTER-EVOLUTION.md). A redshift prior is not an independent measurement of nuclear state; prevent target leakage and report prediction uncertainty.

### P0-M parameter-selection controls

Use [the parameter registry and selection protocol](MATTER-EVOLUTION-PARAMETERS.md). Distinguish observed, inferred, latent, derived, model, nuisance and target quantities. Require independent target labels, selection on a separate validation split or nested cross-validation, and untouched final testing. Derived redshift/time/distance quantities and shared spectral diagnostics must not be counted as independent evidence. Missing variables are not zero. Groupwise feature importance is target- and domain-specific; pre-register score degradation, coverage criteria and search budget before selection.

## B4-F center benchmark implications

[Restricted synthetic pilots](B4F-CENTER-BENCHMARK.md) reveal exact shared formation degeneracy across two age-like tracers. Require an independently calibrated geometry-sensitive observable, physical forward light cones under each candidate, shared formation/calibration nuisance and covariance; compare to no-center null. Do not treat different field labels or disjoint patches as sufficient causal independence. B4-F3 proposed, not executed; no astrophysical data analyzed in B4-F.
