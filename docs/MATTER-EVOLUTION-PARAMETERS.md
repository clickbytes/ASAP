# P0-M — Multidimensional parameters and material histories

**Status:** proposed extension of ASAP's principal postulate P0, 2026-12-09. No new empirical result, measured feature importance, dataset, or fitted model. The purpose is to identify which quantities actually help predict the evolution of nuclear, atomic and chemical **populations** in an observed region. See [P0](REDSHIFT-MATTER-EVOLUTION.md), [observation protocol](OBSERVATION-PROTOCOL.md), and the [machine-readable parameter catalogue](../research/parameter-catalog.json).

## 1. The question

Redshift is an entry point, not a complete description of matter. It supplies a model-dependent emission-epoch prior. Different regions at the same epoch can have different stellar processing, thermodynamics, radiation, transport and formation histories. The research goal is to find the smallest useful set of physical and observational quantities that preserves out-of-sample predictive accuracy and uncertainty calibration for a specified target, region class, epoch and survey.

The catalogue below has **12 layers and 57 candidate quantity families**; a family may contain a vector or an entire function of time. This is not a 57-dimensional fundamental theory. Some quantities are derived from others, some are fixed model inputs, some latent, some measured, some prediction targets and some observational nuisance variables. The list is expandable and not ranked by established importance. Keep H0 (standard fixed nuclear physics) as baseline; H2 is an optional independently constrained alternative.

## 2. State, history, physics and observations

Represent the state of a region at an event by a distribution of nuclear states, atomic/ionic states, elemental and molecular abundances, and associated environmental variables. Separate:

- **State:** a specified spatial volume, population, phase and epoch, not individual particle identity.
- **History:** formation, reactions, recycling, cooling, irradiation, transport and reset events along local proper time.
- **Model:** cosmology, nuclear/atomic reaction data, stellar yields, conservation laws and initial/boundary conditions. Optional varying-coupling physics must not be required by P0.
- **Observation:** spectra, redshift likelihoods, calibrations, noise, selection and resolution; do not treat inferred parameters from the same observation as independent evidence.
- **Target:** a declared held-out abundance or spectral observable, or a latent history only when identifiable.

For a fixed cosmology C and physical model M, use a conditional distribution

$$p(Y_{\mathrm{emit}},h,\xi\mid z_{\mathrm{obs}},D_{\mathrm{available}},C,M),$$

where Y describes state-resolved population abundances, h plausible histories and xi environmental/nuisance variables. Derive a predictive distribution for held-out observables through radiative transfer and the survey response. Integrate over uncertain histories instead of silently assigning a unique one. Predict later states only by propagation with uncertainty; they are not observed at the present epoch.

## 3. Candidate catalogue

### Cosmological

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| z_obs | Observed redshift | dimensionless | observation | spectroscopic likelihood; not automatically purely cosmological |
| z_cos | Cosmological redshift | dimensionless | latent/derived | separate peculiar motion and gravitational redshift within a declared geometry |
| t_emit | Cosmic emission epoch | Gyr | derived | from z_cos and cosmological model; not independent of them |
| expansion | Expansion history H(z), H0 and density parameters | model-dependent | model | derive time and distance consistently |
| curvature | Spatial curvature / topology | model-dependent | model | global geometry is not uniquely inferred from local chemistry |

### Temporal and historical

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| formation_epoch | Nuclear, atomic, molecular or stellar formation epoch | Gyr | latent | declare the relevant formation event; distinguish all levels |
| prep_age | Elapsed proper preparation age | yr or Gyr | latent/derived | requires a formation/reset event and a worldline |
| last_reset | Time since last relevant reaction, excitation or charge-state change | yr or Gyr | latent | state-dependent clock reset, not necessarily nuclear formation |
| stellar_generations | Stellar processing generations or recycling history | count/distribution | latent | a population distribution, not an observable label on every nucleus |
| history | Time histories and cumulative exposures | trajectory/distribution | latent/model | include only identifiable summaries or declared physical priors |

### Thermodynamic

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| temperature | Temperature and thermal history | K | state/latent | gas, stellar interiors and other phases are distinct |
| pressure | Pressure and pressure history | Pa | state/derived | equation-of-state dependence; not generally independent of density and temperature |
| density | Mass, number and electron density | kg/m^3 or m^-3 | state/latent | specify phase and density convention |
| entropy | Entropy or specific entropy | J/K or J/(kg K) | state/derived | requires defined system and thermodynamic model |
| cooling | Heating and cooling rates / thermal timescale | declared energy/time or yr | model/latent | condition on radiation, composition, gas phase and history |

### Nuclear

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| nuclide | Proton and neutron number Z,N (A=Z+N) | count | state/index | identity, not elapsed age |
| nuclear_state | Excitation, spin, parity and isomer | MeV and quantum numbers | state/index | state-specific response |
| binding | Binding and separation energies | MeV | model/derived | evaluated mass data or validated response |
| channel_q | Reaction and decay-channel Q values | eV or MeV | model/derived | atomic/nuclear mass and electronic conventions |
| decay | Partial decay rates and half-lives | s^-1 or s | model | state and environment; constant-rate half-life is derived from the rate |
| cross_sections | Reaction cross sections / thermally averaged rates | m^2 or declared rate units | model | energy, temperature, density and reaction network |

### Electromagnetic and atomic

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| charge | Ionization and electronic-state populations | charge/fraction | state/latent | requires atomic excitation and ionization model |
| magnetic | Magnetic field and field history | T | state/latent | include only where physically relevant |
| electric | Electric field and field history | V/m | state/latent | not generally recoverable from distant spectra |
| radiation | Radiation intensity, spectral shape and exposure | declared spectral units | state/latent | affects heating, excitation, ionization and chemistry |

### Gravitational

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| mass_distribution | Mass distribution and gravitational source terms | kg or solar mass; profile | state/latent | gas, stars, dark matter and compact objects |
| potential | Gravitational potential or relativistic metric variables | model-dependent | derived/model | declare frame and gauge; use observable differences |
| tides | Tidal field / curvature | model-dependent | derived/model | from specified geometry or mass model; local dynamical effect |

### Kinematic

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| velocity | Peculiar and bulk velocity, direction | km/s | state/latent | radial velocity may be measured; transverse velocity often not |
| rotation | Rotation and velocity field | km/s or rad/s | state/latent | projection and geometry |
| turbulence | Velocity dispersion, turbulence and mixing | km/s or model-dependent | state/latent | separate instrumental and thermal line broadening |

### Chemical

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| metallicity | Gas or stellar metallicity | mass fraction or logarithmic ratio | state/target | specify calibration and phase; not input if it is the prediction target |
| elemental | Elemental abundance vector / ratios | number or mass fraction | state/target | specify denominator, gas/dust phase, and target masking |
| isotopic | Isotopic abundance vector / ratios | number or mass fraction | state/target | production-ratio and detection uncertainty; often unobserved |
| molecular | Molecular species and chemical state distribution | fraction or column density | state/target | chemistry, excitation, opacity and selection |

### Astrophysical

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| stellar_mass | Stellar population mass | solar mass | state/inferred | stellar-population assumptions and covariance with SFH |
| stellar_mass_distribution | Initial mass function and stellar mass distribution | distribution | model/latent | affects yields, return fraction and lifetimes |
| sfh | Star-formation rate and history | solar mass/yr; trajectory | state/inferred | instantaneous rate is not the full history |
| gas_mass | Gas mass by phase | solar mass | state/inferred | fuel and dilution; tracer conversion uncertainty |
| stellar_events | Supernova, stellar wind and compact-object merger history | events/time; distribution | latent/model | yield and delay-time models; avoid treating event counts as measured |
| stellar_yields | Stellar and explosive nucleosynthesis yields | mass per event or fraction | model | depend on mass, initial composition and channel |

### Environmental and transport

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| inflow | Matter inflow / accretion and incoming composition | solar mass/yr; composition | latent/model | dilution and supply |
| outflow | Matter outflow, loss and ejected composition | solar mass/yr; composition | latent/model | feedback and selective metal loss |
| mixing | Mixing, diffusion and transport history | model-dependent | latent/model | spatial resolution and unresolved subgrid processes |
| cosmic_rays | Cosmic-ray spectrum and exposure | declared spectral units | state/latent | spallation, ionization and heating where relevant |
| dust | Dust abundance, depletion and extinction | mass fraction or optical depth | state/nuisance | separate total, gas-phase and dust-phase abundance |
| local_context | Environment type and neighboring sources | categorical/spatial | state/latent | e.g. ionizing sources, local density and population selection |

### Fundamental physics

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| alpha | Fine-structure constant alpha | dimensionless | model | fixed in H0; possible H2 trajectory only as independent candidate |
| mass_ratios | Dimensionless particle and quark mass ratios | dimensionless | model | choose independent basis and matching assumptions |
| electroweak_qcd | Electroweak-to-QCD scale ratio v/Lambda_QCD | dimensionless | model | O6/H2 candidate, not an observed cosmic drift |

### Observational and inference

| ID | Candidate quantity | Units / representation | Role | Constraint / caution |
|---|---|---|---|---|
| spectra | Spectral fluxes, line profiles, ratios and continuum | declared spectral/flux units | observation | include radiative-transfer and calibration likelihood |
| resolution | Spectral and spatial resolution / PSF | resolving power, angle or length | nuisance | instrument model and unresolved mixing |
| absorption | Absorption and optical depth along the line of sight | dimensionless/model-dependent | nuisance/state | separate foreground, dust and source transfer |
| measurement_error | Noise, uncertainty and covariance | observable-dependent | nuisance | include shared calibration and systematic errors |
| doppler | Doppler shift and line-of-sight broadening | redshift or km/s | observation/derived | not independent of z_obs and velocity; avoid double counting |
| selection | Selection function, sky coverage and detection limits | probability/model-dependent | nuisance | model missingness, sample truncation and survey bias |
| provenance | Dataset, calibration and source lineage | identifier/graph | metadata | not a physical predictor; deduplicate correlated evidence |

## 4. Histories can matter more than instantaneous values

A current temperature does not summarize past nuclear or chemical processing. Introduce a history descriptor

$$\mathcal H(\tau)=\{T(\tau),P(\tau),\rho(\tau),\mathbf B(\tau),\mathbf E(\tau),J_\nu(\tau),\psi(\tau),\ldots\},$$

where tau is local proper time, J_nu is the radiation field and psi denotes a star-formation history at the population scale. The components need appropriate spatial and temporal resolution and cannot all be recovered from a single spectrum. Retain distributions of formation/reset ages and physically useful summaries (e.g. integrated reaction exposure, time above a regime-specific threshold, or cooling timescale), with uncertainty. Do not equate history stored in a model with a readable timestamp in an individual nucleus.

Illustrative ordinary path for carbon: primordial hydrogen/helium-bearing gas → collapsing gas cloud → stellar helium burning (triple-alpha creates carbon-12 nuclei) → ejection in stellar winds or a supernova, transport and mixing → a later cooling cloud or planetary system where ions, neutral atoms and molecules may form. This is one possible history, not a unique path and not a prediction of H2. It shows why nuclear formation age, atomic neutralization age and chemical assembly age differ.

```mermaid
flowchart TD
 Z[Cosmological redshift likelihood] --> E[Emission epoch]
 C[Cosmology and kinematics] --> E
 E --> H[Distribution of possible histories]
 T[Thermal, electromagnetic and gravitational conditions] --> H
 S[Stellar formation, yields and gas transport] --> H
 N[Nuclear, atomic and chemical reaction models] --> F[Forward population evolution]
 H --> F
 F --> O[Predicted spectra and state distributions]
 D[Independent observations and survey model] --> O
 O --> V[Held-out validation and uncertainty]
 V --> P[Constrained past histories / emission state / conditional future]
```

The graph is a research workflow, not an assertion that all arrows are identifiable from data. BABE and NICEIL supply proposed forward history/state interfaces, GERG the observation-window model, MATTER source ancestry, SEED/Objectivity optional H2 parameters, and half-life-3/fate-of-carbon chronometry/provenance controls. These remain pinned references, not integrated APIs. See [submodules](SUBMODULES.md).

## 5. Initial eight candidate groups (not a measured ranking)

| Order | Group | Catalogue IDs | Use / caveat |
|---:|---|---|---|
| 1 | Redshift | `z_obs`, `z_cos`, `t_emit` | Emission-epoch likelihood; treat linked quantities jointly. |
| 2 | Stellar population mass | `stellar_mass` | Context for chemical production; control population selection. |
| 3 | Star-formation history | `sfh` | Production history, delays and prior enrichment. |
| 4 | Gas mass | `gas_mass` | Fuel, dilution and phase-dependent retention. |
| 5 | Elemental composition | `elemental`, `metallicity` | Initial or independently available composition only; never the held-out target or a leaked proxy. |
| 6 | Isotopic ratios | `isotopic` | Potential history constraints only where independently observed; missing ratios are not zero. |
| 7 | Temperature and density | `temperature`, `density` | Phase, excitation, reaction and atomic-state context. |
| 8 | Matter transport | `inflow`, `outflow`, `mixing` | Supply, dilution, removal and mixing; may require latent priors. |

Start B0 with a realistic elemental target such as gas-phase oxygen abundance or a selected elemental ratio, not a claim of full atomic or isotope reconstruction. The catalogue is a search space, not a requirement to have all eight groups observed. Isotope ratios and formation histories can be unavailable or weakly constrained; use a declared marginal model or omit a feature group if the data cannot support it. If oxygen abundance is the target, neither that same abundance nor metallicity or a diagnostic constructed from the held-out target line may be supplied as an input. Where feasible, use independent spectra or independent measurements, and model shared errors explicitly.

## 6. Avoid redundant degrees of freedom

| Relationship | Treatment |
|---|---|
| Redshift, emission age, lookback time and distance | Linked through cosmology; use a joint likelihood or a single canonical representation, not independent votes. |
| Observed redshift, Doppler shift and radial velocity | Shared measurement model; separate cosmological and local contributions. |
| Z, N, A; masses, binding and separation/Q values | Identities or derived quantities; track covariance and conventions, do not fit as unrelated parameters. |
| Temperature, pressure, density, entropy | Equation-of-state and phase dependent; choose independent state coordinates for each regime. |
| Decay rate and half-life | At constant hazard they encode the same information. |
| Metallicity, individual element abundances and line diagnostics | Related measurements/targets; separate data, latent physical state and held-out labels. |
| Stellar mass, SFH, yields, gas and transport | Physically linked through formation, mass return, flow and conservation; not universally deterministic substitutes. |
| Alpha, quark mass ratios and electroweak/QCD ratio | Fixed in H0; H2 requires a declared independent basis, matching and covariance. |
| Spectral features, inferred physical properties and survey selection | Propagate calibration/source covariance; model selection rather than treating multiple transformations as independent data. |

A small set of useful features for predicting an oxygen abundance is not a universal minimal state for all physical processes. A minimal predictive set may differ between redshift ranges, gas phases, ionization conditions, and observational instruments.

## 7. Finding the predictive sweet spot — B0 extension

1. **Define the target and domain.** Select independently held-out abundance or spectral observables, a region type, redshift range, survey and data availability. Record source versions, calibration, uncertainties and selection. Specify whether the goal is emission-state prediction, history inference, or forward extrapolation.
2. **Freeze the baseline.** Compare an unconditional population model, redshift-only, environment-only, and redshift-plus-environment models under the same likelihood and nuisance treatment. Use H0 first. Establish held-out split before model selection.
3. **Add and remove groups.** Test the eight candidate groups singly and in relevant combinations, then groupwise ablation from the joint model. Conditional information and interactions can be missed by single-variable ranking. Do not choose features using the final held-out labels. Use separate validation data or nested cross-validation for selection.
4. **Quantify gain and identifiability.** Use proper probabilistic predictive score (e.g. negative log predictive density), interval coverage, uncertainty width, error in target units, residual dependence on epoch/environment and sensitivity to priors. Check collinearity, response rank, covariance and robustness across held-out galaxies/redshift bins or independent surveys. Report failures and missingness.
5. **Choose a cost-aware subset.** Minimize the number or acquisition/modeling cost of feature groups subject to a preregistered acceptable predictive-score degradation relative to the full feasible model, calibrated coverage and physical consistency. Prefer a simpler model if gains are within uncertainty. Compare a Pareto frontier of error, calibration, cost and robustness; do not tune the tolerance after looking at results.
6. **Test generalization.** Keep an independent final test split untouched by feature selection; record incremental value, confidence/uncertainty and negative results. Check that the selected subset does not rely on a target leak or the same observation used to calibrate it. Expand/narrow the catalogue as supported.
7. **Only then extend the physical model.** B1 evaluated nuclear masses and state-resolved response are prerequisites for nuclear detail. Compare H2 with H0 only after independent physical constraints and validated response. B2/B3 remain complementary multi-clock and geometry tests.

The formal optimization is a proposed objective, not an established solution: for a feature-group subset S, minimize Cost(S) subject to held-out validation loss L(S) no worse than L(full feasible set)+epsilon and a declared calibration criterion, then evaluate the selected candidate on the untouched test set. Epsilon, uncertainty method and acceptance criteria must be fixed in the next protocol before evaluation; no numerical threshold or winner is claimed here.

### What would count as failure?

If redshift provides no reproducible incremental prediction after environment and selection controls, narrow the P0 operational claim to the supported domain. If two histories produce indistinguishable observations, report their equivalence/degeneracy rather than invent a unique history. If a smaller feature set retains predictive score and calibration within the preregistered tolerance, record it as a **domain-specific** result. If no stable minimal subset exists, retain a distribution or multiple equivalent subsets. A negative result is informative. None of these tests alone establishes varying constants, atom aging, a cosmic center or the total extent of the Universe.

## 8. Next action

Prepare B0 data and prediction protocol, including target, survey, available/latent variables, preregistered loss/coverage criteria and feature-group search budget. Q-0003/B1 remains the data and response prerequisite for nuclear detail. No catalogue values have been measured or ranked in this update; no new model has been fitted.


## P0-F linked extension (2026-12-10)

The 57 baseline families remain unchanged. [Fractal-field registry](../research/fractal-parameters.json) defines nine linked, mostly derived/latent, scale-aware descriptor families: mass scaling D_M, tracer D_q, field slope, three dimensionless groups, expansion shear, scalar derivatives and radial consistency. Do not treat them as independent measurements or expand the finite scan to all baseline variables by implication. [FRACTAL-FIELD](FRACTAL-FIELD.md) specifies their scope and tests.
