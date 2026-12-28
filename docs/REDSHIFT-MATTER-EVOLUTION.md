# P0 — Redshift-conditioned reconstruction of matter evolution

**Principal ASAP research postulate**, prioritized by the owner on 2026-12-09. This redirects the emphasis of the programme to a testable observational inference problem without discarding H0–H5, the previous negative results or their protocols.

> Given the cosmological redshift of an observed region, we can constrain the epoch at which its radiation was emitted and probabilistically reconstruct the evolutionary state and plausible formation histories of its nuclear, atomic and chemical populations, conditional on cosmology, local environment, stellar evolution and independent observations.

## What is already known, and what is not

Cosmological redshift constrains emission epoch in a specified expansion model. Cosmic nucleosynthesis, stellar generations, chemical enrichment and mass–metallicity evolution are established research fields. Madau and Dickinson (2014, S35) review empirical cosmic star formation and heavy-element production. A 2025 JWST-based study (S36) compares stellar mass, gas metallicity and star formation at redshifts approximately 3–10 and discusses enrichment, inflows, outflows and feedback. These sources establish motivation for statistical conditioning on epoch and environment; they do not establish ASAP's proposed integrated state/history prediction, age-dependent nuclear laws or a unique map from redshift to composition. No new empirical result is claimed.

The important distinction is between a population's evolution and a particular atom's age. A carbon nucleus may have formed long after the Big Bang; an atom may ionize and recombine repeatedly. Heavy nuclei are continually produced, transformed, transported and mixed. A stable nucleus has no universally readable birth date in its state. At a given redshift, galaxies can have very different enrichment and formation histories. Redshift cannot by itself determine a particular isotope abundance, ionization state, molecular inventory, current configuration of a distant region, or its exact past trajectory. Very early epochs can place stronger population-level constraints, but not a deterministic history of every atom.

## Time mapping and observable model

Use 1+z_cos = a_scale(t_obs)/a_scale(t_emit) in FLRW. Under a declared H(z),

$$t_{\rm emit}(z)=t_0-\int_0^z\frac{dz'}{(1+z')H(z')}.$$

Observed redshift can include peculiar-velocity and gravitational contributions. Use the appropriate redshift likelihood and relativistic light-cone model, not an unconditional conversion from observed z. If testing an inhomogeneous geometry, evaluate its own null geodesics and epoch mapping instead of forcing the FLRW correction. Age of the Universe at emission is different from elapsed time since a tracer formed.

Let Y describe a vector of nuclear and elemental abundances, ionization/atomic-state populations and (where identifiable) chemical configurations. Let C be the cosmological model; E be independent environmental and astrophysical observations (stellar mass, star-formation history, gas density/temperature, metallicity indicators, radiation, mixing, inflows/outflows and other relevant covariates). Let M be the physical evolution model, including initial populations and uncertain reaction/yield parameters. The target is a **distribution**, not a deterministic decoder:

$$p(Y_{\rm emit},h\mid z_{\rm obs},E,C,M),$$

where h denotes plausible formation and processing histories. Infer h only where observations constrain it; report posterior degeneracy otherwise. Forward-predict observed spectra with the light-cone and instrument/selection operator. Distinguish abundance of nuclei, neutral atoms, ions and molecules. Spectral line strength depends on excitation, ionization, transfer and abundance; an emission line does not automatically identify isotope abundance.

If reconstructing a later state, the target instead is p(Y_future | data, C, M) obtained by propagating the allowed histories under the model, with growing uncertainty; a past-light-cone observation is not a measurement of the region today.

## Multidimensional extension P0-M

Beyond redshift, investigate formation/reset histories, thermodynamics, nuclear and electronic states, gravity, kinematics, composition, stellar processing, transport and measurement conditions. The [parameter catalogue](MATTER-EVOLUTION-PARAMETERS.md) records 12 layers and 57 candidate quantity families, their dependencies and eight initial candidate groups for B0. Separate measured variables, latent histories, model constants, derived quantities, nuisance variables and held-out targets. The research goal is a minimal, domain-specific predictive set, not a claim that all parameters are independent or observable.

## Operational pipeline

Use *information distortion* when describing how the observation or selection step changes the estimate of emitted composition. In B0, the far-minus-near oxygen contrast changes sign when the comparison is restricted to population classes present in every shell. This establishes dependence on which galaxies enter the comparison. The physical history of the gas remains a separate inference. [Worked examples](INFORMATION-DISTORTION.md#what-the-existing-observations-justify)

```mermaid
flowchart LR
 Z[Observed redshift] --> T[Emission-epoch likelihood]
 C[Cosmology and velocity model] --> T
 T --> P[Age and enrichment prior]
 E[Independent spectra and environment] --> F[Population evolution and observation model]
 P --> F
 B[BABE and NICEIL: state and reaction models] --> F
 F --> Y[Predictive distributions of composition and history]
 G[GERG: selection and observation window] --> F
 Y --> V[Held-out abundance and spectral tests]
 V --> N{Predictive gain over fair baselines?}
 N -->|No| R[Record limits and degeneracy]
 N -->|Yes| J[Independent validation before stronger claims]
```

SEED and Objectivity are optional, separately falsifiable H2 response branches. MATTER tracks units, source lineage and context. The first production model uses standard nuclear rates and chemical evolution; do not assume time-varying laws to improve the fit.

## Benchmark B0 (proposed; no result yet)

1. Define a redshift range, a matched population of galaxies or gas regions, and observable targets such as gas-phase oxygen abundance or selected elemental ratios. Do not start with a claim of full isotope reconstruction. Identify accessible datasets, calibration uncertainties, selection and independent labels.
2. Fit or compare a global population baseline (no redshift/environment), a redshift-only baseline, an environment-only baseline, and a joint redshift+environment model. Use same target definition and uncertainty treatment. Avoid leaking the target abundance through its own measured proxy; account for shared spectra and source lineage.
3. Build a physically constrained forward enrichment model with formation histories, yields, inflow/outflow, mixing and delay-time distributions. Add state-resolved nuclear/atomic predictions only where response and observation models are validated.
4. Pre-register target metrics, data split (independent galaxies and, where possible, held-out redshift intervals/surveys), uncertainty coverage, confounders and an acceptance margin before fitting. Use predictive log score or appropriate probabilistic scoring and calibration, not just mean trend fit.
5. Reject or narrow the incremental prediction claim if redshift conditioning gives no reproducible held-out gain over the environment-only model in the declared domain. This would not invalidate the redshift–epoch relation. Report intrinsic scatter, irreducible degeneracy and extrapolation limits.
6. Only after the standard baseline passes, test whether an independently specified H2 nuclear-response model provides additional predictive value consistent with clocks, Oklo, BBN and other constraints. Use reverse clocks and CMAT for complementary independent tests; P0 alone does not establish a preferred center or global extent.

## Standing

The [SDSS/GAMA pilot](../asap-b0-pilot/RAPORT.md) and the [2026-12-10 SDSS population comparison](../iterations/I-0009.md) record the subsequent empirical work. The latter reports the oxygen contrast before and after standardization on shared mass and D4000 classes, a held-out direction test and doublet-spacing controls.

The [tracked-descendant forecast](../iterations/I-0037.md) adds a separate known-ancestry simulation benchmark. The joint predictor beats calibrated marginal and persistence baselines at two horizons on new TNG box seeds. Its nominal 90% interval is 0.52–0.63 dex wide, and coverage is conditional on observable descendants. The [TNG-to-Astrid transfer](../iterations/I-0034.md) failed the persistence comparison at both horizons. The two results establish an in-family benchmark and a transport problem, respectively. Neither measures present-day gas composition of a particular observed distant galaxy.

The calibrated [two-part forecast](../iterations/I-0049.md) shows why the event of having a measurable descendant and its conditional abundance should be scored separately. A short-horizon out-of-family forecast gains on availability while losing to persistence for abundance. The [causal reach control](../iterations/I-0053.md) distinguishes a source's modeled present from its observable emission. Two backgrounds with identical past expansion in the control differ on whether that modeled present can ever be seen.

The scientifically defensible middle ground: redshift narrows the possible histories, but a region's actual development depends on more than cosmic age. The broad idea is already used in astrophysics; ASAP's proposed unified integration, uncertainty model and predictive performance remain to be tested. No new code, fit, dataset ingestion or scientific validation was performed for this priority change.

See [HYPOTHESIS](../HYPOTHESIS.md), [MASTER-RESEARCH](MASTER-RESEARCH.md), [ROADMAP](ROADMAP.md), [observation protocol](OBSERVATION-PROTOCOL.md), [source registry](../sources/README.md), and [pinned submodules](SUBMODULES.md).

## Multiscale P0-F extension

[Fractal field and multiscale matter](FRACTAL-FIELD.md) adds nine linked descriptor families to B0's candidate search, without assuming independent parameters or a new law. Redshift, environment and structure formation remain the baseline. Test held-out composition improvement first; a residual age/field correlation may motivate B2/B3/B4-F geometry analysis only after null and selection controls. Spatial fractality is not automatically a cosmic clock or evidence of changing stability.
