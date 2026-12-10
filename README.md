<p align="center"><img src="docs/figures/01-overview.svg" width="100%" alt="ASAP: from nuclear stability to cosmic geometry"></p>

# ASAP — Age-dependent Stability of Atomic Populations

**A falsifiable research programme, not an established theory.** Public, unpublished, not peer reviewed. Consolidated 2026-12-09. The proposed English expansion of ASAP is a working name.

> What if the stability of matter depends on the cosmic epoch? What if the relationship can be reversed, so that material history supplies a cosmic clock? Could several independent material clocks reconstruct geometry, and under additional assumptions test a preferred center or global extent?

## Primary postulate (P0)

The [research tree](docs/RESEARCH-TREE.md) connects the hypotheses to the empirical and synthetic benchmarks. It gives a reproducible calculation of how sample selection changes the SDSS oxygen contrast.

The [reinforcement-learning tree](docs/RL-RESEARCH-TREE.md) connects gas-cloud observations, survey design and field scheduling. In the [nebular study](iterations/I-0010.md) the median effect of mixing light was −0.01598 dex in 19 PHANGS galaxies. On 102 MaNGA galaxies, an independent r-band image reduced the error of selecting half the fields by 43.1% against a field-area rule. [Data and reproduction](results/nebulae/README.md) · [Calculation workbook](results/nebulae/nebular-research.xlsx)

ASAP uses *information distortion* (*dystorsja informacji*) to ask how observing, selecting or processing a sample changes what we infer from it. The [project-wide terminology review](docs/INFORMATION-DISTORTION.md) works through paired exposures, population selection, sky coverage and line spacing, with the control needed for each interpretation.

The [SDSS population and sky analysis](iterations/I-0009.md) compares 143,414 galaxies over four redshift shells and remeasures the [O III] doublet in 160 spectra. The oxygen trend reverses when comparable populations are selected. The nearby dipole has an uncertain amplitude on held-out plates at higher redshift. [Data and offline replay](results/sdss-sky/sdss-replay.zip) · [Calculation workbook](results/sdss-sky/sdss-summary.xlsx).

The [SDSS/GAMA B0 pilot report](asap-b0-pilot/RAPORT.md) records the oxygen-abundance proxy benchmark and the limits of its transfer between surveys. The report also includes a separate exploratory [replay of 100 lake-water observation orders](asap-b0-pilot/permutacje-jezioro.json). The [interactive knowledge graph](graf-wiedzy.html) opens locally and is also available as [GraphML](graf-wiedzy.graphml). The original report and graph are in Polish.

> Given the cosmological redshift of an observed region, we can constrain the epoch at which its radiation was emitted and probabilistically reconstruct the evolutionary state and plausible formation histories of its nuclear, atomic and chemical populations, conditional on cosmology, local environment, stellar evolution and independent observations.

![Primary redshift-conditioned reconstruction workflow](docs/figures/11-redshift-matter.svg)

The established foundation is cosmic chemical evolution; the new ASAP research target is predictive integration and independent validation, not a claim that redshift alone determines individual atoms or that nuclear laws vary. [Full postulate and benchmark B0](docs/REDSHIFT-MATTER-EVOLUTION.md).

**P0-M — Multidimensional reconstruction:** redshift is the emission-epoch prior; the candidate catalogue spans 12 physical, historical and observational layers (57 quantity families). The next benchmark compares eight initial feature groups and searches for a minimal, domain-specific predictive set with calibrated uncertainty, not a predetermined universal parameter count. [Multidimensional parameter catalogue and selection plan](docs/MATTER-EVOLUTION-PARAMETERS.md).

**P0-F — Multiscale fields and fractal matter:** the exploratory [fractal-field branch](docs/FRACTAL-FIELD.md) extends P0-M and CMAT with scale-dependent mass descriptors, dimensionless field groups and symmetry diagnostics. A bounded 12-variable scan (18,946,048 monomials over mathematical n=3..6) reduces to three independent dimensionless groups within its toy model. All original outputs were reproduced exactly by content; 2,800 synthetic radial cases and 32 further guard assertions do not constitute an astronomical center measurement. [Reproduce the scan](analysis/fractal/README.md).

![Multiscale field and center inference](docs/figures/12-fractal-field.svg)

**B4-F synthetic center benchmark (I-0007/I-0008):** two frozen protocols, 8,000 scenario-trial evaluations (some paired). Local derivative guard failed the 80% sensitivity gate (76/400); a restricted pooled quadratic fit passed the targeted toy gates on fresh seeds (400/400 strong radial, 0/400 each corrected null), but a shared formation-history nuisance produced exactly identical observations and 400/400 acceptance. No physical center is identified. [Full benchmark, failures and next gate](docs/B4F-CENTER-BENCHMARK.md).

![B4-F synthetic method comparison](docs/figures/13-center-benchmark.svg)

The programme studies the **forward problem** (physical laws and environment → nuclear states and populations), the **inverse problem** (material records → clock inference), and the **geometry problem** (independent clocks + expansion and distance observations → constraints on cosmological models). It does not assume that the strongest version of any question is true.

**Read the [complete master research document](docs/MASTER-RESEARCH.md)** for the entire development of the idea, all branches, equations, numerical results, counterexamples, dependencies and next experiments. **[Interactive demonstrator](docs/index.html)** — download or clone and open locally in a browser; [instructions](docs/DEMO.md). GitHub Pages deployment has not been enabled or verified.

| Standing | Result |
|---|---|
| Established controls | Ordinary cosmic chemical evolution, local proper time, ionization-dependent decay, FLRW geometry and material chronometry |
| Restricted nuclear screen | 0/3 selected Q thresholds cross under frozen Coulomb-only linear drift at 8 Gyr (not an exclusion of general H2) |
| Inverse clock | Equal tracer ages admit different cosmic ages; renewing populations can reach stationary mean ages |
| Geometry | Conditional synthetic center inversion works, but an alternative center with formation nuisance produces identical ages |
| Size | Reference particle-horizon radius 46.13 Gly; total spatial extent unknown |
| Computations | 75 earlier model assertions and 81 new B4-F software assertions (exact saved JSON re-execution); 19 demo math/static checks and 14 DOM-stub checks. F1 failed its scientific-method sensitivity gate; no empirical center validation. |
| Missing | Full evaluated-mass atlas, response covariance, astrophysical likelihood, regular LTB/alternative forward solver, independent observations and replication |

## 1 · The hypothesis tree

![H0 through H5, separating standard physics, open conjectures and negative results](docs/figures/02-hypothesis-map.svg)

The null H0 remains standard fixed-coupling physics with known local environmental effects (H1). H2 and H3 test cosmic-epoch and preparation-age dependence separately. H4 reverses the direction: calibrated clocks, standard matter-to-geometry dynamics and an open relational-time or physical-memory conjecture. H5 asks if a specified age field can constrain geometry. [Exact formulations and falsifiers](HYPOTHESIS.md).

## 2 · From nucleus to material clock

![Three clocks and five meanings of stability](docs/figures/03-three-clocks.svg)

A single nuclide has many stability observables: energetics, particle separation, partial decay rates, survival and population abundance. They are not interchangeable. The Re-187 neutral/bare-ion experiment is a positive control for environmental dependence, **not** evidence for cosmic drift.

![Three threshold distances compared with a conditional late-time drift bound](docs/figures/04-stability-screen.svg)

[Physical formulation](docs/PHYSICS.md) · [I-0002](iterations/I-0002.md) · [numerical data](results/screen.json)

## 3 · Reverse the arrow: matter to time

![Different cosmic ages with the same tracer age; stationary population age](docs/figures/06-inverse-time.svg)

A material clock reconstructs an interval only when the rate, formation/reset event and environmental history are calibrated. An average population age can saturate or decrease even as proper time increases. General relativity already couples stress-energy and geometry; an additional coupling to physically encoded history is a separate open conjecture. [Inverse-time formulation](docs/INVERSE-TIME.md) · [I-0003](iterations/I-0003.md).

## 4 · Matter age as a map of space

![FLRW without a preferred center versus a conditional radial residual](docs/figures/07-geometry.svg)

![Synthetic center recovery and alternative-center degeneracy](docs/figures/08-tomography.svg)

The CMAT working module (Cosmic Matter Age Tomography) uses a specified radial residual and independent observations. A standard Big Bang is not a spatial explosion. LTB offers a genuine relativistic family with radial freedom, not evidence that a center exists. I-0004 is a phenomenological Euclidean inverse on a flat reference light cone, not an LTB fit. [Geometry and size formulation](docs/RADIAL-TOMOGRAPHY.md) · [I-0004](iterations/I-0004.md) · [synthetic data](results/tomography.json).

![Reference horizon, Hubble radius, and unknown global extent](docs/figures/09-size.svg)

## 5 · Research ecosystem

![Proposed responsibilities of sibling repositories](docs/figures/10-architecture.svg)

NICEIL and BABE supply nuclear state and history models; SEED and Objectivity supply a candidate dimensionless parameter basis; time-matters and mass-confusion distinguish clock conventions and physical ratios; GERG models observational selection; MATTER tracks provenance; half-life-3 and fate-of-carbon supply downstream chronometry context. ASAP now contains **16 real, commit-pinned Git submodules** under `related/`: 13 documented sibling projects plus NOVA, quasars and time-matters-paradox-studies. Interfaces remain proposed; no runtime integration or joint upstream validation is claimed. [Pinned submodule registry and checkout instructions](docs/SUBMODULES.md) · [Audited project records and blob identifiers](docs/DEPENDENCIES.md).

## 6 · Research record and reproducibility

| Document | Purpose |
|---|---|
| [Master research](docs/MASTER-RESEARCH.md) | Entire conceptual progression, equations, evidence and interpretation |
| [Hypotheses](HYPOTHESIS.md) | H0–H5, nulls and falsification rules |
| [Negative results](docs/NEGATIVE-RESULTS.md) | What failed, what it rules out, what it does not |
| [Observation protocol](docs/OBSERVATION-PROTOCOL.md) | Data design, joint inference, controls and held-out gates |
| [Roadmap](docs/ROADMAP.md) | Branches, next tasks, prerequisites and stop criteria |
| [Agent handoff](docs/AGENT-HANDOFF.md) | Context and executable next-work specification |
| [Glossary](docs/GLOSSARY.md) | State, age, time, horizons, model vocabulary |
| [Submodules](docs/SUBMODULES.md) / [pin manifest](research/submodules.json) | Reproducible sibling checkout and dependency policy |
| [Claims](claims/README.md) / [sources](sources/README.md) | Evidence ledger and reading levels |
| [Figures](docs/figures/README.md) / [demo](docs/DEMO.md) | Visual catalogue, generator, limitations |
| [State manifest](research/state.json) / [changelog](CHANGELOG.md) | Machine-readable status and history |
| [AGENTS.md](AGENTS.md) | Research rules |

| Iteration | Question | Decision |
|---|---|---|
| [I-0001](iterations/I-0001.md) | What would cosmic-age-dependent stability mean? | Separate environment, state, epoch and preparation age |
| [I-0002](iterations/I-0002.md) | Does bounded linear α drift reach three selected thresholds? | No within the frozen surrogate |
| [I-0003](iterations/I-0003.md) | Does matter age uniquely define cosmic age? | No without clock and formation assumptions |
| [I-0004](iterations/I-0004.md) | Does a radial age map identify center or global extent? | Only conditional center recovery; extent unidentifiable without extra physics |
| [I-0005](iterations/I-0005.md) | Is the complete programme internally documented and reproducible? | Consolidation, graphics, demonstrator and audit; no new scientific finding |
| [I-0006](iterations/I-0006.md) | Can multiscale descriptors and radial derivatives extend P0/CMAT? | Bounded scan reproduced; local center inference insufficient |
| [I-0007](iterations/I-0007.md) | Can a local multiscale derivative guard recover a common radial scalar? | Failed sensitivity gate; lookback and shared formation confounders |
| [I-0008](iterations/I-0008.md) | Does a pooled restricted quadratic profile recover the injected signal? | Targeted toy gates passed; physical geometry still nonidentifiable |
| [I-0009](iterations/I-0009.md) | How does population selection affect the SDSS oxygen trend, and does the sky direction repeat? | Selection reverses the trend. The held-out axis interval includes zero. The doublet offset needs an independent wavelength calibration. |
| [I-0010](iterations/I-0010.md) | How does blending ionized gas change an abundance proxy, and which spectroscopic fields should be observed? | Three surveys reproduce the sign. Independent pre-imaging improves allocation. The tested adaptive Hα rule loses to imaging alone. |

Run with Node.js 20+ (no npm packages):

```sh
node analysis/screen.mjs
node analysis/inverse.mjs
node analysis/tomography.mjs
node analysis/fractal/b4f1.mjs
node analysis/fractal/b4f2.mjs
node tools/render-figures.mjs --check
node tools/check.mjs
node tools/check-submodules.mjs
```

[Analysis guide](analysis/README.md). Original exploratory protocols [P-0001](protocols/P-0001.md), [P-0002](protocols/P-0002.md), [P-0003](protocols/P-0003.md) remain in the history. The empirical B0 follow-up calls for an independent survey comparison and wavelength calibration. The nuclear extension requires a pinned mass/decay dataset. B4-F3 calls for a geometry-sensitive joint mock with realistic nuisance. [Research handoff](docs/AGENT-HANDOFF.md).
