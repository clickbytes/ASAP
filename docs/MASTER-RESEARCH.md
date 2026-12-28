# ASAP — complete research compendium

**Status:** exploratory research proposal and reproducible model demonstrations; not a physical theory validated by observations. Consolidation dated 2026-12-09, after I-0001–I-0004. Working name Age-dependent Stability of Atomic Populations. The original owner questions are represented as research questions below, not a verbatim transcript. All equations with speculative inputs are conditional.

![Overview](figures/01-overview.svg)

## Principal postulate P0 — current research priority

> Given the cosmological redshift of an observed region, we can constrain the epoch at which its radiation was emitted and probabilistically reconstruct the evolutionary state and plausible formation histories of its nuclear, atomic and chemical populations, conditional on cosmology, local environment, stellar evolution and independent observations.

![Redshift-conditioned matter evolution](figures/11-redshift-matter.svg)

The target is a conditional probability distribution of populations and histories at the emission epoch, not a unique reconstruction from redshift alone. Existing chemical evolution and mass–metallicity relations supply established motivation; the unified model and predictive improvement must be tested. H0–H5 remain unchanged; H2 is an optional alternative to standard nuclear physics. See [P0 and benchmark B0](REDSHIFT-MATTER-EVOLUTION.md).

## P0-M — parameter and history extension

A redshift-conditioned model must distinguish instantaneous state from the distribution of possible formation, reaction, thermal, stellar and transport histories. The 12-layer, 57-quantity-family [candidate catalogue and minimum-set benchmark](MATTER-EVOLUTION-PARAMETERS.md) expands P0 with explicit variable roles, units, dependencies and controls against target leakage. Eight initial groups are redshift, stellar mass, star-formation history, gas mass, independently available elemental composition, independently available isotope ratios, temperature/density, and transport. The order is a working proposal, not measured importance. B0 seeks a minimal, domain-specific predictive feature set under physical consistency and calibrated uncertainty; it does not assert a universal number of parameters. H0 remains the first model.

## 0. Abstract and executive verdict

The initial question is whether the intrinsic stability of a nuclear state could depend on the age of the Universe. It motivates a conditional atlas of nuclear states, energetics and decay channels as a function of dimensionless physical parameters and local conditions. Reversing the arrow leads to the question whether the history of matter provides an internal clock, or even a physical source of temporal evolution. A further reversal asks whether independent material clocks can be used to reconstruct spatial geometry and test models with a preferred radial center, and, under additional assumptions, global size.

These questions are related but are not equivalent. Chemical evolution and many environmental effects are established. Cosmic drift at fixed local state is unconfirmed. Matter-based dating is known, but a universal mean-age clock is refuted by elementary counterexamples. Standard GR already relates matter to geometry; a new local memory field is speculative. Age gradients can determine a center in certain identifiable profiles, but the existence of a Big Bang does not imply a spatial center, and local ages do not determine global extent. None of the computations below measures cosmic drift, our location relative to a center, or the total size of space.

## 1. How the research question evolved

| Step | Question opened | What it entails | What the answer requires |
|---|---|---|---|
| A | Could stability depend on cosmic age? | Possible change of Q values, widths or lifetimes at fixed physical state | Dimensionless varying parameter, quantified nuclear response, matched environmental control |
| B | Could the periodic table be a time slice? | Conditional nuclear landscape at different epochs | State-resolved atlas, reaction thresholds, response covariance, multiple channels |
| C | Does matter itself age? | Possible proper-time-since-preparation effect, distinct from cosmic drift | Fresh versus aged identical states, mixture and detector nulls |
| D | Can the relationship be reversed? | Matter history as a clock; possibly matter-dependent dynamics | Calibrated internal observable, formation history and physical (not coordinate) distinction |
| E | Is there a universal material clock? | A distributed record of transitions across scales | Monotonicity, uniqueness, readable record and calibrated origin; renewal/reset counterexamples |
| F | Could clocks map the Universe? | Spatial age residual plus distance and redshift information | Joint light-cone geometry and formation model, independent clocks and sky coverage |
| G | If a center existed, could we locate it? | Radial inversion for a specified profile | Nonzero and independently identified curvature, directional data, competing null |
| H | Could we infer total size? | Geometry/topology or physically motivated material boundary | Independent boundary/curvature/topology observations; a local field alone is insufficient |

The questions form a forward–inverse loop, not a chain of logical proofs. A successful answer at one level does not automatically establish the next. The original suggestion of TIME WILL TELL was superseded by the owner's explicit request to develop ASAP. No sibling repository is modified.

![Full hypothesis map](figures/02-hypothesis-map.svg)

## 2. First distinguish known effects from candidate new physics

- **H0:** fixed fundamental parameters, state-resolved nuclear/atomic physics and standard gravity. Formation, destruction, transport, selection and local environmental exposure vary over time.
- **H1:** temperature, charge state, pressure, flux and other conditions affect the observed populations and some rates. A change at different charge states is not a violation of H0.
- **H2:** a measurable dimensionless parameter changes with a dynamical cosmological field, affecting matched-state reaction energies or rate ratios. H2a is an alpha-only homogeneous linear late-time drift; H2b is an O6-inspired electroweak/QCD scale ratio; H2c is a finite family of correlated trajectories; H2d concerns early conditions and must separate standard thermal effects from changing vacuum parameters.
- **H3:** a reproducible preparation-age dependence of the hazard of one specified state beyond known survival laws and mixtures. Old and newly prepared matched nuclei in the same epoch are the critical comparison.
- **H4a:** inference of time from independently calibrated material records (known with assumptions). **H4b:** standard gravitational matter coupling plus a candidate extra history-dependent physical degree of freedom. **H4c:** relational time in which one physical subsystem is a clock for another; only a difference in observable predictions would establish new physics.
- **H5a:** calibrated clocks and geometry constrain redshift-time relations and horizons. **H5b:** a physically specified radial residual may constrain a symmetry center. **H5c:** inference of total extent is conditional on topology or a physical boundary.

The detailed statements and falsifiers are immutable in scope unless a dated research decision changes them. See [HYPOTHESIS](../HYPOTHESIS.md). A broad idea resembling earlier literature is not a discovery. Novelty remains unknown.

## 3. Matter is not one state, and stability is not one number

The word "element" fixes proton count Z, while a nuclide fixes Z and neutron count N. Excited nuclear states, spin/parity, atomic charge and electronic occupations add further distinctions. Use state i = (Z,N,J,parity,E*,charge,electronic configuration), fundamental dimensionless parameters θ and local environment ξ.

A state can be energetically bound against neutron emission but still decay through beta, alpha, fission or another channel. Conversely, an open energetic channel may be extremely slow because of phase space, matrix elements and barriers. Represent stability by the vector of reaction Q values, separation energies, partial widths and survival under a declared history, with population abundances as a separate output.

![Three clocks and stability notions](figures/03-three-clocks.svg)

Three time quantities must never be conflated: cosmological time t_U along the ideal FLRW comoving congruence, proper time τ along the local worldline, and a = τ − τ_preparation for the age of a particular prepared configuration. Cosmic age is a model-dependent coordinate/physical congruence label, not a universal local stopwatch. The preparation event might be nuclear synthesis, a reaction, an excitation, neutralization, a molecule forming, or a radiometric closure event. Indistinguishable particles do not necessarily have readable birth labels.

The standard exponential law at constant rate λ is survival P = exp(−λΔτ). At varying Markov hazard,

$$P_i(\tau_2|\tau_1)=\exp\left[-\int_{\tau_1}^{\tau_2}\lambda_i(u)\,du\right].$$

A population with continuous formation has a convolution of birth rate and survival, plus feeding, transport and environmental transitions. Observed abundance therefore does not uniquely invert to a rate or a cosmic age. Use proper time and conservation in the forward network, then calculate the actual observation operator.

## 4. Physical motivation: changing conditions, not yet changing laws

Ordinary matter evolution already explains why different material populations exist at different epochs. The early hot plasma cools; hadrons appear; primordial nucleosynthesis produces principally hydrogen and helium with light-element traces; neutral atoms form after recombination; stars and compact-object events enrich material in heavier nuclei. This is not a chronological displacement of the nuclear stability landscape at the same local state.

An empirical control is Re-187: the 1996 storage-ring experiment reported a bare-ion half-life 32.9 ± 2.0 years versus the approximately 42 Gyr neutral comparison value. With the quoted values the rate ratio is about 1.28 × 10⁹. Bare Dy-163 also undergoes bound-state beta decay with reported half-life 48 ± 3 days. Charge and available atomic orbitals matter. The earlier neutral/bare examples are genuine evidence that the whole physical state matters, not that cosmic age changes the laws. [S05/S06](../sources/README.md).

![Environmental control and two-clock algebra](figures/05-environment-and-clocks.svg)

This motivates screening charge-state exposure as a major chronometry nuisance: in a simple prescribed two-rate model even a small fraction of time at the higher rate changes integrated hazard. The demonstration in I-0002 is not a stellar ionization model; ionization duty cycle, nuclear reactions, production, transport and temperature need physical modeling.

## 5. Forward hypothesis: a conditional stability atlas

The proposed state function is L(Z,N,state;θ(φ(x)),ξ), where θ is a dimensionless parameter vector and φ is a hypothetical local dynamical field. The atlas records a measured anchor, response kernel, covariance, time and spatial dependence, environment, state and channel. It is not a table of invented future elements.

A physically meaningful candidate can use α, light-quark mass ratios to Λ_QCD, electron-to-QCD scale ratio, isospin-breaking quark mass difference, and v/Λ_QCD. They are not all independent under fixed Yukawas. SEED's programme of dimensionless relations and Objectivity O6 motivate this basis, not a measurement of its drift. Renormalization-group running with energy scale is not evolution with cosmic time.

A scalar candidate, not an adopted Lagrangian, can obey a homogeneous equation of the form

$$\ddot\phi+3H\dot\phi+\partial_\phi V_{\mathrm{eff}}=0,\qquad
\Delta\ln\theta_j=d_j(\phi-\phi_0)/M.$$

A full model must specify the potential, operator matching, scalar stress-energy, local coupling, initial conditions, fifth-force and equivalence-principle constraints. The overall scale of every mass/clock cannot be observed by dimensionless ratios if it changes uniformly. A common shift of all dimensional units is not H2 evidence. The hypothesis is only falsifiable for finite, constrained trajectories and response coefficients.

For nuclear binding use measured masses and response calculations. BABE I-0014 fit a five-term liquid-drop model to 2,484 experimental nuclei with A≥16, RMS 3.313 MeV. NICEIL I005 found 342/7,485 single-particle separation classification disagreements between FRDM2012 and HFB-24 and 149/7,156 for two-particle masks. The apparent location of a boundary is sensitive to model uncertainty. Neither result is evidence of time dependence; both are warnings about precision. See [dependency audit](DEPENDENCIES.md).

For fixed A in the simplified model the Coulomb term is E_C = a_C Z(Z−1)/A^(1/3). Anchor today's reaction energy at its measured Q₀ and use a local response,

$$Q_c(\theta)\approx Q_{c0}+\sum_j K_{cj}\Delta\ln\theta_j.$$

For the illustrative Coulomb-only response, K_beta− = −2a_C Z/A^(1/3) and K_EC = +2a_C(Z−1)/A^(1/3) for the parent charge Z. Use a consistent atomic or nuclear mass convention, including electron mass and binding, excited state and channel-specific conditions. The Ho-163 parent has Z=67 and daughter Z=66. The In-115 example concerns a rare excited-state branch, not the whole isotope. The derivative of the excitation, nucleon self-energy, nuclear deformation and correlated coupling changes are missing from the toy. A positive total Q is not enough to determine a rate or each EC orbital threshold. Rate sensitivity must include appropriate weak or tunneling physics rather than use a universal Q⁵ law.

## 6. I-0002: first numerical negative result

Use the dated Lange et al. optical-clock constraint b = (1.0 ± 1.1) × 10⁻¹⁸ yr⁻¹ for fractional α drift. Under the frozen linear model, the adopted 1.96σ interval corresponds to an absolute envelope 2.5248 × 10⁻⁸ at 8 Gyr lookback. The conditional Oklo reconstruction does not further restrict that interval in this calculation. The clock interval is extrapolated, not an independent measurement at 8 Gyr. Quasar, BBN, meteoritic and equivalence-principle constraints probe different functions of physical parameters and are not combined into a joint fit here.

| Channel | Dated measured Q | Signed toy threshold Δα/α | Max absolute ΔQ under envelope | Verdict |
|---|---:|---:|---:|---|
| In-115 → Sn-115* | 147 ± 10 eV | +10.49556 ppm | 0.35362 eV | no crossing |
| Re-187 → Os-187 | 2470.9 ± 1.3 eV | +135.53755 ppm | 0.46028 eV | no crossing |
| Ho-163 → Dy-163 (total EC Q) | 2863.2 ± 0.6 eV | −170.48604 ppm | 0.42402 eV | no crossing |

![Restricted screen](figures/04-stability-screen.svg)

The signed bound is approximately [−0.025248,+0.009248] ppm at the adopted past epoch. All three Q anchors stay positive in this particular surrogate even with the stated individual anchor uncertainty intervals. This is **0/3**, not 0/all nuclides. The large separation between toy thresholds and the frozen bound motivates precision rate studies and independent response calculations rather than exaggerated claims about changing elements. Additional smooth mass-parabola diagnostic: 235 mass numbers A=16…250, maximum continuous optimum Z shift 5.69 × 10⁻⁷, zero changes of rounded optimum. Pairing/shells and real state responses are omitted. No universal nuclear exclusion follows.

The source anchors S05–S11 were rechecked during consolidation against primary abstracts or the Ho Q discussion. Results remain conditional on a frozen derivative and dated input anchors, not the latest evaluated mass table. Full nuclear response covariance remains a blocker.

## 7. Reverse direction: the history of matter as a clock

The owner proposed reversing the causal arrow. There are three distinguishable interpretations.

**Operational:** material records can date elapsed intervals. Radioisotope ratios, stellar ages, accumulated phase, cooling or other calibrated records can constrain an age. If the formation time and geometry are known, they can constrain cosmic age. Cosmological chronometry is an established method.

**Dynamical:** stress-energy and geometry are already coupled in GR; given an expansion history and boundary conditions, the age follows from the Friedmann evolution. An extra effect of the history of matter at fixed ordinary state would need a local, readable physical memory degree of freedom, with its own energy, equation, covariant coupling and predictions. The age of a population as bookkeeping is not automatically a fundamental source term. This is unproven.

**Foundational:** correlations between a clock subsystem and other observables can describe relational dynamics. Page–Wootters and Brown–Kuchař are prior art. A monotone reparameterization of the same solution does not change predictions; a clock must have a useful domain, origin, resolution and rate. No new theory of time is derived by replacing t with a function of matter.

For a closed population at constant known λ, A=−ln(S)/λ. Unknown λ gives a rate-duration degeneracy: (A,λ) and (kA,λ/k) have the same survival. For two chronometers with distinct known responses to a common integrated perturbation, a toy system y_i=T+K_i J can identify T and J when K_1≠K_2. Equal K makes the inverse rank-deficient. Even this does not remove unknown formation epoch, feeding, production or calibration. The real observation model must be richer.

### 7.1 The universal age-clock idea fails without restrictions

Use age-structured renewal at constant birth b and loss λ in a homogeneous comoving parcel:

$$\partial_\tau f+\partial_a f=-\lambda f,\qquad f(0,\tau)=b.$$

The count N and age moment M satisfy Ṅ=b−λN and Ṁ=N−λM. Consequently ā̇=1−b ā/N. The population average may decrease when newly prepared material enters. Stationary age distribution f=b exp(−λa) has mean 1/λ, even if the system continues indefinitely. For finite duration T from an empty population, ā=1/λ−T/[exp(λT)−1]; at λ=0, ā=T/2. A mixture of exponential decay populations also produces an apparent changing hazard: the time derivative of its weighted hazard is minus the weighted variance of rates. Such a signal does not establish aging of a single state.

I-0003 computes three example expansion histories with identical 4.6 Gyr tracer ages, but different tracer formation epochs. Reference H0=67.4 km s⁻¹ Mpc⁻¹, illustrative models, radiation omitted here.

| Model | Cosmic age (Gyr) | Tracer formation epoch (Gyr) |
|---|---:|---:|
| Flat matter-only | 9.67154 | 5.07154 |
| Flat matter + Λ | 13.79623 | 9.19623 |
| Flat matter + dark energy w=−0.5 | 12.38949 | 7.78949 |

![Inverse counterexamples](figures/06-inverse-time.svg)

The second and third models have the same current H0 and matter density fraction but different expansion histories. They are not all fits to real observations. The same observed survival at 4.6 Gyr and hazard 0.1/Gyr can also be generated at 9.2 Gyr and half the hazard. A stationary population with hazard 0.5/Gyr tends to mean age 2 Gyr. A cohort of age 8 Gyr diluted by nine equal-count newborn cohorts has mean age 0.8 Gyr. Unknown initial abundance ratio and changing formation selection introduce independent degeneracies.

Decision: reject the universal age-equals-mean-matter-age assertion and unspecified tracer-age-only inversion. Retain calibrated multi-clock inference and the open relational-time/local memory branches. A physical memory proposal must distinguish two accessible states or histories in a way that changes a dimensionless observable; a history label on otherwise indistinguishable states is not enough.

## 8. Geometry: matter as a distributed set of cosmological clocks

The owner's third question was whether a material age record could reveal a preferred center and size of the Universe. The crucial correction is that standard FLRW describes spatial expansion, not matter ejected from a point into preexisting space. The Big Bang is an early-time boundary in the model. There is no preferred spatial center. A finite closed spatial manifold need not have an edge or center. The observable horizon is centered on each observer by definition.

Even a separate ballistic model with a physical launch point and simultaneous launch gives identical preparation ages for every tracer; v_i−v_obs=(x_i−x_obs)/T. It shows that aging and a common origin do not imply a spatial gradient. To locate a center we need an independent observable whose value varies with position.

A relativistic candidate family is Lemaître–Tolman–Bondi dust with mass M(r), curvature/energy E(r) and bang-time t_B(r). Local dust age on synchronous slices is t−t_B(r); a varying bang-time produces different formal ages. Constant bang-time can still coexist with radial inhomogeneity. A radial symmetry center is not necessarily a site of explosion, and LTB does not imply a finite boundary. Nonconstant bang time can introduce decaying modes, regularity and shell-crossing problems. Prior CMB, kSZ, SNe and H0 analyses strongly constrain simple giant-void alternatives to dark energy (S31). The proposed toy must not be presented as a solution of Einstein's equations.

![Two geometrical interpretations](figures/07-geometry.svg)

### 8.1 Light-cone correction

We observe emission events, not a simultaneous 3D slice. In a flat FLRW reference,

$$L(z)=\int_0^z\frac{dz'}{(1+z')H(z')},\qquad
\chi(z)=c\int_0^z\frac{dz'}{H(z')}.$$

A measured age reflects the local elapsed proper time since formation, evaluated at that emission event. Observed ages may differ simply because of lookback, population formation delay, metallicity, environment, stellar model, calibration or selection. In an alternative geometry use that model's null geodesics and age observation function; correcting everything with FLRW and then claiming to independently confirm or reject it is circular.

Differential ages of well-selected passively evolving galaxies constrain H(z) under the cosmic chronometer assumptions. A formation-time trend t_f(z) changes the result: if A(z)=t(z)−t_f(z), the naive estimate is H_obs=H/[1+(1+z)H dt_f/dz]. A synthetic case in I-0003 gives 9.09% low bias. Nuclear U/Th ratios provide another possible clock but depend on initial production and decay-chain feeding. A chemical age is not a direct map of the local bang-time function.

## 9. CMAT: Cosmic Matter Age Tomography (working module name)

CMAT belongs to ASAP; it is not a separate repository or validated instrument. At an equal reference epoch, assume a quadratic residual in a Euclidean coordinate patch centered on the observer:

$$A(\mathbf x)=A_c-\beta|\mathbf x-\mathbf C|^2
=A_0-\beta|\mathbf x|^2+\mathbf g\cdot\mathbf x,$$

with D=|C|, A₀=A_c−βD² and g=2βC. For β>0 the candidate center is older in this illustrative profile. At shell distance χ from the observer, the monopole is A₀−βχ², and the maximum difference between opposite directions is 4βDχ. If the curvature β and dipole vector g are separately identifiable, C=g/(2β). If β=0, there is no such inversion. A dipole alone determines only βC, not D. More general radial profiles require their own gradient/curvature and nuisance analysis.

I-0004 injected C=(3,4,0) Gly, β=0.005 Gyr/Gly², center tracer age 13.125 Gyr, sampled six axial directions on three shells (18 observations). The reference geometry includes radiation; the tracer ages and gradients are invented.

| Shell χ | Reference z | Lookback | Opposite direction age difference after ideal correction |
|---:|---:|---:|---:|
| 1 Gly | 0.07011 | 0.96669 Gyr | 0.100 Gyr |
| 3 Gly | 0.21841 | 2.71850 Gyr | 0.300 Gyr |
| 5 Gly | 0.38010 | 4.26134 Gyr | 0.500 Gyr |

The noiseless inverse returns the exact injected center, D=5 Gly. In 2,000 fixed-seed synthetic trials with 20 tracers per direction per shell and independent Gaussian 0.1 Gyr per-tracer error (mean draws), median D=5.03028 Gly and central 95% sample interval 4.03284–6.50270 Gly. The assumed profile, geometry, correction and formation histories are known in this test, so it is only a power demonstration. Real systematic correlations and population uncertainty could dominate. The reported interval is not a measured confidence bound on our position.

![Synthetic radial inversion](figures/08-tomography.svg)

**The stronger negative control:** choose β'=β/2 and C'=2C, D'=10 Gly, and adjust the isotropic formation correction and intercept. This reproduces the same observations to floating-point rounding (~5.33×10⁻¹⁵ Gyr). Thus a second plausible distance is algebraically indistinguishable under an unknown isotropic age term. A null homogeneous field after correct lookback subtraction has β=0 and no identifiable center. Uncorrected lookback alone gives radial monopole curvature even without a real gradient. An independently calibrated clock plus a second clock with different response and independent geometry information are needed; simply accumulating more measurements of the same confounded quantity does not solve the inverse.

To advance CMAT, build a mock catalog, recover the injected null and alternative models under correlated formation/metallicity nuisances, then implement a regular relativistic forward solver. Compare against FLRW and alternatives jointly using independent age, distance, redshift, CMB, kSZ, BAO and SNe data. A preferred center cannot be concluded from a dipole selected after inspecting the sky. Preregister a held-out region/redshift bin and estimate false positive rates.

## 10. Horizon versus the total size of the Universe

Given a model expansion history, the age and present comoving particle horizon differ:

$$t_0=\int_0^1\frac{da}{aH(a)},\qquad
\chi_p=c\int_0^1\frac{da}{a^2 H(a)},\qquad
R_H=c/H_0.$$

Here a denotes cosmological scale factor, not preparation age. With illustrative flat reference H0=67.4 km s⁻¹ Mpc⁻¹, Ω_m=0.315, Ω_r=0.000092 and Ω_Λ=1−Ω_m−Ω_r, the saved quadrature gives age 13.79069 Gyr, Hubble radius 14.50730 Gly, present particle horizon 46.13326 Gly and diameter 92.26652 Gly. Different cosmological parameters and assumptions change these values; they are not updated observational estimates. I-0003's dust+Λ age differs slightly because radiation was omitted there.

![Cosmological distance definitions](figures/09-size.svg)

These values do not determine the size of all space. Flat space may be infinite or finite with nontrivial topology. A curved closed space can be finite without a boundary; its curvature radius only translates to volume after a topology is specified. Topology constraints are model-specific. A hypothetical material front in nonexpanding flat space could have R=v(t−t_B0)=D+vT(D) only if a common launch, constant known propagation speed, formation relation and boundary had been established independently. This is not standard cosmological expansion. Changing a hypothetical outer truncation from 20 to 40 Gly while keeping the same local residual produces the same sampled ages; these are not two solved GR spacetimes, but a clear demonstration of the missing boundary assumption.

There is currently no physical center or edge measured by ASAP. Finding a symmetry center, if ever warranted, would still not by itself determine global size.

## 11. The joint forward/inverse research architecture

![Proposed sibling interfaces](figures/10-architecture.svg)

- SEED: dimensionless input basis and disciplined out-of-sample tests. No seed or cosmic drift is assumed.
- SPECIAL-THEORY-OF-OBJECTIVITY: O6 candidate v/Λ_QCD and differential clock/equivalence-principle tests. Not empirical support.
- NICEIL: state/channel and mass-response landscape; BABE: conservation-constrained formation and reaction histories. Mass models are imperfect and correlated.
- time-matters: proper and relational clock definitions; mass-confusion: composition-dependent scale and neutron lifetime comparisons. Avoid duplicating foundational theory work.
- MATTER: units, context, state, source genealogy and independent data. Its NICEIL case illustrates why multiple mass fits may share training measurements.
- GERG: observation windows, selection, redshift-distance geometry and uncertainty-aware reconstruction. It can supply methods rather than an assumed astronomical catalogue.
- half-life-3 and fate-of-carbon: radiocarbon and provenance controls. A different rate or isotope composition is not evidence of abiogenesis or life.
- FORMULA-OF-LIFE: population balance analogy; dessert: possible high-energy matching context. Neither supplies validation of H2.
- TIME WILL TELL: previously inspected draft, not the destination; ASAP is the owner-selected repo.

Use [DEPENDENCIES](DEPENDENCIES.md) for audited blob identifiers. The 16 direct references are pinned as Git submodules; see [SUBMODULES](SUBMODULES.md) for precise commits and nested dependency policy. Interfaces remain proposed; external datasets are not ingested. A shared forward network can provide expected data for all branches, but each must retain distinct calibration and held-out observables.

## 12. What observations could distinguish the hypotheses?

Clocks compare dimensionless frequency or rate ratios; different response vectors help identify a coupling. Oklo probes nuclear resonance sensitivity at a past epoch with reactor-model nuisance. Meteorites constrain integrated rate and closure ages, not just endpoint drift. Quasar absorption constrains α at redshift with instrument and isotope/velocity systematics. BBN constrains early yields and expansion, and CMB constrains geometry/recombination. Equivalence-principle tests constrain candidate matter-dependent forces; they are not direct endpoint drift measurements. Nuclear clock Th-229, low-Q states, light nuclei and r-process clocks motivate candidates but are not confirmed age-sensitive isotopes.

For H3, match old and freshly prepared states at one cosmic epoch and one environment, control isomer populations, detector drift, feeding and mixtures, compare with standard quantum survival predictions. For H4, fit multiple independent chronometers with formation histories and explicit rank/uncertainty analysis. For H5, observe matched sky samples and compare directional residuals under full null light-cone and selection models. Use independent cosmological observations to avoid circularity. See [OBSERVATION-PROTOCOL](OBSERVATION-PROTOCOL.md).

## 13. If a candidate survived testing

Conditional implications, not predictions or discoveries: a nuclear-response atlas could become epoch dependent; stellar yields, chronometry and carbon/oxygen formation might need revised histories; multiple clocks might constrain dimensionless scalar dynamics; independent matter ages could refine cosmological inference or constrain radial inhomogeneity. A physical memory operator, if consistently defined, might extend matter/geometry dynamics. None implies a new interaction or a center without independent confirmation. The limited negative results already show the cost of unconstrained inference.

## 14. Status and next decision

I-0001 formulated the competing hypotheses; I-0002 produced the restricted negative nuclear screen; I-0003 gave inverse-time counterexamples; I-0004 produced a conditional center inversion and degeneracy plus horizon calculation. The three numerical scripts were re-executed with 28+24+23=75 assertions and exact agreement with saved JSON during consolidation. The interactive page has additional 19 pure-model/static checks and 14 wiring checks against a minimal DOM stub, not browser validation. Ten generated figures pass tag-balance and basic metadata checks; no screenshot or professional visual QA was performed. No full nuclear atlas, physical LTB solver, empirical fit, independently replicated experiment or full-text systematic review exists here yet.

The next high-value task is [Q-0003](ROADMAP.md): pin an evaluated mass and state/decay dataset, validate present thresholds, then build response/covariance and a joint multi-clock mock-catalog benchmark. Do not treat successful synthetic inversion as a measurement. See [negative results](NEGATIVE-RESULTS.md), [roadmap](ROADMAP.md), [agent handoff](AGENT-HANDOFF.md), [source registry](../sources/README.md) and [analysis guide](../analysis/README.md).

**Research question after consolidation:** can independent, physically calibrated material records constrain time, state-dependent stability and geometry without reusing the cosmological model as the evidence that is supposed to test it?

### Infrastructure addendum (after I-0005)

NOVA, quasars and time-matters-paradox-studies are additional direct references discovered through MATTER, Objectivity and time-matters upstream declarations. The reference graph is not a scientific evidence graph or an implemented runtime dependency graph. Preserve parent-specific nested pins and the earlier source audit; no scientific status changes merely because a repository was pinned.

## I-0006 — multiscale field extension P0-F / H6

The owner proposed matter-generated exterior fields and fractal-scale relationships. The imported bounded 12-variable monomial scan, repeated for mathematical spatial n=3..6, tested 18,946,048 products; 40,290 are dimensionless and 2,382 are identities. All reduce within the model to powers of compactness, Hr/c and HT. D=n-1 gives constant inward acceleration magnitude under spherical Newtonian assumptions, not cosmological expansion. A generalized radial scalar gradient/Hessian inverse passes 2,800 exact-profile synthetic cases; a new 32-assertion guard demonstrates false-center and one-point derivative degeneracy. Prior art includes field-fractal cosmology, tracer homogeneity and backreaction. The extension adds nine linked multiscale descriptors, not independent fundamental variables; standard n=3 P0 and H0 remain primary. See [complete formulation](FRACTAL-FIELD.md), [I-0006](../iterations/I-0006.md), and [reproduction](../analysis/fractal/README.md). No real-data fit or actual center measurement.

The [2026-12-28 investigation](SESSION-2026-12-28.md) updates the earlier status and next decisions. Its [living flow](SIX-HOUR-RESEARCH-FLOW.md) links the accepted calibration results, failed transport and detectability gates, and independently testable next dependencies for each branch. The base postulate and its interpretation remain those defined in [P0](REDSHIFT-MATTER-EVOLUTION.md).

## I-0007/I-0008 — synthetic center benchmarks

Two frozen protocols compare a local multiscale derivative guard with a pooled restricted quadratic estimator on fresh seeds, 400 trials per label, ten labels per method. The former failed R1 sensitivity (76/400 vs required 80%); the latter accepted 400/400 strong radial and weak quadratic cases, rejected corrected nulls and nonquadratic cases, but accepted paired shared formation nuisance exactly as the radial signal. Uncorrected lookback passed the first guard 400/400. This shows a fitted radial age profile is not evidence of a cosmic center, even across two fields if they share formation history. 81 software assertions, exact saved JSON re-execution. [Full method and result comparison](B4F-CENTER-BENCHMARK.md). Next independent geometry-sensitive joint model; no empirical discovery, covariant radial dynamics, or physical center/size claim. The concurrently imported B0 pilot remains a separate branch of evidence; it was not re-audited here.

## I-0009 — SDSS galaxy populations and spectral line spacing

The subsequent [I-0010 study of resolved gas and observing decisions](../iterations/I-0010.md) uses three spectroscopic surveys and independent broadband images. It measures how unresolved line mixing can bias an abundance proxy and quantifies the benefit of pre-imaging for choosing fields. The [RL research tree](RL-RESEARCH-TREE.md) organizes related experiments and their decision rules.

The [review of information distortion](INFORMATION-DISTORTION.md) relates this measurement to the rest of ASAP. It identifies where a calibration, aperture, selection or reconstruction can change the inferred result, how to measure that change, and where physical evolution or non-identifiability calls for a different explanation.

In 143,414 galaxies, the far-minus-near gas oxygen contrast is +0.08709 dex in the full selected catalogue, −0.02644 dex among classes present in every shell and −0.04896 dex after equalizing the class mixture across shells. An axis fitted on nearby galaxies gave a higher-redshift interval spanning zero. A separate fit of 141 accepted [O III] doublets found a mean relative spacing offset of −1,875 ppm, with instrument calibration unresolved. The [observational report](../iterations/I-0009.md) includes all four shells, controls, the earlier synthetic sphere, the observed sky map and the complete replay.

## 2026-12-28 adaptive research checkpoint

The [session report](SESSION-FINDINGS.md) derives the closed-cohort calculation, compares galaxy forecast scores and uncertainty, traces masked line prediction through the two JADES fields, and reconstructs the Kepler paired counts. It also distinguishes geometry design tests from observed outcomes. The [experiment register](SESSION-REGISTER.md) and [input and change archive](SESSION-ARCHIVE.md) cover every iteration, protocol, analysis file, result and input record added during the session.

The six-hour programme moved from asking for a unique correction of cosmic time to three measurable dependencies. Geometry is constrained through its photon and electron observation operators, with free calibration and matter-history terms. Galaxy chemistry is forecast through a specified emission epoch, native population lineage and an explicit observation operator. Local analogy is assessed by repeatability and survey coverage before considering a planet-selection outcome. The [session flow](SIX-HOUR-RESEARCH-FLOW.md#final-decision-queue) and [time-stamped log](SESSION-2026-12-28.md) connect each test to a frozen protocol, actual sample support, result and next decision.

## 2026-12-28 · Stress tests of the headline results (I-0133 to I-0141)

These iterations reuse development data or covariates. Only P-0144 was preregistered, and none is an independent validation. No status of H0–H6 changes. The [session record](SESSION-2026-12-28-STRESS.md) gives the method, reviews, errors and checks; [next steps](NEXT-STEPS.md) gives the open work.

* **SDSS population contrast.** The O3N2 sign survives 54 rebinned and re-cut variants. N2 gives a third of the size, and a selection-robust N2 estimand does not determine the sign ([I-0133](../iterations/I-0133.md)). In matched MaNGA galaxies a larger aperture alone accounts for 0.39 [0.28, 0.54] of it, read as undetermined under the preregistered rule ([P-0144](../protocols/P-0144.md), [I-0141](../iterations/I-0141.md); exploratory predecessor [I-0137](../iterations/I-0137.md)).
* **Independent surveys.** GAMA DR4 cannot support the near-versus-far comparison ([I-0134](../iterations/I-0134.md)). DESI DR1 passes a covariate-only gate ([I-0138](../iterations/I-0138.md)); no DESI line value was read and the [first design](../protocols/P-0143.md) was rejected.
* **Gas mixing and field choice.** The negative mixing difference belongs to O3N2; with N2 it is positive by construction ([I-0136](../iterations/I-0136.md)). The field-selection comparator can be worse than uniform choice ([I-0135](../iterations/I-0135.md)).
* **Line spacing and calibration.** The [O III] offset depends on the analysis and is not evidence about α ([I-0139](../iterations/I-0139.md)). The same-exposure calibration is one constant offset ([I-0140](../iterations/I-0140.md)).

