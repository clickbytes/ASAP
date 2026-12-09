# Inverse direction: can cosmic age be determined by matter?

Owner's proposed reversal, 2026-12-09. Candidate branches H4a–H4c; neither emergence of time nor a new backreaction is established. I-0003 follows [P-0002](../protocols/P-0002.md). Keep the original forward H2 and the inverse branches distinct.

## 1. Three meanings of the reversal

**H4a — inference (known in principle):** infer elapsed proper time from matter records, such as isotope ratios, stellar ages, phase accumulation or cooling. Infer the FLRW epoch only with formation boundary conditions and a relation between local and cosmological time. Radioactive clocks date a formation/reset/separation event, not the origin of the Universe automatically. The oldest well-modeled objects can supply a lower bound (with cosmology, worldline and formation assumptions). A fitted cosmological age and a nuclear age must not be used to calibrate one another and then called independent evidence.

**H4b — dynamics (GR already couples matter and geometry):** in units c=1 and with rho an energy density, the Friedmann equation is H²=8 pi G rho_total/3 - k/a_scale² (Lambda included as vacuum energy). The age from the specified big-bang boundary is t(a_scale)=integral da_scale/(a_scale H). Energy density, pressure, expansion history and boundary conditions determine this age in the model. Standard GR does not contain a separate source equal to the arithmetic average age of atoms. Two states with the same present nuclear age distribution can have different pressure histories and ages. A new age-specific gravitational coupling needs a physically measurable local memory variable, a covariant action and independent observables.

**H4c — foundational relational time (open):** model dynamics as correlations between an internal matter clock C and other observables O(C), not relative to an external universal stopwatch. Page and Wootters (1983) and Brown and Kuchar (1995) provide explicit precedents, not a proof of this project's hypothesis. A reparameterization alone changes no physical predictions. The new proposal is to find whether a distributed nuclear/chemical record can be a usable relational clock over a specified domain, and whether a further physical feedback predicts anything absent from GR and fixed-coupling physics.

## 2. What is the age of matter?

Possible definitions are incompatible unless the formation event is specified:
- age of conserved baryon-number carriers, not individually identifiable quantum particles;
- time since nucleus synthesis or last reaction;
- time since preparation of an internal state;
- time since an atom last became neutral;
- time since a molecular or structural configuration formed.

Indistinguishable particles do not generally retain a readable identity or birth timestamp. An isolated stable nucleus in the same quantum state need not have an observable age tag. Its origin can be reconstructed from correlated records or population ratios, not from its identity Z,N alone. Transforming nuclei in stars resets nuclear formation age but does not reset cosmic time. Matter existing before neutral atoms formed rules out neutral atoms as a clock across every epoch.

Define a tracer class i and f_i(x,a,tau) = number density per proper preparation-age a. In a comoving homogeneous parcel (use comoving counts, or include expansion dilution for physical density), a simple transport model with reset-at-formation and age-independent constant loss is

  partial_tau f + partial_a f = -lambda f, f(0,tau)=b(tau).
  N = integral_0^infty f da, M = integral_0^infty a f da.
  N_dot = b-lambda N, M_dot=N-lambda M.
  mean_age_dot = 1 - b mean_age/N.

This shows directly why mean age is not a universal clock: adding newborn material can decrease it. For constant b and lambda>0, the stationary f=b exp(-lambda a) has mean age 1/lambda, regardless of how long the stationary process has run. With a finite start and no initial population, mean age = 1/lambda - T/(exp(lambda T)-1), approaching the same saturation. For multiple classes, weight by a declared number, mass, or conserved quantity; changing weights changes the clock. In covariant transport use the tracer four-velocity, expansion, proper-time aging and local collision/source terms. A global average also requires a hypersurface and measure, not a gauge-free observable.

## 3. Identifiability: the clock is a record, not necessarily a cause

For a closed coeval population with known constant hazard, survival S=exp(-lambda A) gives A=-ln(S)/lambda. If lambda is unknown, the same S results from (A,lambda) and (k A,lambda/k). If the formation epoch t_f is unknown, any t_U>=A can correspond to the same tracer age by choosing t_f=t_U-A. For abundance ratios use R=R0 exp[-(lambda_A-lambda_B)A]; unknown production ratio R0 is another degeneracy. Decay-chain feeding, transport, selection and time-dependent rates add nuisance parameters. If each clock has known sensitivity K_i, a common rate perturbation can be separated from elapsed duration only if the response matrix has sufficient rank and the formation assumptions are controlled (I-0002). A coeval independently calibrated ensemble, including independent non-nuclear clocks, is the useful case.

In FLRW the observed differential age of passively evolving, coeval galaxies gives H(z)=-1/[(1+z) dt/dz]; this is the cosmic chronometer technique (S24). With observed tracer age A(z)=t(z)-t_f(z), the naive estimate is H_obs=H/[1+(1+z)H dt_f/dz]. Formation evolution and varying microphysics can bias it. Reconstruct H(z) using matched selection, independent stellar-population models and CMB/BAO/supernova comparisons; no direct measurement of age from a single redshift.

## 4. Relational clock requirements

Let C be a physically readable scalar or an internal clock subsystem. Along a chosen solution it must be monotone on its valid interval and have a calibrated origin and rate. If dC/dt>0, dO/dC=(dO/dt)/(dC/dt); this is a coordinate change, not new dynamics. A periodic, saturated or resetting C fails as a global clock, though it may work locally. Entropy is not automatically a unique time: equilibrium, coarse graining, local entropy decreases, cosmological horizons and observer dependence matter. Quantum relational clocks also have finite resolution, backreaction and conditional-state subtleties. A timeless constrained theory requires genuine observables and a consistent quantization, not just replacing a symbol.

The question of whether an external time exists is distinct from predicting a different cosmic age. To claim new physics, demonstrate a difference between two dimensionless observables at the same physical states where standard GR/QFT predict equality. Changing units or every clock equally is insufficient.

## 5. Strong feedback candidate, deliberately not adopted

Original direction: theta(phi) -> reaction kernels -> nuclear/chemical records. Inverse direction: matter records -> inference of t_U and theta. Potential dynamic feedback: matter local invariant operator O_m -> phi -> theta -> changed matter evolution and stress-energy. Standard matter-scalar coupling already exists in many theories; novelty unknown. A macroscopic bookkeeping variable age is not itself a fundamental operator. Candidate O_m must distinguish equal current local configurations with differing accessible history records, and must have physical degrees of freedom carrying that memory.

A schematic effective action S=integral sqrt(-g)[M_Pl² R/2 - (partial phi)²/2 - V(phi) + L_m(g,psi,theta(phi))] d⁴x yields a source in the scalar equation from the variation of L_m, and total covariant stress-energy conservation. A coupling to an actual local material memory field would need an extra Lagrangian term with its own energy, equation of motion, stability, causal propagation and dimensions. No arbitrary global-age term is authorized. Integrating out a memory field could create history-dependent effective dynamics, but any such kernel must be causal and constrained by observations. Do not equate history-dependent ordinary reaction networks with modified gravity.

A future H4b extension must recover GR when its coupling is zero, respect local conservation and test EEP, clocks, BBN, CMB, galaxy chronometers, gravitational data and structure growth. H4c may be purely interpretative unless it supplies different conditional probabilities or operational predictions. Keep these alternatives separate.

## 6. Concrete negative results and viable scope

[I-0003](../iterations/I-0003.md) shows with standard synthetic models that the same tracer age does not determine cosmic age without formation history or expansion model; even same H0 and current matter density can give different cosmic ages for different dark-energy histories. A steady population's average age can be time independent. Therefore a universal formula t_U=mean_age_of_matter or t_U=F(tracer ages alone), without further conditions, fails. This does not refute relational time generally or all physically specified matter-clock models.

Viable research: reconstruct **intervals** using calibrated independent material records, then test whether residuals across independent clocks, redshifts and matched states require a varying coupling or additional memory field. Infer jointly rather than use cosmic age to fit decay then use the same decay to prove cosmic age.

## 7. Implementation interfaces

NICEIL: state-specific reaction and decay kernels; BABE: populations and formation/reset history; MATTER: provenance and context; GERG: observation operators and selection; SEED/OBJECTIVITY: dimensional invariants and dynamical candidate couplings; time-matters: proper and relational clock definitions; half-life-3: dating controls. ASAP owns the joint inference and counterexamples. Use pinned APIs and data releases when implemented. No new submodule dependency is assumed.

## 8. Next experiment

Build a mock catalog with multiple formation epochs and three clocks, simulate H0 under independently varied formation and ionization histories, hide one independent clock, and test whether a fitted H2/H4 parameter improves held-out predictions over a flexible but physically bounded H0. Report rank, parameter covariance, recovery power and false positive rate. Follow with real AME/NUBASE and stellar ages only after physical response and observation models are validated. Test a genuine local memory operator only if it can be specified without relying on an unobservable global timestamp.
