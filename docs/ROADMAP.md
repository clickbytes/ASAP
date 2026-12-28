# Research graph and decision gates

**After [I-0141](../iterations/I-0141.md).** Before extending the SDSS contrast, separate the aperture effect from seeing, then register a DESI DR1 test that can return either answer at a 0.01 dex effect. Treat the gas-mixing sign as specific to O3N2, and include uniform choice at equal cost in any new field-selection protocol. See [next steps](NEXT-STEPS.md).

**After [I-0132](../iterations/I-0132.md).** The [six-direction review](ROUND2-ASSESSMENT.md) prioritizes a matched GAMA transfer audit. First remove or account for overlapping SDSS objects, align apertures and group definitions, and assess support without reading target outcomes. If support is adequate, commit a prediction and a failure criterion before testing. Otherwise document what cannot be compared. For sky tests, verify the background fit against redshift-only controls before spending computation on denser angular grids.

The [first six-direction review](../iterations/I-0128.md) identifies a sensitivity ceiling for the local multiscale estimator and tests how much two forecast comparisons depend on sample composition. The next observational dependency is compatible external-field coverage, alongside group membership and survey completeness for B0.

The [six research flows](DISTORTION-FLOWS.md) organize proposed work after I-0127. Start by checking measurement transfer and the support for a comparison of galaxy environments. Develop clock and gravity controls in parallel before interpreting sky patterns across scales.

The completed [six-hour research session](SIX-HOUR-RESEARCH-FLOW.md) and its [working log](SESSION-2026-12-28.md) preserve earlier priorities, including gas inventory and inflow controls, radial optical limits, general angular rays, spectral synthesis comparisons and spatially separated stellar samples.

For budgeted observations of ionized gas, the [completed archival replay](../iterations/I-0010.md) establishes the r-image allocation rule as a comparator. The next operational test should use real field footprints, overheads and a new spectroscopic survey, with elapsed observing time to a fixed precision as its endpoint. The [RL tree](RL-RESEARCH-TREE.md) describes the alternatives and their evaluation gates.

The end product is not a speculative animated periodic table. It is a versioned **conditional stability atlas** with a present-day reference, physical sensitivities, cosmic histories, observation operators and uncertainty. All changes must be falsifiable and compared to H0.

```mermaid
flowchart TD
  N[H0: fixed couplings + environment] --> A[AME and NUBASE state/channel atlas]
  B[NICEIL and BABE baseline] --> A
  A --> R[Response matrix + covariance]
  S[SEED basis] --> R
  O[Objectivity O6 candidate] --> P[Scalar trajectory with EFT assumptions]
  R --> F[Forward reaction and hazard networks]
  P --> F
  N --> F
  F --> L[Observation likelihood]
  G[GERG selection and calibration] --> L
  M[MATTER evidence ancestry] --> L
  L --> T{Held-out tests distinguish H2 from H0?}
  T -->|No| X[Publish exclusion or non-identifiability]
  T -->|Yes| V[Independent replication and new sealed prediction]
```

| Stage | Question and executable deliverable | Acceptance / stop |
|---|---|---|
| 0 | Formulate null and competing hypotheses; identify prior art | No conflation of age, epoch, environment |
| 1 | Import a pinned AME release, NUBASE and ENSDF levels; hash original bytes; reconcile units and duplicates; flag extrapolated masses | Roundtrip known Q anchors and separation energies against official tables within quoted rounding/covariance; unknown is not stable |
| 2 | Generate channel graph: beta-, beta+, EC, alpha, n/p/2n/2p, cluster/fission candidates and isomers | Independent formula checks; charge/baryon conservation; energy conventions; report coverage/denominator |
| 3 | Rank near-threshold candidates by measured Q and uncertainty, not by half-life alone | Publish all selection criteria, top ranks with uncertainties and multiple-testing denominator; no claims from extrapolated masses |
| 4 | Derive sensitivity vectors using chiral EFT/light nuclei, EDF/HFB finite differences for heavier nuclei, atomic structure for electronic effects | Cross-model comparison with correlation-aware discrepancy, validate known electromagnetic response (Th clock) where possible |
| 5 | Test alpha-only linear drift | Reject crossing in the tested region when conservative propagated intervals do not reach zero; no extrapolation to BBN |
| 6 | Test O6-inspired X_v mode with fixed-Yukawa and alternative matching | Include nucleon mass split, pion/quark masses, G_F and electromagnetic/atomic terms; independent clock and EEP constraints |
| 7 | Compare trajectories: linear, log(a_scale), scalar thaw/freeze, decaying/oscillatory, localized pulse and density dependence | Limit free parameters and require field consistency; identifiability singular values; avoid prior-driven claims |
| 8 | Joint observation likelihood: optical and nuclear clocks, Oklo, Re-Os, quasar absorption, BBN, CMB, EEP | Fit each correct observation operator, covariance and nuisance model; deduplicate source roots; no double counting of ensemble and member |
| 9 | Propagate into BBN (D/H, He-4, Li-7), stellar burning and r/s processes | Recover reference network first; demonstrate convergence and conservation; compare independent abundance datasets; Li tension alone cannot establish new physics |
| 10 | H3 matched-age experiment design and simulated mixture null | Randomized fresh/aged cohorts, identical charge and state, daughter correction, time reference, detector stability; likelihood ratio against mixture and known nonexponential quantum effects |
| 11 | Out-of-sample test and negative-result review | Seal one or more observables, then compare without retuning. Assess look-elsewhere, model dependence, nuisance and power |
| 12 | Atlas, reproducible code, provenance, independent replication | Publish uncertainty bands, missing channels, known controls, falsified regions; no claims of complete physics or validated future extrapolation |

## Candidate queue (not ranked by measured universal sensitivity)

Light: neutron/proton mass splitting, D, He-4, Li-7, Be-8 threshold, C-12 Hoyle state, O-16. Heavy/chronometry: In-115 excited beta, Re-187 beta, Ho-163 EC, Dy-163 bound-state beta, Sm-149 capture resonance, Th-229 clock, U/Th radiometric clocks, Ta-180m, and uncertain superheavy shell closures. Include stable controls and matched environments. Th-229 is a transition frequency, not a decay stability proof. Carbon/oxygen yield changes require stellar evolution and correlated nuclear-response models. Unknown future phases and proton decay are not asserted.

## Open work and ownership

Q-0001 (formulation) resolved for initial scope; Q-0002 restricted screen in progress; Q-0003 full data ingestion and verified response covariance; Q-0004 O6 matching; Q-0005 observation likelihood and nonlinear trajectories; Q-0006 experimental H3 identifiability; Q-0007 systematics and independent replication. Q-0003 is the next data-driven task after the pilot. Author choice remains required for formal name, scope changes, and later scientific claims.

## Reverse branch, added after I-0002

| Gate | Deliverable | Decision criterion |
|---|---|---|
| R0 | I-0003 analytic and synthetic inverse counterexamples | Complete: unconditional tracer-age identity rejected; no new observation |
| R1 | Age-structured transport with reaction reset rules and conservation | Verify moment identities, single-rate survival, steady state, finite horizon and coordinate conversion |
| R2 | Multiple independently calibrated clocks with distinct response rows | Rank/condition number, uncertainty, formation-time degeneracy and held-out prediction |
| R3 | Mock galaxy chronometers using GERG-like observation operators | Recover injected H(z) with formation selection, covariance and known null controls |
| R4 | Joint likelihood for expansion, reaction history and candidate scalar drift | Compare fixed-coupling and varying-coupling hypotheses, using genuinely independent calibration |
| R5 | Define local physical memory operator if viable | Explicit action, dimensions, stress-energy conservation, causal transport, stability, GR correspondence and falsifier; stop if only relabeling |
| R6 | Relational-time analysis | Compare predictions conditional on clocks; audit Page–Wootters and Brown–Kuchar full texts; distinguish conceptual equivalence from empirical new result |

Q-0008: can a synthetic multi-clock catalog recover cosmic intervals and coupling drift without using the same clock to define the reference age? Q-0009: can a local accessible memory observable have a distinct gravitational response at fixed ordinary state, consistent with known constraints? Q-0010: what clock domains fail due to saturation, birth/reset, or indistinguishability? No stage claims a global time emerges from nuclei.

## Geometry branch (I-0004)

G0 synthetic radial inversion and degeneracy controls: complete. G1 specify regular radial LTB/alternative and FLRW null with joint light-cone observation equations. G2 mock catalog with redshift, stellar mass, metallicity, formation delays, isotope-rate responses and sky mask; quantify spurious center under null. G3 compare clock-derived dipole/curvature and independent CMB/kSZ/BAO/SNe/chronometer observations; register held-out sky and redshift bins. G4 only after model passes, infer bounded profile and center uncertainty; report rank and prior dependence. G5 topology/boundary inference as a separate task, reject if no independent observable. No total size or center measurement at present.

## Consolidation and prioritization (I-0005)

The full chain is now recorded in [MASTER-RESEARCH](MASTER-RESEARCH.md), with [negative-result scopes](NEGATIVE-RESULTS.md), [observation protocol](OBSERVATION-PROTOCOL.md), and [handoff](AGENT-HANDOFF.md). Completion means documentation and existing model demonstrations, not full scientific validation. No percent of the open research is asserted. Prioritize Q-0003/B1 (pin evaluated state/mass and decay data, validate anchor conventions) before B2 (multi-clock identifiability with formation/charge nuisance) and B3 (realistic mock geometry). H2b and H4b require model matching and physical operators before claimed predictions. G1–G5 remain open beyond synthetic G0. Stop at failed identifiability gates; a negative result is productive. No actual global size or center measurement.

## Primary observational priority P0 / B0 (owner decision)

Define a redshift-conditioned chemical/nuclear population benchmark using standard fixed-coupling physics first. Compare unconditional, redshift-only, environment-only and joint predictions against independent held-out abundance data. Treat redshift as an epoch prior and quantify scatter, formation and selection nuisances. Begin with observable elemental abundance targets; Q-0003/B1 remains the prerequisite for state-resolved nuclear predictions. H2–H5 are complementary candidate tests, not required assumptions. [P0 detailed formulation and test plan](REDSHIFT-MATTER-EVOLUTION.md).

## P0-M: parameter sufficiency within B0

Use the [candidate catalogue](MATTER-EVOLUTION-PARAMETERS.md) and its [JSON registry](../research/parameter-catalog.json). First freeze target, available data and fair baselines; then test grouped additions/removals and interactions, calibrated predictive performance, parameter redundancy, cost and generalization. Choose any minimal subset only against preregistered tolerance on validation data, then evaluate on an untouched test set. No measured feature ranking or universal minimal parameter count exists. Q-0003/B1 precedes state-resolved nuclear detail.

## B4-F — multiscale fields and CMAT (after I-0006)

F0 imported/reproduced bounded scan and added synthetic symmetry guard (complete). F1 define mass versus tracer dimensions and window/covariance; design independent redshift/environment/structure prediction under B0. F2 freeze mock null and alternatives, selection, derivative estimator, held-out patches and false-center criteria before running. F3 test conditional gain and center identifiability on realistic light-cone mocks, then independently calibrated data only if validated. F4 require regular covariant dynamics, boundary conditions and independent geometry tests for an exterior-field alternative; stop if no observable distinction or physical consistency. No observed center, universal D, full empirical fit or new coupling. [P0-F](FRACTAL-FIELD.md) · [registry](../research/fractal-parameters.json).

## B4-F status after I-0007/I-0008

F2/F3 restricted synthetic pilots complete only: P-0004 guard failed its sensitivity target; P-0005 pooled quadratic passes targeted mock gates but does not generalize to a nonquadratic profile and cannot break exact shared-formation degeneracy. [Full results](B4F-CENTER-BENCHMARK.md). B4-F3 remains proposed: physically specified radial/no-center forward models, independent geometry observable, correlated formation/measurement structure, mask and selection, held-out tests and coverage. F4 covariant dynamics and real-data validation remain open. No-center baseline and primary B0 abundance prediction take priority over unsupported physical claims. The concurrently imported B0 pilot is preserved, not re-audited here.
