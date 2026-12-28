# Six-hour research session

T+0 is the recorded start of the research run. This document schedules work. The planning commit contains no frozen predictions or new measurements. The primary P0/B0 question is how much information about a population survives observation. The geometry branch asks a separate question about observer position in a specified radial model.

```mermaid
flowchart TD
    S[Record start UTC, base SHA, known results and available inputs] --> A[A · Radial geometry and competing formation history]
    S --> B[B · Nuclear clocks and forward abundance forecast]
    S --> C[C · Solar-neighbourhood reference and survey selection]
    A --> P[Lead · Review feasibility and commit prediction protocols]
    B --> P
    C --> P
    P --> D[D · Implement blind geometry and distance comparison]
    P --> E[E · Implement clock tests and forecast validation]
    P --> F[F · Implement degradation and analogue retrieval]
    P --> X[Blocked branch · Document missing input and feasible control]
    D --> K[Independent reviewer verifies frozen pipeline and blind custody]
    E --> K
    F --> K
    K --> T[Custodian scores eligible held-out outcomes once]
    T --> R[Cross-review frozen methods, errors and negative controls]
    X --> R
    R --> V[Lead · Replay from recorded inputs and reconcile discrepancies]
    V --> G[Publish reviewed records and verify remote SHA]
    G --> Ck{Time and an informative test remain?}
    Ck -->|Yes| P
    Ck -->|No| H[Handoff with evidence, limits and next decision]
```

## Team and timing

Plan for six GPT-6 Luna workers at xhigh across two waves of three, with a separate integration lead. Each wave hands off written records, so later agents can reproduce the reasoning from the repository. Use separate worktrees for implementation. Each worker owns its branch files. The lead owns shared registries, integration and remote publication.

| Elapsed | Work and ownership | Required handoff |
|---|---|---|
| 0:00–0:30 | Lead records UTC start and deadline, checks repository identity, inventories previously inspected cohorts, protocols and usable inputs. A/B/C read the relevant iteration and source records. | Base SHA, prior knowledge, available inputs and missing permissions or data. |
| 0:30–1:15 | A specifies the two geometries and distance observable. B specifies clocks, production uncertainty and the forecast target. C defines the local reference, comparison samples and degradation operator. | Each author supplies the input contract, null, competing explanation, metric, split and failure criterion. |
| 1:15–1:45 | Lead challenges feasibility. Review how a false signal could pass. Freeze each feasible protocol in a separate pre-result commit and publish the reviewed protocol checkpoint. | Protocol SHA per experiment, numeric decision gates, exclusions, seeds and blind assignments. Mark previously examined outcomes as exploratory. |
| 1:45–3:30 | D/E/F implement only the frozen experiments and exercise development controls. Lead triages dependencies and records changes. | Reproducible command, fixture or source manifest, tested units and a development log. |
| 3:30–4:30 | Run held-out evaluation once per eligible branch. Keep each prediction commit an ancestor of the result. Unavailable inputs trigger the documented synthetic control or a blocker record. | Denominators, errors and intervals, exclusions, null performance and failed gates, with synthetic and empirical results identified. |
| 4:30–5:20 | Cross-review. D checks F's split and observation model. F checks E's independence and forecast scoring. E checks D's degeneracies and distance likelihood. | Review at an exact SHA, reproduction command, findings, disposition and unresolved limits. State any shared code or data. |
| 5:20–6:00 | Lead reruns checks, reconciles review, publishes accepted work on the session branch and verifies the remote. | Iteration and state manifest, actual command runtimes, commit IDs, remote SHA and next actionable question. |

At approximately ten-minute checkpoints the lead records meaningful changes in an English iteration log. Use one row per decision with UTC time, branch, dependency, evidence or failed attempt, owner and next action. Record actual working time separately from experiment count. At the deadline preserve incomplete work with its specific blocker.

The lead acts as holdout custodian. Before implementation, give developers development data and a schema-only test interface. Keep held-out outcomes outside their working inputs. Before scoring, a cross-reviewer signs off the frozen code hash, assignments, cohort construction, features, selection and exclusions and checks the record of access. Previously inspected regions count as exploratory. If blind custody cannot be verified, record the limitation and withhold the confirmatory score.

## Experiments and decisions

| Question | First executable comparison | What determines the next step |
|---|---|---|
| **A → D. Can a clock map locate a radial symmetry centre?** | Generate a homogeneous null with a spatially varying formation history and a specified regular radial alternative. Include the exactly paired age fields from [I-0008](../iterations/I-0008.md). Fit candidate direction and proper distance on a stated time slice using discovery data. Freeze the fit and predict held-out distance moduli versus redshift and direction under both models. Account for sky mask, velocities, calibration and shared covariance. | Score false positives, interval coverage, distance error and gain from independent distances. Test the centred limit where direction is undefined. If a checked relativistic light-cone implementation is unavailable, deliver a labelled synthetic identifiability control and solver requirements. A quadratic age profile alone cannot support a physical distance estimate. |
| **B → E. Do clocks agree?** | Start with a published star with U and Th detections. Record line measurements, production-ratio priors and external age evidence if available. Compare fixed-rate predictions with a prespecified dimensionless rate-ratio perturbation. Model shared abundances, upper limits and formation delay. Reproduce the fixed-rate case on synthetic inputs before evaluation. | Report rank or degeneracy, uncertainty and sensitivity to production assumptions. A disagreement attributable to the initial mixture leaves rate drift unresolved. Compare with [I-0002](../iterations/I-0002.md). |
| **B → E. What would be there today?** | For one isotope propagate an emission-epoch abundance through source proper time to a specified cosmological slice. Compare closed decay, continuous production and material exchange. Check zero elapsed time, one half-life and a known injected source history. | Score interval coverage and error against a simple baseline at increasing forecast horizons. Use held-out later populations only if a defensible descendant selection exists. Report the original surviving material and total inventory separately. |
| **C → F. Which regions resemble the solar neighbourhood?** | Define the local reference volume, tracer class and joint age–[Fe/H]–[Mg/Fe] distribution. Keep the modern reference and reconstructed birth environment separate. Match survey selection and reserve entire spatial regions for evaluation. | Report retrieval and false matches against an age-only or metallicity-only baseline. Record the effect of age errors, migration and dust. A match is evidence for similarity in the measured features. Planet occurrence would need a separate completeness-controlled outcome. |
| **C → F. Which fingerprints survive distance?** | Observe the same reference populations under two specified observing conditions. Apply aperture, PSF, noise and selection as appropriate. For unresolved light use a spectral forward model. Include distinct histories with similar integrated spectra. | Estimate false-match rate versus distance or signal-to-noise and the incremental value of one additional measurement. Validate stars and gas separately. [I-0010](../iterations/I-0010.md) supplies a gas benchmark with previously examined hosts. |

## Evidence and publication

The [session log](SESSION-2026-12-28.md) records actual schedule changes. The first scoring and review cycles began as soon as the relevant protocols and inputs were ready. The filesystem is shared across workers in this run. Disjoint paths and lead-owned staging replaced the planned worktree isolation. Availability of local inputs is a process limitation on blind custody. Holdout access remains an assignment boundary, and reports state which outcomes the lead and reviewers accessed.

Before the freeze, reviewers check the following branch-specific dependencies.

- A identifies the observable that breaks the formation–geometry degeneracy, a zero-gradient limit and a nonradial control. D holds out sky regions and simulator regimes as well as seeds. A successful distance test constrains the specified radial profile. A global size would require additional boundary or topology information.
- Treat the exactly paired I-0008 fields as one shared-formation negative control. Both interpretations passed the old age-field fit in 400 of 400 trials. Require the independent distance likelihood to distinguish them before interpreting the fitted centre.
- B checks whether the clocks have independently calibrated sensitivities after allowing for unknown production. E scores the gain over unconditional, redshift-only and environment-only predictions wherever those baselines apply. Carry source and sink uncertainty into the forecast.
- Before freezing an empirical rate test, require independent constraints on production and elapsed time (including formation delay), and demonstrate that the response matrix identifies the proposed rate parameter with those nuisance terms free. Otherwise E delivers a synthetic degeneracy test or a documented data requirement. A single observed U/Th ratio cannot resolve these terms.
- C keeps repeat spectra, images and derived labels from one system in the same partition. F checks that faint-source loss, dust and calibration errors are represented at the simulated distance and that withheld spectra and simulator truth cannot enter the predictors.

1. Use [the observation protocol](OBSERVATION-PROTOCOL.md) for units, covariance and provenance. Record release, URL, checksum, licence, reading level and measured versus model-derived inputs. Preserve data that cannot be redistributed through retrieval instructions and hashes.
2. Before evaluating held-out data, record baseline, estimand, prior knowledge, thresholds, assignment and uncertainty calculation in a new uniquely identified protocol. Review and commit it separately. If a method changes after inspection, preserve the original outcome and label the follow-up exploratory.
3. Keep commands, input and output hashes, uncertainty, denominator, missing cases and falsifier in the iteration record. Update claims by dated notes and link accepted results to the state manifest. Preserve failed controls. Each reviewer records accept, revise or blocked with a reason.
4. Before each commit or authenticated write run the repository identity guard. Run branch-specific checks and `node tools/check.mjs` before pushing. Record actual runtime and failures. Verify the pushed SHA with `git ls-remote`. Publish checkpoints on a topic branch and send reviewed changes through a pull request. A failed gate is publishable as a negative result with the supporting evidence.

## Adaptive decisions at 07:41 UTC

```mermaid
flowchart TD
    Z["Separate emission epoch, observation operator and later population"] --> O["B0: test descendant composition in separately pinned simulation volumes"]
    Z --> C["Clocks: test whether an observable independently identifies elapsed time"]
    Z --> F["Fingerprint: measure reproducibility before making a target list"]
    Z --> G["Geometry: specify a radial profile and independent observation"]
    O --> O1["Astrophysical forecast: elapsed time and global gas give useful relative prediction"]
    O1 --> O2["Compare Astrid and SIMBA; retain draw-level errors in residual calibration"]
    O2 --> O3["Quantify what is gained by measuring intermediate chemistry or gas"]
    O2 --> O4["Bridge to observation using attenuation, line excitation and beam mixing"]
    C --> C1["Isotope production and retention remain uncertain"]
    C1 --> C2["Require detectable lines and independent tracer or production constraints"]
    G --> G1["Validate off-center templates against fresh geodesics"]
    G1 --> G2["Check projected covariance after nuisance and compare discrete offsets"]
    F --> F1["Cross-check abundance coordinates in different spectra"]
    F1 --> F2["Evaluate injected recovery before interpreting matched Kepler candidate yield"]
    O3 --> R["Review, retain failed gates, publish and verify"]
    O4 --> R
    C2 --> R
    G2 --> R
    F2 --> R
```

| Branch | Current decision | Evidence and informative follow-up |
|---|---|---|
| B0 time and chemistry | Prioritize calibrated population forecasts. Refreshing an observation and extrapolating from one emission event answer different questions. | Global relaxation improves in different hydrodynamic prescriptions, while the preferred per-object aperture changes between suites. Drawing residuals rather than collapsing them repairs simulated interval coverage. Test intermediate state value and then the operator mapping native O/H to real line flux. [I-0079](../iterations/I-0079.md), [I-0080](../iterations/I-0080.md), [P-0085](../protocols/P-0085.md), [P-0088](../protocols/P-0088.md). |
| Nuclear clocks | Treat production, retention and detection as explicit latent variables. | The conditional fixed-rate closed cohort changes predictably; unresolved U absorption and the late Co-56 timing scale have large nuisance penalties. Seek independent evolved material constraints before adding time-dependent decay. [I-0031](../iterations/I-0031.md), [I-0063](../iterations/I-0063.md), [I-0078](../iterations/I-0078.md), [I-0088](../iterations/I-0088.md). |
| Geometry | Advance a template only after direct interpolation checks and a survey response with declared covariance. | The refined d=0.5 synthetic angle template passes. ACT angular pairs and SDSS quasar coverage still lack the stipulated power. Test separation of two specified offsets after free amplitude and nuisance. [I-0083](../iterations/I-0083.md), [I-0084](../iterations/I-0084.md), [I-0087](../iterations/I-0087.md), [P-0086](../protocols/P-0086.md). |
| Solar-like tags | Quantify agreement and detector recovery as two prerequisites to a credible search. | Multielement GALAH–APOGEE transfer improves but misses the absolute agreement gate. Matched Kepler yields have a confidence interval spanning zero. Gaia RVS spectral support and injected recovery remain separate checks. [I-0075](../iterations/I-0075.md), [I-0086](../iterations/I-0086.md), [P-0084](../protocols/P-0084.md), [P-0089](../protocols/P-0089.md). |

Three concurrent Luna xhigh worker roles have been reused across protocol design, implementation and independent review, alongside lead scoring and publishing. The exact timing and additional work are in the [session log](SESSION-2026-12-28.md). The programme continues from the strongest remaining distinguishable question rather than moving every branch through an equal number of experiments.

## Adaptive decisions at 08:41 UTC

```mermaid
flowchart TD
    Past["One emission event provides an observation at an inferred epoch"] --> State["Forecast a later population state"]
    State --> Cams["Score on explicit merger-tree lineages and preserve unavailable labels"]
    Cams --> Stable["Check simulation-family transfer, stochastic histories, and proper interval calibration"]
    State --> Obs["Map gas composition to aperture-dependent spectra"]
    Obs --> Lines["Check actual line availability and test weak or missing fluxes"]
    Lines --> Decision["Update only if held-out forecast scores support using the new information"]
    Past --> Clock["Separate signal travel, observer/source durations, and local decay history"]
    Clock --> Re["Use charge state and production as explicit controls"]
    Clock --> Sn["Compare rise and fall on paired observer-time measurements"]
    Past --> Geo["Test a specified profile with independent measurement operators"]
    Geo --> Nuis["After calibration, plasma and velocity nuisance projection, report remaining shape information"]
    Past --> Tags["Measure repeatable chemical similarity in the Milky Way"]
    Tags --> Support["Require instrument agreement and common sky support for maps"]
    Support --> Planets["Test observable recovery in a comparable target cohort before any occurrence claim"]
    Stable --> Record["Review, retain failures, publish and verify"]
    Decision --> Record
    Re --> Record
    Sn --> Record
    Nuis --> Record
    Planets --> Record
```

| Direction | Priority decision at this checkpoint | Next falsifiable evaluation |
|---|---|---|
| Later gas composition | Primary. Native simulated midpoints help when accurate, but line formation can erase the gain. Matched photometric errors and shared foreground assumptions belong in interval calibration. | Score a selective update on the same simulated histories and build a measurement validation using independent real ionized-gas diagnostics. [I-0096](../iterations/I-0096.md), [I-0102](../iterations/I-0102.md), [I-0104](../iterations/I-0104.md), [P-0105](../protocols/P-0105.md). |
| Stochastic future | Same initial conditions give a controlled way to ask what survives stochastic evolution. Exact single-particle identity gave inadequate support. | Evaluate the frozen core-particle overlap and permit a bound only for its matched, available descendants. [I-0109](../iterations/I-0109.md), [P-0109](../protocols/P-0109.md). |
| Clocks | Keep radiation travel, observed timescale, charge state, production and mixture separate. Restrict conclusions to observable ratios and measured endpoint physics. | Compare independently identified clocks and template variants, retaining rest-frame and plasma covariates. [I-0094](../iterations/I-0094.md), [I-0106](../iterations/I-0106.md), [I-0108](../iterations/I-0108.md). |
| Geometry | The chosen fixed template does not resolve a distance in the ACT-like pair and FRB dispersion designs. The extended central spectral distortion is below its declared comparison limit. | Advance only when a distinct observation and realistic covariance provide a predicted shape that survives nuisance fits. [I-0092](../iterations/I-0092.md), [I-0099](../iterations/I-0099.md), [I-0103](../iterations/I-0103.md). |
| Milky Way chemical analogues | Use probabilistic tags for reproducibility. Spectral agreement, map support and transit recovery are separate gates. | Measure repeat error dependence and secure enough same-star targets in common spatial strata. [I-0091](../iterations/I-0091.md), [I-0097](../iterations/I-0097.md), [I-0105](../iterations/I-0105.md), [P-0111](../protocols/P-0111.md). |

## Final decision queue

| Branch | What changed | Next experiment |
|---|---|---|
| Galaxy population forecast | Fixed 60/40 direct/spectral density mixing gains on held TNG phases after the Astrid result. | Score that same weight on a different observation generator and test coverage under correlated calibration and missing lines. [I-0117](../iterations/I-0117.md), [I-0119](../iterations/I-0119.md). |
| Actual spectra | On JADES, two-field calibration plus a physical profile gains for sulfur over an equal-information neighbor comparator. Oxygen favors the simpler empirical estimator on this sample. | Freeze both predictors and apply to a third field with harmonized aperture and masks. Require an independent oxygen label before testing feedback into forecasts. [I-0124](../iterations/I-0124.md), [I-0126](../iterations/I-0126.md), [external-field acquisition design](THIRD-FIELD-CLOSURE.md). |
| Stochastic evolution | Particle overlap restores hundreds of candidates. The one-third Jaccard cutoff removes every eligible counterpart in the native comparison. | Verify native particle slices independently, then estimate false matches for alternatives before any final abundance labels are opened. [I-0122](../iterations/I-0122.md), [I-0127](../iterations/I-0127.md). |
| Chemical analogues | Donor-only alignment brings seven octants into comparison and five-element contrasts still disagree. | Extend common-support same-star calibration with pipeline repeats, then test a fixed analog score. [I-0113](../iterations/I-0113.md), [I-0123](../iterations/I-0123.md). |
| Time and geometry | The modeled DES cadence does not explain the earlier shape-slope magnitude. The atomic example establishes sensitivity to local charge state. No tested geometry operator supports the targeted displacement. | Seek a new observational geometry operator with orthogonal nuisance response and independent rest-frame light-curve control. [I-0103](../iterations/I-0103.md), [I-0106](../iterations/I-0106.md), [I-0118](../iterations/I-0118.md). |
