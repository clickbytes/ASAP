# Reinforcement learning for adaptive observations in ASAP

The agent chooses what to measure next with a finite observing budget. Its choice changes which evidence becomes available. The physical quantities of interest belong to the galaxy or nebula. This map covers the observational decisions in ASAP. Each experiment combines a science target, an action, a time horizon, a source of feedback and an evaluation design.

## Science and decisions

| Branch | What can the observer choose? | What would count as success? | Evidence |
|---|---|---|---|
| Galaxy photometry | Choose a galaxy and an extra band, or skip it. | Lower error on the spectroscopic gas oxygen proxy at the same acquisition cost. | **Replayed on SDSS.** The 4-feature table reduced mean squared error by 0.24% relative to 3 features (95% interval −0.15% to +0.63%). [Measured policies and reference rule](BANDIT-TENSOR.md) |
| Resolved H II regions | Select the next field for an integral-field observation, then reveal all eligible spectra in it. | Estimate the difference between combining light and averaging resolved abundance proxies. | **Measured in PHANGS, eCALIFA and MaNGA.** Independent broadband imaging improved field selection. A PHANGS-trained feedback rule lost to a simple Hα allocation on previously unseen MaNGA galaxies. [Host-level evidence](../iterations/I-0010.md) |
| Galaxy population and environment | Allocate follow-up across redshift, mass and D4000 classes or across group and isolated galaxies. | Recover selection distortion or the group–isolated contrast with calibrated uncertainty under matched coverage. | The SDSS selection effect is measured. An adaptive environmental allocation needs membership, completeness and independent validation. [Population estimators](RESEARCH-TREE.md) |
| Angular structure | Choose a sky field and redshift shell, or schedule a repeat or calibration field. | Recover the signed amplitude on a preselected axis or the coefficients of a prespecified map under a real survey mask. | A fixed-axis SDSS dipole was tested and remains inconclusive. An adaptive sky survey is open. [Directional test](../iterations/I-0009.md#testing-a-direction-on-the-sky) |
| Multiple tracers and instruments | Select available modes to observe ionized gas, neutral gas or molecular gas. Decide whether to revisit a field with a second instrument. | Improve recovery of a specified physical quantity after accounting for correlated tracers, beam size, cost and registration. | Prospective. PHANGS-ALMA maps CO emission and can complement MUSE in overlapping regions. [PHANGS-ALMA](https://almascience.eso.org/alma-data/lp/PHANGS) |
| Other project branches | Allocate measurements to discriminate material-history models, clock tracers or the observation order in the prebiotic testbed. | Distinguish predefined alternatives on independent measurements, with uncertainty in their interpretation. | Separate projects and rewards. The prebiotic pilot has an observation-order benchmark. The current photometric replay provides no performance estimate for those tasks. [Research branches](RESEARCH-TREE.md) |

## How the agent can decide

```text
Observation under a budget
├── One choice before feedback
│   ├── Choose among actions without object features → ordinary bandit
│   ├── An object with pre-observation features → contextual bandit
│   └── Several objects or fields together → budgeted batch selection
└── A sequence in which each measurement can change the next choice
    ├── Sufficient observed state → finite-horizon Markov decision process
    ├── Hidden conditions → partially observable decision process
    │   └── Update a distribution over gas state or calibration after each observation
    ├── Several decision scales → hierarchical control
    │   └── Choose a field, then a mode or exposure, then revisit or stop
    └── Several independently scheduled instruments → coordinated scheduling
        └── A central scheduler is sufficient when it controls all decisions
```

In every sequential branch the usable state includes previous observations, their errors or upper limits, remaining budget and feasible actions. Follow-up can spend time on a new field, a repeat exposure or calibration. Stopping is an action. A sky residual or abundance measured after exposure can be a training label or evaluation target. Using it to choose that same exposure would leak the answer.

| Method choice | Where it fits |
|---|---|
| Fixed rule, stratified random allocation, greedy expected information gain | Reference strategies. A fixed rule may be the best operational outcome. Full archival labels also allow supervised estimation of the gain of each available action. |
| Exploration and exploitation | With sequential feedback, ε-greedy allocates a random fraction, upper confidence bounds favor uncertain actions, and Thompson sampling draws from an uncertainty model. Unequal-time actions require a budget-aware allocation. |
| Planning with an observation model | Simulate what the instrument would reveal, update the uncertainty, and compare action sequences by look-ahead or dynamic programming. Bayesian experimental design is a natural reference when the objective is information gain. |
| Learning values or policies from transitions | For discrete decisions, estimate action values with SARSA or Q-learning. Policy gradients or actor–critic methods can handle parameterized choices such as exposure duration. A large neural network is optional. |
| Offline, online or hybrid learning | Complete archive measurements allow counterfactual reveals for recorded quantities. Selective logs require action coverage and assumptions about selection; logged probabilities support weighted or doubly robust evaluation. Simulated transitions require checks against observations. Online learning obtains new measurements and incurs their actual cost. |

Learning from historical data, using a model, choosing several actions at once and coordinating multiple instruments are different choices. They can occur together. [Algorithm families](https://spinningup.openai.com/en/latest/spinningup/rl_intro2.html) · [Contextual bandits](https://arxiv.org/abs/1003.0146) · [Offline RL and action coverage](https://arxiv.org/abs/2005.01643)

## First path through the tree

The design below led to the [completed archival experiment](../iterations/I-0010.md). Use the [dataset and commands](../results/nebulae/README.md) to replay its decisions.

1. **Define the reference.** Select H II regions and freeze a common set of line detections, quality cuts, calibration domain and flux-correction convention. For one galaxy let each region have a flux vector Fᵢ and let Y(F) return the same calibrated oxygen proxy in dex. Set D_mix = Y(ΣFᵢ) − ΣwᵢY(Fᵢ), with Hα flux weights summing to one. Compute both terms on exactly the same regions. This signed quantity measures mixing under a stated convention. The catalogue selection distortion uses a different reference. [SDSS distortion definition](BANDIT-TENSOR.md)
2. **Make decisions reproducible.** In archival replay hide a subset of spectra, reveal one region or field, then update the estimate of D_mix. Compare random selection, selection stratified by galactocentric radius, and adaptive selection at each shared budget. If an initial Hα image is available, all policies may use it. Keep the hidden reference fluxes out of allocation. For MUSE field scheduling, one exposure reveals spectra throughout a field. Charging separately for each optical line would give the wrong telescope-time comparison. [ESO MUSE instrument](https://www.eso.org/public/teles-instr/paranal-observatory/vlt/vlt-instr/muse/)
3. **Choose the reward and the test unit.** Score absolute or squared error against the full-archive D_mix of an unseen galaxy. Under a fixed budget, a training step can earn the decrease in squared error. During acquisition the agent can estimate expected gain from available data. Evaluate error versus budget and interval coverage. Reserve entire host galaxies for testing and keep a randomized control with known selection probabilities. Counting thousands of regions as independent galaxies would understate uncertainty.
4. **Decide which branch earns further work.** A repeatable gain over stratified random sampling on held-out galaxies would motivate field scheduling with real exposure and overhead costs. If stratification performs equally well at the required precision, retain it. Quantifying mixing remains a scientific result either way. Independent survey validation and a fixed directional test are later steps toward the sky-map question.

## How to construct a new branch

An astronomical decision problem specifies a target, observable state, available actions, observation model, cost, reward and test population. Each dimension below can combine with the others. Continuous exposure lengths and arbitrary policy architectures allow indefinitely many implementations. These are the choices that change the scientific question or how it can be evaluated.

```text
Research goal
├── Infer a spectrum or population property
│   ├── Select a galaxy, cloud, spatial field, redshift shell or calibration source
│   ├── Select a feasible measurement
│   │   ├── Imaging band, spectral configuration or a complementary tracer
│   │   └── Exposure length, repeat visit, deeper follow-up or stop
│   └── Score recovery of abundance, mixing, population contrast or map coefficients
├── Decide when evidence can change a choice
│   ├── One action per object → contextual bandit or supervised expected utility
│   ├── A batch without intermediate results → combinatorial or budgeted selection
│   ├── Repeated decisions → finite-horizon control
│   │   ├── State observed → Markov decision process
│   │   ├── State partly hidden → belief update, partially observable control
│   │   └── Visits of unequal duration → time-aware or semi-Markov model
│   └── Nested decisions and shared equipment → hierarchy or coordinated control
├── Learn or compute a decision rule
│   ├── Design-based controls → uniform, radial, field area, existing image
│   ├── Bandit exploration → randomized, UCB or Thompson actions
│   ├── Explicit observation model → information gain, look-ahead, dynamic programming
│   ├── Learn action values → tabular Q, SARSA or approximated Q
│   ├── Learn a policy directly → policy gradient, actor–critic or policy search
│   └── Learn from demonstrations or logs → imitation baseline, then test added reward
├── Specify the information available for learning
│   ├── Complete archive → hide eligible observations and replay reveals
│   ├── Selective historical logs → overlap, propensities, off-policy evaluation
│   ├── Instrument simulator → synthetic injection, domain transfer and validation
│   └── Telescope → prospective deployment, true wall-clock and weather
└── Decide what would change practice
    ├── Fixed budget → lower error, detection delay or calibrated posterior risk
    ├── Fixed precision → less elapsed time with interval coverage retained
    ├── Multiple objectives → cost, completeness, calibration and region coverage
    └── Replication → disjoint galaxies, independent instrument, then sky/time blocks
```

In the tested nebular branch the state was a list of candidate fields, radial strata, remaining budget, pre-existing image summaries and already revealed fluxes. The action was a field visit. The hidden terminal reference was the mixing contrast D of the complete map. Hosts can have different numbers of fields. A table indexed by host × field × tracer, with uncertainty, mask, instrument and observation time, is a convenient storage layout. Wavelength belongs on a spectral axis when retaining pixels, while a vector of line fluxes suffices for O3N2. RA and Dec locate the field on the sky, R/Re locates it inside its host, and z is a measured redshift with its own uncertainty. A fully populated tensor over all combinations is unnecessary. The RL state at a visit must mask every yet-unobserved feature, including classifications derived from hidden spectra.

### Branches worth comparing next

| Branch | Baseline, experiment and decision |
|---|---|
| **Independent imaging → field selection** | Keep the measured r-light and radial rules. Test a new spectroscopic survey at matched physical resolution, using actual field footprints and costs. The operational question is the time to reach a declared interval width. |
| **Use new spectra to change the next field** | Four candidate weights were compared on 144 development galaxies. The winner assigned zero weight to new spectra. On 49 fresh hosts its actions matched the r rule, which again beat area-only allocation (45.1% lower error). A new feedback mechanism must earn its added complexity on new data. [Protocol](../protocols/P-0011.md) · [Fresh-block results](../results/nebulae/feedback/feedback.json) |
| **Multi-tracer clouds** | H II emission, H I 21 cm and CO rotational emission address different gas phases. Register maps, convolve to common beams, retain nondetections, and price the observing modes separately. Ask whether a second tracer improves a predeclared quantity, such as a molecular-gas estimate given a conversion model. [PHANGS–ALMA](https://almascience.eso.org/alma-data/lp/PHANGS) |
| **Calibration and sky structure** | Allow a calibration exposure or repeat alongside a new sky field. Test recovery of injected spherical harmonics under the real footprint, then evaluate a fixed pattern on independent sky/redshift blocks. Reward accurate amplitude and calibrated errors under the null. Rewarding anisotropy alone selects false positives. |
| **Time-domain and multiple telescopes** | Weather, visibility windows, filter changes and coordination produce sequential choices. ROARS investigates constrained scheduling for targets of opportunity. GRRIS tests coordinated array scheduling. Those are precedents for the scheduling formulation. ASAP's gas-cloud task has its own target and cost. [ROARS](https://arxiv.org/abs/2502.11134) · [GRRIS](https://arxiv.org/abs/2410.09881) |

Predicting a flux from other measurements is supervised inference. It becomes part of sequential decision research when a prediction changes which observation to purchase and the complete trajectory can be scored against its alternatives. A fixed rule can be the empirical winner at any leaf.

### Choices inside an algorithm family

| Choice | Consequence for an ASAP experiment |
|---|---|
| On-policy or off-policy | SARSA estimates the return under its behaviour policy. Q-learning can target a different greedy policy. Historical schedules require evidence that the evaluation policy's actions had support. |
| Tabular or function approximation | A small table can index radius stratum and budget for a bandit. A broad sky catalogue may need a model that generalizes across positions and masks. DQN is a value-based option for discrete actions. PPO and SAC are options for parameterized policies, including continuous exposure choices. |
| Model-based or model-free | A generative instrument model permits planning over photon noise, seeing and cost. Model-free fitting estimates which actions work from trajectories. Both approaches need performance checks on recorded observations or a real telescope. |
| Mean return, distribution of return or constraints | Mean host MAE measures typical recovery. A survey needing uniform coverage may constrain the chance of a bad field or optimize a high quantile. Report the resulting trade-off explicitly rather than hiding it in one arbitrary reward weight. |
| Stationary, time-dependent or partially observed conditions | Stable archive fields allow a fixed environment. Changing weather, target visibility or transient brightness call for time-dependent state and uncertain transitions. A new measurement may update a belief over hidden gas or atmospheric conditions. |
| Transfer between domains | A new band, PSF, redshift distribution or instrument may change the observation process. Freeze the source policy, retain a simple target-domain baseline and test on fresh acquisition units. This is where the Hα-assisted estimator failed. |

[RL algorithm taxonomy](https://spinningup.openai.com/en/latest/spinningup/rl_intro2.html) · [Scope of the measured ASAP comparisons](../iterations/I-0010.md)
