# Reinforcement learning for adaptive observations in ASAP

The agent chooses what to measure next with a finite observing budget. Its choice changes which evidence becomes available. The physical quantities of interest belong to the galaxy or nebula. This map covers the observational decisions in ASAP. Each experiment combines a science target, an action, a time horizon, a source of feedback and an evaluation design.

## Science and decisions

| Branch | What can the observer choose? | What would count as success? | Evidence |
|---|---|---|---|
| Galaxy photometry | Choose a galaxy and an extra band, or skip it. | Lower error on the spectroscopic gas oxygen proxy at the same acquisition cost. | **Replayed on SDSS.** The 4-feature table reduced mean squared error by 0.24% relative to 3 features (95% interval −0.15% to +0.63%). [Measured policies and reference rule](BANDIT-TENSOR.md) |
| Resolved H II regions | Select the next region in archival replay, or the next field for an integral-field observation. | Recover the difference between combining spectra first and combining region-level abundance estimates first. | **Proposed first cloud experiment.** ESO provides 30,790 reliably identified nebulae of several types in 19 nearby galaxies, with H II classification and quality cuts available. [ESO catalogue](https://www.eso.org/qi/catalog/show/436) |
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

1. **Define the reference.** Select H II regions and freeze a common set of line detections, quality cuts, calibration domain and flux-correction convention. For one galaxy let each region have a flux vector Fᵢ and let Y(F) return the same calibrated oxygen proxy in dex. Set D_mix = Y(ΣFᵢ) − ΣwᵢY(Fᵢ), with Hα flux weights summing to one. Compute both terms on exactly the same regions. This signed quantity measures mixing under a stated convention. The catalogue selection distortion uses a different reference. [SDSS distortion definition](BANDIT-TENSOR.md)
2. **Make decisions reproducible.** In archival replay hide a subset of spectra, reveal one region or field, then update the estimate of D_mix. Compare random selection, selection stratified by galactocentric radius, and adaptive selection at each shared budget. If an initial Hα image is available, all policies may use it. Keep the hidden reference fluxes out of allocation. For MUSE field scheduling, one exposure reveals spectra throughout a field. Charging separately for each optical line would give the wrong telescope-time comparison. [ESO MUSE instrument](https://www.eso.org/public/teles-instr/paranal-observatory/vlt/vlt-instr/muse/)
3. **Choose the reward and the test unit.** Score absolute or squared error against the full-archive D_mix of an unseen galaxy. Under a fixed budget, a training step can earn the decrease in squared error. During acquisition the agent can estimate expected gain from available data. Evaluate error versus budget and interval coverage. Reserve entire host galaxies for testing and keep a randomized control with known selection probabilities. Counting thousands of regions as independent galaxies would understate uncertainty.
4. **Decide which branch earns further work.** A repeatable gain over stratified random sampling on held-out galaxies would motivate field scheduling with real exposure and overhead costs. If stratification performs equally well at the required precision, retain it. Quantifying mixing remains a scientific result either way. Independent survey validation and a fixed directional test are later steps toward the sky-map question.
