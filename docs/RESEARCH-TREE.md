# ASAP research tree

The [six research flows](DISTORTION-FLOWS.md) show how to test each branch, document sensitivity limits and combine results across independent observations.

The [reinforcement-learning tree](RL-RESEARCH-TREE.md) expands the decision branches. The [nebular field experiment](../iterations/I-0010.md) measures the abundance shift from mixing spectra and compares field allocation on real maps. It supplies empirical controls for the observation-process branch of a future sky test.

The primary question is what a galaxy spectrum can tell us about the state and history of its matter at emission. **The highest-priority empirical branch is B0: compare the gas oxygen proxy across comparable galaxy populations, then test whether the residual difference varies with environment.** The current SDSS data establish sensitivity to population selection. The environmental comparison requires group membership, completeness information and independent observations.

```mermaid
flowchart TD
    ASAP["ASAP · matter, spectra and cosmic history"]
    ASAP --> P["P0 · populations at emission"]
    ASAP --> N["H0–H3 · nuclear physics"]
    ASAP --> T["H4 · matter as a clock"]
    ASAP --> G["H5–H6 · geometry and structure"]
    P --> B["P0-M / B0 · measured oxygen proxy"]
    B --> D["Measure selection, aperture and calibration effects"]
    D --> E["Open test · groups versus isolated galaxies in a second survey"]
    P --> A["Adaptive observations and the separate prebiotic pilot"]
    A --> Q["B0: choose a photometric band under a fixed budget"]
    N --> B1["B1 · state and decay atlas"]
    T --> B2["B2 · independent clocks"]
    G --> B3["B3 · simulated survey on a light cone"]
    G --> B4["P0-F / B4-F · multiscale and centre tests"]
    B4 -.-> B
```

The [SDSS contextual bandit replay](BANDIT-TENSOR.md) tests whether adding apparent galaxy size changes which band to acquire, and how closely each acquisition strategy reconstructs the measured selection distortion.

The [reinforcement learning research tree](RL-RESEARCH-TREE.md) links galaxy photometry, resolved nebulae, environment and sky coverage to specific observing decisions, rewards and validation units.

## Branches and evidence

| Branch | Questions and present evidence |
|---|---|
| **P0 / P0-M / B0 — chemical populations** | Redshift constrains the emission epoch under an expansion model. Mass, star-formation history, gas conditions and environment help characterize the emitting population. The parameter catalogue organizes 57 candidate quantity families in 12 layers. The SDSS pilot measures a gas oxygen proxy and a stellar-population indicator, D4000. The sign of the oxygen trend changes when the galaxy populations are matched. The environmental cause and transfer to an independent survey remain open. [P0](REDSHIFT-MATTER-EVOLUTION.md) · [Parameter catalogue](MATTER-EVOLUTION-PARAMETERS.md) · [SDSS results](../iterations/I-0009.md) |
| **Observation and information distortion** | Same-exposure reductions measure processing dependence. Sample restriction and reweighting measure sensitivity to the population definition. An aperture check probes which part of each galaxy is sampled. Doublet spacing tests relative wavelength calibration. The sky map and held-out dipole test directional repeatability. Each uses its own reference and units. [Terminology and controls](INFORMATION-DISTORTION.md) |
| **Adaptive measurement / prebiotic extension** | B0 compares the value of acquiring a band for a particular object at a fixed budget. The separate lake-particle pilot replayed 100 observation orders and retained a chronological baseline. This supplies a testbed for the choice of the next measurement. A proposed inventory of prebiotic material histories and possible spectral signatures still needs laboratory spectra and abiotic comparisons. [Acquisition and replay report](../asap-b0-pilot/RAPORT.md) |
| **H0–H3 / B1 — stability of matter** | **H0** assumes fixed dimensionless nuclear physics at matched state and environment. **H1** covers known environmental and charge-state effects. **H2a–d** test a restricted linear drift of the fine-structure constant, changes in the electroweak-to-QCD scale ratio, correlated couplings and early thermal scenarios. The restricted three-channel threshold screen found no crossing. **H3** asks whether the hazard depends on time since preparation of the same state. **B1** needs a calibrated state/channel atlas and response uncertainties. [Hypotheses](../HYPOTHESIS.md) · [Nuclear controls](PHYSICS.md) |
| **H4 / B2 — time from matter** | **H4a** uses calibrated material clocks. **H4b** distinguishes standard gravitational dynamics from a proposed additional feedback of material history. **H4c** asks whether a physical subsystem can serve as a relational clock. Formation, renewal and reset can give the same reading for different histories. **B2** pairs independently calibrated clocks and tests recovery of known intervals. [Inverse-time results](INVERSE-TIME.md) |
| **H5 / B3 — geometry and the sky** | **H5a** concerns emission times, distances and the horizon. **H5b** asks about a centre in a specified radial model. **H5c** asks about its global extent given topology or boundary information. **B3** needs a light cone, mask, errors, formation histories and independent distances. The SDSS held-out oxygen dipole is compatible with zero. A foreground lensing test would need background shapes or magnification. [Tomography](RADIAL-TOMOGRAPHY.md) · [Geometry protocol](OBSERVATION-PROTOCOL.md) |
| **H6 / P0-F / B4-F — multiscale fields** | **H6a** gives conditional mathematical scaling. **H6b** asks whether structure descriptors improve prediction or distinguish radial geometry. **H6c** asks about a finite region or exterior field with specified dynamics. B4-F1 detected 76/400 strong radial mocks and missed its sensitivity gate. B4-F2 accepted 400/400 restricted radial mocks and the same 400/400 shared-formation controls. B4-F3 calls for an independent geometry observable. [Benchmark results](B4F-CENTER-BENCHMARK.md) · [Multiscale branch](FRACTAL-FIELD.md) |

The [implementation roadmap](ROADMAP.md) contains the detailed decision gates. The [submodule registry](SUBMODULES.md) lists all 16 pinned projects and their roles, including GERG for observation windows, MATTER for provenance and BABE for formation histories. The [knowledge graph](../graf-wiedzy.html) also records external evidence and relationships.

## Measuring distortion in B0

Let Y be the gas abundance indicator 12 + log₁₀(O/H), measured in dex. Define Δ as the mean Y of the far shell (0.14 ≤ z < 0.22) minus the mean Y of the near shell (0.02 < z < 0.06). Compute Δ three ways from the same archive.

1. **Catalogue.** Use every qualifying galaxy. There are 55,005 nearby and 9,069 distant galaxies.
2. **Shared classes.** Restrict both shells to the 13 mass/D4000 classes with at least 30 galaxies in *each of the four original shells*. Average the retained galaxies with their original frequencies. This leaves 4,166 nearby and 6,721 distant galaxies.
3. **Standardized.** For each class k compute its mean Y in each shell. Give that class the same weight wₖ in both shells, equal to its share of the retained sample pooled across all four shells. Then Δstandardized = Σₖ wₖ (mean Yfar,k − mean Ynear,k).

Choose the sign convention **D = Δcatalogue − Δstandardized**. A positive D means that the catalogue gives a more positive far-minus-near contrast than the common reference population. Restriction plus reweighting gives an exact decomposition for this choice of reference and order.

| Estimate | Value [dex] | Paired spatial 95% interval [dex] |
|---|---:|---:|
| Δcatalogue | +0.08709 | [+0.08529, +0.08889] |
| Δshared classes | −0.02644 | [−0.02831, −0.02456] |
| Δstandardized | −0.04896 | [−0.05130, −0.04663] |
| Restriction, Δcatalogue − Δshared classes | +0.11353 | [+0.11132, +0.11573] |
| Weighting, Δshared classes − Δstandardized | +0.02253 | [+0.02065, +0.02440] |
| **Total D** | **+0.13605** | **[+0.13375, +0.13836]** |

These are retrospective estimates. The jackknife omits one of 103 populated sky cells at a time, removes it from all stages together and recomputes each difference. The 13 classes and their reference weights stay fixed. The intervals quantify spatial sampling uncertainty conditional on this definition. Survey incompleteness, the abundance calibration, aperture systematics and changing class definitions are separate uncertainties. The two components describe sensitivity to the analysis choices. They do not assign causal shares to galaxy evolution or measurement error.

From the repository root, run `python analysis/selection-distortion.py` with NumPy, pandas and SciPy installed. The script reads the committed replay ZIP and prints all six estimates, counts and intervals. [Script](../analysis/selection-distortion.py) · [Numerical output](../results/sdss-sky/selection-distortion.json) · [Input archive and original methodology](../iterations/I-0009.md#reproduction-and-data-provenance)

## How to measure the other effects

| Question | Quantity and reference |
|---|---|
| Do two reductions of the same exposure agree? | Pair by exposure, take Y from pipeline B minus Y from pipeline A and report its mean and RMS. On the 1,590 held-out SDSS exposures, cross-pipeline RMS decreased from 0.03129 to 0.01256 dex after a correction learned elsewhere. [Calibration record](../asap-b0-pilot/kalibracja.json) |
| Do two spectral lines maintain their relative separation? | Set q = (λ₂ − λ₁)/(λ₂ + λ₁). The offset in ppm is 10⁶(q/q₀ − 1), with q₀ from laboratory wavelengths. The common redshift factor cancels. The −1,875 ppm mean in 141 spectra still needs independent wavelength calibration for physical attribution. [Pixel fits](../iterations/I-0009.md#two-oxygen-lines-on-the-original-pixels) |
| Can the observation process imprint a sky pattern? | Inject a field with known spherical harmonic coefficients into synthetic catalogues with realistic positions, selection, noise and footprint. Measure mean recovered minus injected coefficients over realizations, including orientation and covariance. Then test a fixed axis or pattern on held-out data. In the actual SDSS directional test the signed coefficient was +0.00122 dex with a 95% interval spanning zero. [Sky test](../iterations/I-0009.md#testing-a-direction-on-the-sky) |

## The next discriminating observation

Use independent spectra and a catalogue with documented group completeness. Apply the same abundance calibration, luminosity coverage, aperture criterion and common mass/D4000 classes to the near and far samples in both environments. Use identical target weights across environments. Compare **E = Δstandardized,group − Δstandardized,isolated** with a paired spatial interval. Define isolation using neighbour sensitivity and coverage. An absent group ID alone can also mean undetected companions. One candidate data source is the [GAMA group catalogue](https://academic.oup.com/mnras/article/416/4/2640/975087).

A reproducible E different from zero would support an association between environment and the abundance trend within the specified population. A precise interval around zero would bound that environmental difference. Insufficient common classes, large uncertainty or shared calibration would leave the question open. Confirming the overall abundance contrast and attributing an environmental dependence are two separate results.

### Related external research intake (2026-12-15)

[Middle Ground / Pressure research note](middle-ground-stability.md): exploratory external evidence, constraints, negative results and proposed follow-up; no new native claim or completed gate.
