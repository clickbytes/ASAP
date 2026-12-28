# ASAP — Age-dependent Stability of Atomic Populations

**What can a galaxy spectrum tell us about the history of its matter?** Given a cosmological model, redshift helps date the light reaching us. The strengths of its spectral lines also depend on which stars and gas emitted the light, how much of the galaxy entered the aperture, and how the spectrum was processed. ASAP studies how much of the underlying population we can recover once those effects are measured. ASAP is the working name for this exploratory programme. Its findings have yet to undergo peer review. [Primary postulate](docs/REDSHIFT-MATTER-EVOLUTION.md) · [Research tree](docs/RESEARCH-TREE.md)

**Start with the gas clouds.** In 19 nearby galaxies, the inferred oxygen abundance changed when we added the light from ionized regions before estimating their abundances. How accurately could an observer recover that difference after visiting only half the fields? An existing optical image reduced the error by **45.1%** on 49 previously unseen MaNGA galaxies compared with allocation by field area. [Full study](iterations/I-0010.md) · [Open the calculation workbook](results/nebulae/nebular-research.xlsx)

*Note, 28 December 2026: the 45.1% is relative to the field-area variance rule, which at 8-spaxel field width did worse than uniform random choice in later post hoc runs. See the [note on field selection](#which-field-should-we-observe-next) and [I-0135](iterations/I-0135.md).*

**Research report for 28 December 2026.** A fixed blend improved simulated forecasts of later galaxy composition. In 219 JADES spectra, a profile calibrated on another field predicted masked sulfur lines more accurately than spectral neighbors. For oxygen, neighbors had the lower mean error. The report follows these comparisons through the alternatives, uncertainty and remaining tests, including isotope clocks, supernova time profiles, Galactic analogues and geometry. [Findings and equations](docs/SESSION-FINDINGS.md) · [All 117 iteration records](docs/SESSION-REGISTER.md) · [Inputs and commit history](docs/SESSION-ARCHIVE.md)

[Read the measurements](#what-changes-an-oxygen-measurement) · [Explore observing strategies](#which-field-should-we-observe-next) · [Run the analysis](#reproduce-a-result) · [Find a research branch](#research-map) · [Plan the next experiment](#continue-the-research)

## What changes an oxygen measurement?

ASAP uses *information distortion* (*dystorsja informacji*) for a change in an inferred result relative to a stated reference. For oxygen, the reference might be the same exposure processed twice, the same mix of galaxy types at two redshifts, or the same light divided into separate regions. Each comparison answers a different question. A dex is a base-ten logarithmic unit. The oxygen indicator here, O3N2, uses the relative strengths of hydrogen, oxygen and nitrogen emission lines. [Definitions and controls](docs/INFORMATION-DISTORTION.md)

| Comparison | What the observations show |
|---|---|
| **Process the same exposure twice.** Compare two spectral reductions with the sky and galaxy held fixed. | A correction learned on 358 SDSS exposures reduced the root-mean-square disagreement on 1,590 held-out exposures from 0.03129 to 0.01256 dex. This measures agreement between reductions. [SDSS/GAMA pilot report in Polish](asap-b0-pilot/RAPORT.md) |
| **Compare the same kinds of galaxy across redshift.** Use stellar mass and D4000, a spectral break sensitive to the stellar population, to define comparable classes. | Across a four-shell sample of 143,414 SDSS galaxies, the far-minus-near oxygen contrast was **+0.08709 dex** in the catalogue. It became **−0.02644 dex** in the 13 shared classes and **−0.04896 dex** after giving each class the same weight in both shells. [Calculation and intervals](docs/RESEARCH-TREE.md#measuring-distortion-in-b0) · [Workbook](results/sdss-sky/sdss-summary.xlsx) |
| **Combine light from the same gas regions in two ways.** Compute an oxygen estimate from summed fluxes, then subtract the Hα-weighted average of the individual estimates. | In 23,665 PHANGS regions the median galaxy difference was **−0.01598 dex** (95% interval −0.01873 to −0.01223). All 19 hosts gave a negative value. The median was also negative for 42 MaNGA galaxies and 256 eCALIFA galaxies. Their pixels and regional measurements sample different physical scales. [Survey comparison](iterations/I-0010.md#what-we-measured) · [Flux inputs and workbook](results/nebulae/README.md) |

**Note on the SDSS oxygen row, 28 December 2026.** The three values above are unchanged. In post hoc tests all 54 adequately supported variants of the O3N2 estimator remain negative, but the size depends on the abundance indicator (N2 gives −0.016 dex) and on line detection. A selection-robust N2 estimand gives bounds of [−0.147, +0.128] dex including sampling uncertainty, so it does not determine the sign. The contrast should not be read as a change in galaxy populations. [I-0133](iterations/I-0133.md) · [GAMA DR4 transfer feasibility](iterations/I-0134.md). A [preregistered MaNGA test](iterations/I-0141.md) finds that enlarging the measured radius from 1.44 to 4.03 kpc lowers O3N2 by 0.019 dex, 0.39 (0.28–0.54) of the contrast. This share is not additive and the SDSS seeing is not matched; the frozen rule reads it as undetermined.

**Note on the other two rows, 28 December 2026.** The values are unchanged and reproduce. The calibration is one constant offset (−0.028 dex) between the two pipelines, so it shows agreement, not accuracy. [I-0140](iterations/I-0140.md) The negative mixing difference is specific to O3N2: with an N2-only calibration and the same Hα weights the difference is positive by construction, and it is positive in the data. The result therefore does not show that integrated light lowers oxygen abundance in general. [I-0136](iterations/I-0136.md)

**What about a fingerprint on the sky?** A line's wavelength and its intensity carry different information. In SDSS we fitted a direction to nearby galaxies, then tested the oxygen-abundance pattern along that fixed axis on more distant galaxies from disjoint plates. The signed amplitude was +0.00122 dex (95% interval −0.00159 to +0.00402), leaving the direction unresolved. A separate measurement of the relative spacing of two oxygen lines in 141 spectra still needs independent wavelength calibration. Locating a cosmic center would additionally require a specified geometry and independent distance information. [Sky map and spectral-line tests](iterations/I-0009.md)

## Which field should we observe next?

Imagine that the full spectroscopic map is covered. Each visit reveals one field. The observer estimates the gas-mixing difference for the whole mapped galaxy. We can then uncover the archive and measure the error. A rule using a pre-existing Legacy Surveys *r*-band image gives more visits to radial groups where the light varies more between fields. The comparison rule uses the same geometry and the variation in covered field area. [Field definitions and observing rules](protocols/P-0010.md)

![NGC 628 with all 2,385 selected gas regions on the left and nine of its 18 fields revealed on the right](results/nebulae/ngc628.png)

Try three observing orders on this same galaxy. At nine fields, the estimates are −0.01864, −0.01574 and −0.01733 dex. The full-map value is −0.01710 dex. These are three views of one galaxy. [Three reproducible permutations of NGC 628](results/nebulae/README.md#three-observing-orders-for-ngc-628)

In the MaNGA survey comparison, the score is mean absolute error in the whole-galaxy mixing estimate. We average 100 orders within each galaxy, then weight galaxies equally. The percentages below give the reduction relative to the field-area rule.

| Observing budget | Image-guided error reduction, 102 galaxies | Replication, 49 fresh galaxies |
|---|---:|---:|
| 25% | 28.6% | 29.8% |
| **50%** | **43.1%** | **45.1%** |
| 75% | 62.1% | 67.0% |

At the prespecified 50% budget, the fresh-sample error fell from 0.001230 to 0.000675 dex. The paired gain was +0.000554 dex (95% interval +0.000278 to +0.000835), with improvement in 44 of 49 galaxies. All visits had the same virtual cost. Translating this into telescope hours requires actual pointing footprints, exposure times and overheads. [102-host results](results/nebulae/holdout/legacy.json) · [49-host replication](results/nebulae/feedback/feedback.json)

**Note on field selection, 28 December 2026.** The frozen results above are unchanged and reproduce. The comparator is a rule based on variation in field area. In post hoc runs at 8-spaxel field width it did worse than uniform random choice; at 16 spaxels it did not. Against proportional radial choice the saved reductions are 20.9% (102 galaxies) and 23.7% (49). When sampling stops at half of the footprint pixels instead of half of the fields, the image rule is 4–8% below uniform choice at 8-spaxel width, with intervals spanning zero. The value of the image beyond geometry under a realistic observing cost is not established. [I-0135](iterations/I-0135.md)

**Did reinforcement learning add anything?** Four candidate strategies differed in how strongly a newly revealed spectrum could affect the next choice. On 144 development galaxies, the lowest error came from assigning this feedback zero weight. That decision was frozen before the fresh sample was opened, so the selected strategy and the image-only rule made identical choices there. An earlier adaptive strategy also had 27.0% higher error than a simple Hα-based rule at half coverage. [Feedback experiment](protocols/P-0011.md) · [Hα comparison](results/nebulae/holdout/holdout.json)

The same framework can choose a photometric band, request a calibration exposure or stop observing. A natural data layout is galaxy × field × tracer, with uncertainties and a mask for measurements that have yet to be revealed. Which axes enter the decision depends on what the instrument can deliver in one visit. [Photometric bandit and data arrays](docs/BANDIT-TENSOR.md) · [Full RL tree](docs/RL-RESEARCH-TREE.md)

## Reproduce a result

Clone the main repository and run the commands from its root. The packaged analyses work with the direct submodules uninitialized.

```sh
git clone https://github.com/clickbytes/ASAP.git
cd ASAP
```

| To check | Run | Expected result |
|---|---|---|
| Model calculations and repository integrity | `node tools/check.mjs` with Node.js 20+ | 156 numerical assertions, 16 submodule pins, generated figures, demo checks and relative documentation links. |
| Change in the SDSS oxygen contrast | `python analysis/selection-distortion.py` | Prints six estimates from the packaged catalogue. The catalogue-minus-standardized contrast is +0.13605 dex. |
| Nebular selections and observing orders | `python analysis/nebulae/verify.py` | Independent SQL selection of 23,665 regions and verification of traces containing 3,308,700 field decisions. |
| Complete offline nebular replay | `python analysis/nebulae/reproduce.py` | Rebuilds 25 saved numerical products in a temporary directory, including the fresh-galaxy result. |

For the Python commands, first run `python -m pip install -r asap-b0-pilot/requirements.txt` in a virtual environment. The recorded nebular run used Python 3.14.7. After installation, the commands in the table read the packaged data offline. To rebuild from native files, follow the download and checksum instructions for the 990 source files (2.32 GB) and the separately packaged PHANGS catalogue. The SDSS ZIP has its own instructions and includes 160 spectra. [Nebular data guide and source credits](results/nebulae/README.md) · [Nebular calculation workbook](results/nebulae/nebular-research.xlsx) · [SDSS replay ZIP](results/sdss-sky/sdss-replay.zip) · [SDSS reproduction instructions](iterations/I-0009.md#reproduction-and-data-provenance)

## Research map

**[Stress tests of the headline results](docs/NEXT-STEPS.md)** (28 December 2026) · [Session record](docs/SESSION-2026-12-28-STRESS.md) · [Scripts and replay](analysis/p0143/README.md) · [Input data](docs/DATA-INPUTS.md)

**[Latest assessment across all six directions](docs/ROUND2-ASSESSMENT.md)** · [Interactive report and isotope calculator](docs/round2/report.html) · [Numerical follow-up](iterations/I-0132.md) · [Error comparison](docs/round2/redshift-grid.svg) · [Reproduction guide](docs/ROUND2-REPLAY.md)

In 32 new synthetic light paths, a correction common to every direction reduced raw velocity interpolation error by about 95%. It canceled completely when comparing directions at fixed redshift. On a real quasar footprint with simulated signals, three apparent threshold crossings disappeared when the fit allowed for the same redshift dependence. Run `python -B tools/check-followup.py` to verify the saved comparisons.

**[Six-direction follow-up](docs/ROUND2.md)** · [SDSS group comparison](iterations/I-0129.md) · [Isotope histories and prediction](iterations/I-0130.md) · [Sky interpolation and new light cones](iterations/I-0131.md) · [Full archive](docs/ROUND2-ARCHIVE.md) · [Replay guide](docs/ROUND2-REPLAY.md).

The SDSS group contrast missed its size benchmark. Catalogue role reduced squared prediction error by 0.059% after excluding shared plates. A synthetic isotope ratio admits two disjoint histories. A dipole-preserving interpolation reduced directional errors on two sets of simulated rays. Neither sky design met the sensitivity criterion. Run `python -B tools/check-round2.py` for offline controls and saved-result verification.

**[First results across all six directions](iterations/I-0128.md).** The fine-scale curvature rule in the original synthetic test limited sensitivity to at most about 19.54% under the assumed noise model. The same review checks how line predictions and galaxy forecasts depend on the observed fields and simulated volumes. Run `node tools/check-directions.mjs` to reproduce the summary.

[Six research flows](docs/DISTORTION-FLOWS.md) connect the next tests of clocks, sky patterns, chemical populations, gravity, structure across scales and measurement effects. Each diagram links prior evidence to controls, decision points and follow-up observations.

ASAP began with a question about whether the stability of a nuclear state changes with cosmic epoch. Its primary observational question today concerns how *populations* of matter evolve. P0 states that question and B0 tests predictions against measured galaxy properties. H0–H6 label the physical hypotheses and their alternatives. [Master research document](docs/MASTER-RESEARCH.md) · [Hypotheses and falsification criteria](HYPOTHESIS.md)

| Branch | Question and present evidence |
|---|---|
| **P0 / P0-M / B0 · Chemical populations** | How much do redshift, local environment and formation history tell us about a population at emission? The catalogue groups 57 candidate quantity families into 12 layers. The measured sensitivity to population selection motivates a comparison of group and isolated galaxies with matched coverage. [Parameter catalogue](docs/MATTER-EVOLUTION-PARAMETERS.md) · [Observational research tree](docs/RESEARCH-TREE.md) |
| **H0–H3 · Nuclear stability** | H0 holds dimensionless nuclear physics fixed at matched state and environment. H1 includes measured charge-state effects such as bare-ion Re-187 decay. H2 asks about cosmic-epoch dependence, H3 about time since preparation of a specific state. Under the frozen linear-drift model, zero of three selected energy thresholds crossed. [Nuclear physics](docs/PHYSICS.md) · [Screen results](results/screen.json) |
| **H4 · Material clocks** | What interval can a material record measure? Formation, renewal and reset allow different cosmic histories to produce the same mean tracer age. A clock needs an independently calibrated rate and starting event. [Inverse-time analysis](docs/INVERSE-TIME.md) |
| **H5–H6 / P0-F · Geometry and structure** | Can independent clocks and multiscale tracers distinguish a specified radial geometry from formation history? A local method recovered 76 of 400 strong synthetic signals. A pooled method recovered 400 of 400 and accepted all 400 controls with indistinguishable formation history. A center is a parameter of the tested radial models; standard FLRW cosmology has no preferred spatial center. [Tomography](docs/RADIAL-TOMOGRAPHY.md) · [Multiscale scan](docs/FRACTAL-FIELD.md) · [Benchmark](docs/B4F-CENTER-BENCHMARK.md) |
| **Material-history extension · Prebiotic observations** | Which measurement could distinguish two material histories with similar present composition? A separate lake-particle exercise replayed 100 orders on the same measurements. Classifying possible emission or absorption signatures would require measured spectra and abiotic comparisons. [Pilot and proposed extension in Polish](asap-b0-pilot/RAPORT.md) |

The interactive knowledge graph connects the pilot to related projects. Open the HTML locally after cloning, or import the GraphML into a graph viewer. The 16 repositories under `related/` are pinned research references. To inspect their direct snapshots, run `git submodule update --init`. The registry gives each project's role and exact commit. [Knowledge graph](graf-wiedzy.html) · [GraphML](graf-wiedzy.graphml) · [Submodule registry](docs/SUBMODULES.md) · [Dependency audit](docs/DEPENDENCIES.md) · [Local synthetic demonstrator](docs/index.html) · [Figure gallery](docs/figures/README.md)

The [six-hour research flow](docs/SIX-HOUR-RESEARCH-FLOW.md) and [decision log](docs/SESSION-2026-12-28.md) track tests of galaxy oxygen forecasts, radionuclide histories, survey comparability, and geometric sensitivity. The [replay guide](docs/SESSION-REPLAY.md) records the exact input encoding for the late-session runs.

## Continue the research

- **Field selection.** On an independent spectroscopic survey, compare the frozen image rule with radial and area-based allocation. Use real pointings and measure elapsed time to a fixed precision. MaNGA target ranks 1–320 have already contributed outcomes. [Research handoff](docs/AGENT-HANDOFF.md)
- **Population history.** Repeat the three SDSS population contrasts on independent spectra, then compare groups with isolated galaxies using the same mass and D4000 classes and a catalogue with measured completeness. [Environmental test design](docs/RESEARCH-TREE.md#the-next-discriminating-observation)
- **Sky fingerprint.** Specify the directional statistic, inject known signals into the actual survey footprint, and test the frozen direction or spherical-harmonic coefficients on independent sky regions and redshift shells. A geometry interpretation also needs an independent distance-sensitive measurement. [Observation protocol](docs/OBSERVATION-PROTOCOL.md) · [Roadmap](docs/ROADMAP.md)

**How to document a new test.** Before examining new outcomes, commit a protocol specifying the observable, units, baseline, sample split, budget and what result would change the conclusion. Record the input release, selection, missing observations and checksums. Then publish the calculation, uncertainty, negative results and a reproduction command in an iteration. Link the resulting claim to its protocol, data and code. P-0011 illustrates the whole chain. [Frozen question](protocols/P-0011.md) → [development losses](results/nebulae/feedback-fit.json) → [fresh-sample result](results/nebulae/feedback/feedback.json) → [interpretation and chronology](iterations/I-0010.md#chronology-and-verification)

### Research records

| Follow the development | Reports, in order |
|---|---|
| Nuclear states, clocks and geometry | [I-0001 · formulation](iterations/I-0001.md) → [I-0002 · thresholds](iterations/I-0002.md) → [I-0003 · clocks](iterations/I-0003.md) → [I-0004 · tomography](iterations/I-0004.md) → [I-0005 · consolidation](iterations/I-0005.md) |
| Multiscale fields and synthetic controls | [I-0006 · bounded scan](iterations/I-0006.md) → [I-0007 · local derivatives](iterations/I-0007.md) → [I-0008 · pooled profile](iterations/I-0008.md) |
| Galaxy observations | [SDSS/GAMA B0 pilot](asap-b0-pilot/RAPORT.md) → [I-0009 · populations and sky direction](iterations/I-0009.md) → [I-0010 · gas mixing and observing decisions](iterations/I-0010.md) |

Use the [claim ledger](claims/README.md) to trace an individual conclusion, the [source register](sources/README.md) for its provenance, and the [negative results](docs/NEGATIVE-RESULTS.md) for the scope of an exclusion. The remaining records cover the frozen designs, terminology, current status and repository conventions. [Protocols](protocols/) · [Glossary](docs/GLOSSARY.md) · [Model reproduction guide](analysis/README.md) · [Research state](research/state.json) · [Changelog](CHANGELOG.md) · [Contribution rules](AGENTS.md)
