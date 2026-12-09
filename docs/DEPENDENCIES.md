# clickbytes laboratory audit — 2026-12-09

Public repositories were enumerated in the previous conversation; here the most relevant records were re-read through the GitHub connector, and the blob IDs below identify the inspected documents (not commit hashes or independent replications). Links point to the current branch; the stored blob ID identifies the reviewed version. No sibling repository is modified. The original audit preceded submodule registration. Current direct commit pins are documented in [SUBMODULES.md](SUBMODULES.md); historical reviewed blob IDs below remain unchanged. Review licenses before code/data reuse.

| Project and source | Reviewed blob SHA | Role / boundary |
|---|---|---|
| [NICEIL I005](https://github.com/clickbytes/NICEIL/blob/main/research/iterations/I005.md) | 52cd22d44a5ca78cd361d4ab101b99894f4f3af0 | 342/7485 (4.57%) disagreement on single-particle separation masks; 149/7156 (2.08%) on two-particle masks. Model disagreement is not a time effect. |
| [NICEIL master brief](https://github.com/clickbytes/NICEIL/blob/main/NICEIL_MASTER_RESEARCH.md) | e8817cbafa4933f686cb856dff2791e5c95c882d | Nuclear configurations, multiple domains, separation energy versus lifetime. |
| [BABE I-0014](https://github.com/clickbytes/BABE/blob/main/iterations/I-0014.md) | 3ed3ce5b0f277f56880a5d348fdaf5a3d515465d | 2484 experimental A>=16 binding energies, RMS 3.313 MeV, a_C=0.695 MeV. Baseline only. |
| [BABE Q-0009](https://github.com/clickbytes/BABE/blob/main/questions/Q-0009.md) | 91ee5db4d720f9da99ea3fcd138c21060e01aa52 | Use evaluated masses when model accuracy is insufficient. |
| [SEED](https://github.com/clickbytes/SEED/blob/master/docs/seed-function.md) | 71530df177fdaa9623c9ddf461c94e5821a0bce0 | Dimensionless parameters and held-out predictions. No seed found; RG running does not imply cosmic evolution. |
| [Objectivity correspondence](https://github.com/clickbytes/SPECIAL-THEORY-OF-OBJECTIVITY/blob/main/docs/correspondence.md) | eccf8c36b82851e9c4cc9fd5168b6e4b6beca0b9 | O6: v/Lambda_QCD may drift; EEP and clock tests. O6 is not empirically confirmed. |
| [MATTER I-0033](https://github.com/clickbytes/MATTER/blob/main/iterations/I-0033.md) | a5cb96872e402585ab2a5a4e6831ede3585c4147 | Source ancestry benchmark; 56/66 pairs shared roots in the constructed NICEIL case; SQL/Datalog/core comparison. Avoid double counting. |
| [time-matters](https://github.com/clickbytes/time-matters) | b053d96e18b4babd931d7600dce0eff833bd1b41 | Distinguish proper time, clock reference, observable rate factors. |
| [mass-confusion](https://github.com/clickbytes/mass-confusion) | 6728c20fe4261e17f8a6a67c8a8dbb255394e2c3 | Composition-dependent scales and neutron lifetime; hypotheses not evidence. |
| [GERG](https://github.com/clickbytes/GERG) | 415d8651a9d2774bc11a5fb9423ebc6e499a15ea | Observational-window forward modeling, selection, astrophysical nuisance. |
| [half-life-3](https://github.com/clickbytes/half-life-3) | 3c25ac8b4da56551a2fdc12d8342d5966e6405e3 | Radiocarbon chronology and independent clocks, not evidence of variable decay. |
| [fate-of-carbon](https://github.com/clickbytes/fate-of-carbon) | 533aa44ada4815e485ad7dfc0b04e02fbfaf6b10 | History of carbon and abiotic/biotic provenance; downstream use, not a nuclear theory. |
| [FORMULA-OF-LIFE](https://github.com/clickbytes/FORMULA-OF-LIFE) | 30ddab5f6c23a08788ebc0692629464b5a4fad5e | Population balance analogy; no biological inference from nuclear stability. |
| [time-will-tell](https://github.com/clickbytes/time-will-tell/blob/main/HYPOTHESIS.md) | 78fa057e15342aa7fbde98e0368fea8dfe83829c | Empty hypothesis statement when inspected; ASAP is the requested destination instead. |

## Proposed interfaces

SEED/OBJECTIVITY supply theta basis and candidate trajectories (no forced dependency on speculative physics); NICEIL supplies channel and state schema plus mass model; BABE supplies conservation-constrained reaction network; MATTER supplies provenance and context; GERG supplies observation likelihood; half-life-3 and fate-of-carbon use only validated bounds downstream. ASAP owns response kernels, epoch inference and falsification. No duplicate nuclear database or generic relational VM should be created here.

## Reverse-direction integration

The inverse branch shares time-matters' relational-clock question and Objectivity's separation of physical differential ratios from units. BABE contributes formation/reset histories and NICEIL state-specific responses; the same observed isotope population must not be simultaneously used to calibrate its age and independently test that age. GERG's observational-window methods are important for coeval galaxy selection and formation-age biases. ASAP must not duplicate time-matters' foundational programme; it owns tests of matter records as cosmological clocks and the link to nuclear stability. No repository other than ASAP was changed.

## Consolidated division of work

![Architecture](figures/10-architecture.svg)

ASAP owns the cross-layer response/age/geometry inverse and the explicit negative controls. CMAT is a working internal module label, not a new repository. The master synthesis maps all current branches; [observation protocol](OBSERVATION-PROTOCOL.md) defines proposed data contracts. All 16 direct reference submodules have now been pinned (see [SUBMODULES.md](SUBMODULES.md)). Pinning does not implement the interfaces or verify license compatibility. Do not duplicate NICEIL's nuclear database, BABE's forward simulator, MATTER's relational engine or time-matters' foundational programme.

## Additional direct references

NOVA, quasars and time-matters-paradox-studies were discovered in upstream `.gitmodules`; they are pinned separately to avoid expanding repeated nested trees. Dessert and time-will-tell are explicit supporting/historical references rather than required solvers. [Full registry and nested checkout policy](SUBMODULES.md). No sibling repository is modified.
