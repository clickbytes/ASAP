# Can a stellar stable element calibrate P-0135's conserved reference?

2026-12-28 · Primary-observation feasibility assessment following [the independent inventory review](inventory-review.md). No held-out outcomes, spectra or new abundance fits. The conclusion is **go for measuring present elemental ratios; no-go for interpreting them directly as P-0135's calibrated inventory S** with the evidence examined here.

## Actual observational anchor

[Frebel et al. (2007), primary manuscript](https://arxiv.org/html/astro-ph/0703414), read at observations, age-error analysis and discussion, reports HE 1523−0901 U/Th/Eu-based chronometry with UVES R≈75,000 and 7.5 hours of observations. Its weighted age is 13.2 Gyr. Reported uncertainty contributions are 0.7 Gyr from observational fitting, 1.5 Gyr from atmosphere parameters and 2.7 Gyr from production ratios under a conservative correlated treatment. These components are not interchangeable independent clock measurements. The source identifies ESO programmes **275.D-5028** and **077.D-0453**; their current archive metadata were not queried here. This establishes a concrete spectroscopy route and an explicit production limitation, not a measured initial inventory.

The paper uses U II and Th II spectral features with atmosphere/synthesis models and stable r-process elements such as Eu. These are elemental abundance inferences from ionic lines. They must not be relabeled direct separate measurements of 235U and 238U. Mapping old-star uranium to predominantly surviving 238U is a physical interpretation requiring elapsed-time/production assumptions, not an isotope decomposition supplied by the elemental U line. Eu abundance is not a measurement of one conserved reference nucleus population with a known initial count.

The [already reviewed CS 31082−001 inputs](published_pair_sensitivity.py) provide another existing same-star U/Th and Pb/Th example, with explicit denominator covariance. They are reused anchors rather than another independent validation of a conserved reference. Total elemental Pb mixes inherited and radiogenic contributions and depends on daughter retention, as discussed in [Plez et al. (2004)](https://lucris.lub.lu.se/ws/files/4747584/624413.pdf), previously read at selected LTE/abundance passages. No source table is reproduced.

## Why present Th/Eu is not S

P-0135 defines `S = (Nslow/Nreference)_now / (Nslow/Nreference)_initial`. Spectroscopy can constrain the numerator ratio at observation, conditional on its observation operator. The denominator is an initial calibration. A theoretical production ratio supplies a model-dependent prior for it; it does not turn it into an independent measurement. Using the same theoretical yield and resulting clock age to assert S would recycle the assumed initial condition as confirming evidence.

Stable Eu avoids radioactive survival loss on the relevant timescale, but stability alone does not establish no subsequent production, no transport, unchanged surface sampling or shared compartment boundaries. A gas parcel enriched with newly synthesized actinides can also receive stable r-process material. That violates the particular P-0135 assumption that the reference receives no new production. Whether post-birth stellar photospheres remain a suitable record is a separate stellar-evolution/mixing/transfer question, not proof that the pre-stellar gas had only one production episode.

The scope also differs: an old individual star is an approximately coeval material archive under additional assumptions, whereas an evolving extragalactic region can contain continuous production, multiple cohorts and gas exchange. An abundance pattern in one star cannot directly calibrate a galaxy's total initial inventory or ongoing source cap. Common dilution cancels a present ratio only for matched material; it cannot reveal an unknown initial ratio.

For scale, a **hypothetical** initial-reference uncertainty of 0.1 dex alone multiplies inferred S by a factor 10^0.1≈1.259 in either direction. A nominal S=1.15 would then span approximately 0.913–1.448 before measurement errors. This is a unit-conversion illustration, not a published HE 1523 error estimate or a new recalculation of P-0135's age branches. It shows why exact synthetic S values cannot silently substitute for uncertain production priors.

## Concrete go/no-go and next measurement

**R2-01-R02.** The inspected primary stellar evidence supports observationally accessible present U/Th/Eu abundance combinations but does not independently calibrate the initial slow/reference ratio, reference conservation and source cap required for P-0135. Status: bounded evidence assessment. Falsifier: a traceable, independent initial-ratio calibration and demonstrated reference/source accounting for the same material would remove this specific blocker. Missing such evidence is not proof that no suitable material can exist.

Go: audit metadata for the named HE 1523 programmes, then, under a separately frozen protocol, assess whether the present U/Th and Th/Eu likelihoods, atmosphere nuisance and correlated systematic errors are reproducible. Multiple ratios sharing U or Eu require a joint covariance; a small weighted fitting uncertainty does not establish small production uncertainty. No new spectrum is opened by this proposal.

No-go now: plug present Th/Eu or a normalized solar pattern into exact S=0.8, 1.15 or 1.7 and claim that the real star selects one synthetic age branch. Nor may a present U elemental abundance be substituted for the synthetic 235U/238U final ratio 0.08. The isotope observables and independent normalization are different.

A real test of the conserved-inventory principle needs a system with independently constrained formation/reset, initial abundance ratio, source/removal history and a corresponding isotope-resolved observation. Laboratory/material reference systems may permit such calibration, but their closure and accounting must be established separately and do not automatically transfer to stars. Until that is available, retain P-0135 as a conditional identifiability demonstration and use stellar evidence to constrain production models rather than claim their nuisance freedom has disappeared.

No new numerical likelihood or empirical score was run. Source reading levels above are excerpts, not a comprehensive review of current nucleocosmochronology or proof of absent archival alternatives. No H0–H6 status changed.
