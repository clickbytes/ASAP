# Proposed follow-up: metadata-first external clock controls

2026-12-28. **Uncommitted design only; not preregistered and not scored.** This note follows the completed metadata/identity audit in [the direction report](../../../docs/round2/01.md). No new empirical thresholds or predictions are sealed by this file.

## A. Resolve the observation operator before selecting a score

1. Establish exact ZTF SN Ia DR2 artifact identity, full byte checksum, data terms and authoritative time span. The inspected artifact's footer spans 2018-06-19 to 2021-02-28, differing from the paper's stated interval. Explain the difference before choosing a subset. Keep any local source archive outside the checkout; export only aggregates until redistribution rights are clear.
2. Verify quality-bit definitions and the 0–63 readout-channel convention against native release documentation. Match sky coordinates through actual detector footprints and chip gaps. A central field coordinate alone is not proof that a source was observed. Do not count 64 quadrant rows as 64 independent exposures. Preserve exposure-level calibration covariance and weather/season dependence.
3. Inventory all usable opportunities, including forced nondetections, independently of measured flux. Retain observer MJD, band, detector, exposure block, quality, zeropoint, limiting magnitude and declared uncertainty model. The MJD FLOAT encoding has 337.5-second resolution at the observed date range; preserve this rather than inventing additional timing precision.
4. Report observer-day distributions of total visits, signed pre/post support, largest gap, near-peak opportunities, seasonal edge distance and limiting magnitude by band, field and broad redshift stratum. Redshift and coordinates may be metadata, but SALT `t0`, `x1`, `c`, fit probability and coverage flags are derived. Do not use them to choose a supposedly outcome-blind cohort. If an approximate peak must enter, disclose its derivation, retain its covariance and vary/refit it in all injections.
5. Before any empirical contrast, check cross-survey object and calibration ancestry. Different survey names do not prove independent objects or calibration. The general IRSA ZTF 'DR2' and the dedicated SN Ia 'DR2' are different releases.

The [skysurvey DR2 example](https://skysurvey.readthedocs.io/en/latest/analysisexamples/ztf_volumelimited_rates.html) independently presents the same archive count and applies per-band noise inflation. This is published prior information, not independent measurements. Verify the inflation's provenance and scope before reusing it. The logged point-source depth is not a full host-background/difference-flux uncertainty model. Keep source Poisson noise, sky noise, exposure calibration and template/reference covariance distinct in the forward observation operator. Do not copy the tutorial's rest-phase selection into an observer-time scaling test without auditing the induced null assumption.

## B. Make spectral support explicit

The historical 3800–5700 Angstrom band-center cut is a reference for transfer diagnostics, not a newly optimized window. At the ZTF metadata wavelengths it provides two-band overlap only around z=0.117–0.249. Count actual qualifying objects and off-block training pairs before claiming an estimable wavelength correction. Do not infer this count from the public sample size.

A scalar effective wavelength does not confine broad-band photons to a fixed rest window. Either label the approximation and propagate a spectral-family nuisance, or define a common rest response with a forward spectral model and calibration validation. Broad-band flux cannot simply be clipped to the desired wavelengths. Include alternative source spectra, phase-dependent features and detector response; a matched generate/fit template alone is insufficient validation.

Keep wavelength conversion `lambda_rest=lambda_obs/(1+z)` separate from time conversion. Fit widths in observer days. If a null-based rest-time window is used for scheduling, simulate its selection under every tested timing law; otherwise the proposed measurement can import the relation it seeks to test.

## C. Synthetic controls after a separate implementation/protocol freeze

Use the same event identities, schedules and noise realizations in paired controls. Specify seeds, synthetic population distribution, primary contrast, support budget and numerical tolerances in the future committed protocol, not after inspecting outputs.

- Common stretch with no intrinsic differential trend; both signs of differential stretch as recovery controls.
- Distinct rise/fall wavelength dependence with no redshift evolution, including curved and phase-dependent spectral response, plus a matched-profile baseline.
- Observer-time cadence thinning independent of intrinsic shape, then season-correlated missing blocks and explicitly labeled shape/peak-error or trigger correlations. Independence and correlation arms answer different questions.
- Peak initialization from independent information where possible; otherwise fit/marginalize the same peak nuisance in all arms. Vary nominal peak error without selecting its distribution from the test outcomes.
- Fixed observer-time fitting bounds and identical support predicates; report failed fits, no-band events, early/late losses and events with no geometric opportunity.

For every control retain three quantities on a common cohort: the input population shape contrast, the true-on-retained contrast, and the fitted-on-retained contrast. Their differences distinguish population selection from fitting error. Also retain geometric width and rise/fall covariance. Hold out observing blocks for wavelength calibration and use block-aware uncertainty; source noise, weather and exposure calibrations are correlated.

Do not tune to the DES point estimate or ask only whether one chosen synthetic slope matches it. First ask whether the estimator recovers declared controls and whether the support is sufficient. A later empirical replication requires a separately committed selection and score, untouched outcome access and a claim scope limited to observer-time profiles.

## Candidate fallback sources, checked only at documentation level

The [MAST PS1COSMO archive](https://archive.stsci.edu/prepds/ps1cosmo/) describes Jones et al. four-filter light curves in FITS/SNANA alongside separate Scolnic/Pantheon cosmology products. It is an alternative if ZTF cannot provide wavelength/field support. Do not accidentally ingest a combined Pantheon distance table as independent raw photometry. Object overlap, complete observing opportunities, exact release and data terms remain unverified.

The [SDSS-II archive](https://www.sdss4.org/dr15/data_access/supernovae/) links supernova light curves and spectra. Its source documentation says that survey scans include poorer observing conditions than the main survey. It could supply a separate detector/cadence comparison, but completeness and calibration still need an operator. Neither fallback was downloaded or selected by any clock result in this audit.

The [CSP data page](https://csp.obs.carnegiescience.edu/data) explicitly advertises Creative Commons BY terms and filter definitions. This is a documentation lead, not a verified version-specific redistribution decision or a demonstration of enough redshift leverage. No CSP files were downloaded.
