# B4-F — first center-identifiability benchmarks

**2026-12-10; synthetic pilot only.** [I-0007](../iterations/I-0007.md) and [I-0008](../iterations/I-0008.md) follow [P-0004](../protocols/P-0004.md) and [P-0005](../protocols/P-0005.md), committed separately before their corresponding new computations. P0 remains ASAP's principal objective. These tests are on two age-like scalar fields, not observed galaxies or a relativistic solution with a physical center. No measured distance to a center.

![Benchmark outcomes](figures/13-center-benchmark.svg)

## Setup

Use a flat FLRW reference comoving patch (H0=67.4 km/s/Mpc, matter density .315, radiation density .000092, flat Lambda remainder). The reference distance/lookback integrals are tabulated by midpoint quadrature in redshift, interpolated by distance. Synthetic ages at emission are corrected with exactly the same reference lookback function used to generate them. This deliberately idealized observation operator tests failure modes of the inverse, not whether FLRW or LTB describes real observations. There is no real survey mask, correlated measurement/calibration error, astrophysical formation prior, lensing or relativistic alternative light cone.

Eight patch anchors (coordinates ±2 Gly) are split by sign product into four discovery and four held-out patches. Observe field A in discovery and B in held-out, at finite-difference scales h=.7 and 1.4 Gly, using 19 independent-noise evaluations per stencil. A and B have base ages 12.5 and 12.1 Gyr, with optimistic independent Gaussian error .001 Gyr per sample (including repeats). The injected candidate center is randomly oriented, radius uniformly 3–5 Gly. A radial scalar residual is not a dynamical origin of expansion. Both scripts use 400 trials per label, 10 labels and distinct seed bases; R1/F-shared and N0/N0-uncorrected are paired controls, not independent samples. Across both methods there are 8,000 scenario-trial evaluations (not independent universes). Fixed definitions and thresholds are in the protocols.

## Results

| Scenario | B4-F1 naive single-patch acceptance | B4-F1 guarded acceptance | B4-F2 pooled quadratic acceptance |
|---|---:|---:|---:|
| N0: Homogeneous + noise, corrected | 371/400 | 0/400 | 0/400 |
| N1: Correlated nonradial local structure | 298/400 | 0/400 | 0/400 |
| N2: Anisotropic ellipsoid | 398/400 | 0/400 | 0/400 |
| N3: Two local Gaussian structures | 294/400 | 0/400 | 0/400 |
| F-shared: Shared radial formation-history nuisance | 400/400 | 76/400 | 400/400 |
| F-independent: Radial A, unaffected homogeneous B | 400/400 | 0/400 | 0/400 |
| R1: Injected common quadratic radial residual | 400/400 | 76/400 | 400/400 |
| R2: Injected nonquadratic radial residual | 399/400 | 0/400 | 0/400 |
| Rweak: Weak quadratic residual (0.1 amplitude) | 367/400 | 0/400 | 400/400 |
| N0-uncorrected: Homogeneous with lookback not corrected | 400/400 | 400/400 | 0/400 |

Rates for count 0/400 have Wilson 95% upper endpoint 0.951%; 400/400 have lower endpoint 99.049%. The 76/400 B4-F1 R1 rate is 19.0% (Wilson 95% interval 15.46–23.13%). These are conditional scenario-level Monte Carlo intervals, not a population-wide false-positive bound or astronomical confidence interval. Classes share seeds, and shared-formation is an exact paired construction.

### I-0007: local finite-difference gradient/Hessian guard

Use S, grad S, K (Hessian), u=grad S/|grad S|, P=I-uu^T and lambda_t=tr(PKP)/2. At each anchor recover C=x-grad S/lambda_t. Require sufficient gradient/curvature magnitude relative to noise, small normalized tangent anisotropy and mixed curvature, and multi-scale coherence. Form a discovery center from eligible A estimates, then freeze it and demand agreement with B at disjoint held-out patches.

**Failed prespecified sensitivity gate:** R1 was accepted in 76/400, below 80%. All four corrected null classes N0–N3 gave 0/400 guarded acceptances, despite naive single-patch acceptance in 371, 298, 398 and 294 cases respectively. F-independent was rejected 400/400; F-shared exactly matched R1. The filter is not ready as a general detector. Noise amplified by local differencing and the fixed eligibility criteria is a plausible contributor to low sensitivity; this pilot does not isolate those contributions. R2 and Rweak accepted 0/400. No threshold was retuned.

For accepted R1 cases only, median center-position error .26448 Gly; p90 .36607 Gly. Conditioning on acceptance matters. Uncorrected N0 passed 400/400 and yielded median candidate distance .01546 Gly from the observer, with p90 .02610 Gly. Ordinary lookback can generate an apparent radial age field centered on us. Exact known correction removed it in this toy. This is a warning about observation geometry, not evidence that we occupy a physical center.

### I-0008: pooled quadratic profile

After the first negative result, freeze a more restricted estimator and use fresh seeds. Fit 152 A measurements to S_A=a_A+b_A |x|²+l_A·x by ordinary least squares with known sigma. Require b_A<0, curvature significance >=5, candidate |C|<=10 Gly and reduced residual chi-square <=1.5. Candidate C=-l_A/(2 b_A). Freeze C and use 152 B measurements in held-out patches to fit only intercept and curvature in S_B=a_B+b_B |x-C|², with sign, significance and residual checks. This is a held-out fixed-center adequacy check with two nuisance coefficients fitted on B; not a fully untouched prediction of absolute ages or an exact chi-square calibration integrating uncertainty in C.

All targeted toy gates passed: R1 400/400 and each corrected N0–N3 plus F-independent 0/400. Rweak accepted 400/400. R2 rejected 400/400: the logarithmic radial field is outside the chosen quadratic family. The result is a sensitivity/specificity demonstration conditional on a correct, tightly restricted family and optimistic noise. It is not a universal improvement in general radial inference.

Accepted R1 median position error .003897 Gly, p90 .008690 Gly; Rweak median .039052 Gly, p90 .085138 Gly. These are synthetic errors relative to known injected truth; not a confidence region or observational precision. F-shared was accepted 400/400, with exactly the same observations and inferred centers as R1; uncorrected N0 was rejected because the lookback radial shape fails the restricted quadratic residual test in this setup. That does not make the estimator immune to all wrong light-cone or formation models.

## Strongest result: nonidentifiability

A radial geometry residual and a spatially varying common formation/reset history can produce exactly the same two age-like fields. If observational probability distributions are identical, no estimator based only on those data can distinguish them. This is a constructed counterexample, not a claim that real formation histories always mimic geometry. A successful held-out spatial fit, even on a second tracer, is insufficient if both share the same latent history.

This refines CMAT: distinguish a center of a fitted scalar profile from a center of geometry, and both from a physical launch point or global boundary. A radial profile can be local or observational. Age gradients can still constrain joint models when independent geometry and formation observations break the degeneracy.

## Next gate B4-F3 (proposed, not executed)

1. Define a physically consistent n=3 no-preferred-center cosmology with structure, formation and observation likelihood, and a finite regular radial alternative, e.g. a declared LTB family where applicable. Solve each model's own redshift and light-cone observables; do not correct with FLRW and then claim independent geometry inference.
2. Add at least one independently calibrated geometry-sensitive observation (distance-redshift relations, transverse versus radial BAO, lensing/velocity fields, kSZ, redshift drift where viable) with explicit nuisance and source covariance. These need a forward geometry model; merely inventing a third scalar with the desired signal is not evidence. Compare different matter histories and geometry using the same nuisance flexibility.
3. Register smoothing, derivative uncertainty, selection masks, sky/redshift holdouts, profile family, score and uncertainty coverage before fitting. Test false positives under correlated measurement/formation/structure, multiple candidate centers, and profile misspecification. Use new seeds and independent data. Report power, coverage, nonidentifiability and computational cost.
4. Proceed to actual data only after adequate mock calibration and independent validation. The separate primary P0/B0 abundance work must not be postponed in favor of an unsupported center claim. A concurrent B0 pilot import is preserved; its scientific results are not audited or repeated by these experiments.

See [P0-F](FRACTAL-FIELD.md), [P0](REDSHIFT-MATTER-EVOLUTION.md), [B4-F1](../results/fractal/b4f1.json), [B4-F2](../results/fractal/b4f2.json), and [analysis](../analysis/fractal/README.md). Both stored scripts were fetched and re-executed in a JavaScript isolate, yielding exact saved JSON (55 and 26 software assertions). No independent Node/CI run, real-data fitting or full visual QA in this work.
