# P0-F / H6 — Multiscale matter, fields and geometry

**Status: exploratory extension, 2026-12-10.** P0 remains ASAP's principal objective: redshift-conditioned, probabilistic reconstruction of matter populations. This module adds multiscale descriptors of matter distribution and field geometry, not an assumed replacement for FLRW, established extra spatial dimensions, a discovered force, or a measured location in the Universe.

## 1. Why this belongs in ASAP

P0-M enumerates 57 baseline quantity families. Many are correlated with structure formation, density, radiation, transport and gravitational dynamics. A redshift-conditioned population model can mistake these environmental effects for a universal material-age trend or an intrinsic change of nuclear rates. The proposed extension asks whether scale-dependent structure descriptors improve held-out predictions of composition and material clocks after these effects are modeled, and whether a shared residual could inform a constrained geometry model. This is a new feature layer on the existing forward/inverse pipeline, not a second nuclear simulator.

Distinguish four uses of dimension: number k of selected variables, spatial dimension n in a mathematical model, effective enclosed-mass exponent D_M, and generalized fractal dimension D_q of a tracer measure. None is automatically another. In physical tests use n=3 unless a separate theory specifies a different geometry and observable predictions. Do not equate spatial and temporal scaling.

## 2. Bounded analytic scan (I-0006)

For a spherically symmetric effective mass profile M(<r) = M0 (r/r0)^D, use generalized Newtonian Gauss-law gravity, absorbing geometric factors in G_n. This is a conditional, weak-field model, not an exact relativistic cosmology. Define rho_star=M/r^n, g=G_n M/r^(n-1), E_t=g/r, v_g=sqrt(gr), omega_g=sqrt(E_t), tau_g=1/omega_g. The 12 scanned quantities are r, M, rho_star, g, E_t, v_g, omega_g, tau_g, G_n, c, H, T. G_n has dimensions L^n mass^-1 time^-2. E_t denotes the magnitude of the transverse component of a spherical potential Hessian, not an arbitrary tidal tensor. Hold H,T,G_n,c fixed in the radial scaling test.

All ordered tuples with k=3..6 were enumerated once. For commutative monomials test each unordered subset and each nonzero exponent assignment in {-2,-1,1,2}, independently for n=3..6. There are 773,520 ordered tuples, 2,431 subsets and 18,946,048 tested monomials. This is exhaustive **only for that finite search space**, not all combinations of the 57-family catalogue or all possible functions.

| n | Tested | Dimensionless | Algebraic identities | Reduced nonidentity rays |
|---:|---:|---:|---:|---:|
| 3 | 4,736,512 | 10,768 | 710 | 49 |
| 4 | 4,736,512 | 10,134 | 614 | 49 |
| 5 | 4,736,512 | 9,718 | 534 | 49 |
| 6 | 4,736,512 | 9,670 | 524 | 49 |
| Total | 18,946,048 | 40,290 | 2,382 | Not additive as independent laws |

The dimensional matrix has rank 3; the six primitive quantities r,M,G_n,c,H,T are independent by definition of the toy model. Every dimensionless monomial reduces to powers of three independent groups:

$$\Pi_C=\frac{G_nM}{c^2 r^{n-2}},\qquad \Pi_U=\frac{Hr}{c},\qquad \Pi_A=HT.$$

Here T is cosmic age, not temperature; H is the declared background expansion rate, not the characteristic gravitational frequency omega_g. The 49 rays are equivalence classes modulo integer power/inverse, not independent physics. A monomial Pi_C^p Pi_U^q Pi_A^s has log-scale slope p(D-n+2)+q under the frozen assumptions. Root counts reflect the combinatorial construction and do not supply statistical evidence for a physical fractal dimension.

The familiar radial exponents follow:

$$g\propto r^{D-n+1},\qquad E_t\propto r^{D-n},\qquad \omega_g\propto r^{(D-n)/2}.$$

| n | Logarithmic potential (D=n-2) | Constant acceleration magnitude (D=n-1) | Constant density/frequency (D=n) |
|---:|---:|---:|---:|
| 3 | 1 | 2 | 3 |
| 4 | 2 | 3 | 4 |
| 5 | 3 | 4 | 5 |
| 6 | 4 | 5 | 6 |

The constant-g case D=n-1 follows from the model, not from fitted astronomical data. A radial D=2 profile in n=3 has a central density cusp requiring a regular core; its acceleration is inward. In a finite spherical system, the Newtonian exterior falls as r^(1-n) irrespective of the interior scaling. A spherical exterior shell has zero net Newtonian force in its cavity. Neither exterior field nor a constant inward acceleration explains accelerated expansion. An infinite fractal or arbitrary nonspherical multifractal requires separate boundary and field equations.

The earlier observation H(t)=2/(3t) is the flat, pressureless, Lambda=0 FLRW solution. H is not generally a hyperbola when other components contribute; even in that special case the dependence is temporal, not a distance to a center.

![Scaling and inverse geometry](figures/12-fractal-field.svg)

## 3. Replace one constant exponent with measured, multiscale descriptors

For a declared mass estimator and spatial window define

$$D_M(r,t)=\partial_{\ln r}\ln M(<r,t).$$

For the spherical Newtonian model at fixed epoch, the exact local log-slope identity d ln g/d ln r = D_M - n + 1 holds even when D_M varies with scale. If H is allowed to be spatially dependent, derivatives of Pi_U and Pi_A also acquire derivatives of H and T where appropriate; the scan's frozen-H,T cancellation formula cannot simply be reused. A radial mass exponent around an assumed center differs from a counts-in-spheres correlation dimension averaged around tracers and from a multifractal spectrum. Do not infer the mass dimension from galaxy counts without bias, mask, redshift-space distortion, luminosity/selection and lensing modeling.

Prior art is substantial: field-fractal cosmology (S37) proposes a D=2 gravitational-redshift scenario; the BOSS DR12 analysis (S38) measures approach to large-scale homogeneity in galaxy counts, and eBOSS DR16 work (S39) analyzes the multifractal spectrum of quasars. Buchert averaging (S40) already includes backreaction of inhomogeneities on domain-average expansion. These are reasons to test, not to claim an overlooked law. In particular S38 reports tracer D_2 reaching 2.97 at 63.3 +/- 0.7 h^-1 Mpc under its specific estimator/sample/model, and compatibility with 3 beyond 300 h^-1 Mpc in its redshift bins. This disfavors a naive universal galaxy-tracer D=2; it is not a direct measurement of the total mass profile D_M around a unique center. S41 finds Type Ia light-curve durations consistent with the expected (1+z) stretching; alternatives must predict the full observed time and distance behavior, not just a low-z redshift slope.

## 4. Generalized CMAT inverse and its guard

For an exactly radial twice-differentiable scalar S(x)=F(|x-C|) on a flat common-epoch spatial slice, write r=|x-C| and u=(x-C)/r. Then

$$\nabla S=F'(r)u,\qquad K=\nabla^2S=F''(r)uu^\top+\frac{F'(r)}r(I-uu^\top).$$

K here is the Hessian matrix (not the scalar Laplacian). If the gradient and transverse eigenvalue lambda_t=F'(r)/r are nonzero,

$$C=x-\frac{\nabla S}{\lambda_t},\qquad r=\frac{\|\nabla S\|}{|\lambda_t|}.$$

This extends I-0004's quadratic profile inverse to other radial profiles; it does not eliminate the need for symmetry or independent calibration. The original scan evaluated seven profiles, five radii, 20 trials and four spatial dimensions: 2,800 synthetic cases. The maximum finite-difference relative error is 2.2955124e-7, and a synthetic 10% gradient contaminant gives median relative center-position error 0.1. The errors are relative to the injected radius, not astronomical precision.

The trace-based estimator computes a number even for many nonradial fields. For u_hat parallel to grad S, let P=I-u_hat u_hat^T. A necessary local radial consistency condition is

$$PKP=\lambda_t P,\qquad PKu_{\rm hat}=0,$$

with lambda_t=tr(PKP)/(n-1). The new guard script tests these residuals normalized by the Frobenius norm of K. It also checks a stronger counterexample: add a cubic perturbation whose first and second derivatives vanish at one point. A nonradial field then passes the local tests and returns the same center as a radial field there, but not at another location. In all four n values the ellipsoid produces a false center, and the cubic defeats one-point testing. **32/32 exploratory guard assertions passed.** Thus local symmetry tests are necessary, not sufficient. In real inference require coherent center estimates over multiple disjoint spatial patches, scales and independently calibrated fields, propagating correlated derivative/selection uncertainties; even that must be compared with a realistic no-center null. Near-zero gradients/eigenvalues are ill-conditioned and should yield non-identifiability. Curved spatial geometry requires covariant derivatives and distance geometry; the Euclidean inverse cannot be applied directly to redshift-space data or a past light cone.

## 5. Integrate with P0, P0-M and CMAT

Maintain the original 57-family catalogue and append a separate derived/observational extension registry, not new fundamental degrees of freedom. Introduce only measurable or explicitly latent multiscale quantities with a defined smoothing window and uncertainty. See the [extension manifest](../research/fractal-parameters.json).

- B0/P0: establish standard-physics prediction of independently held-out abundance or spectral targets given redshift, stellar history, gas and environment. Add scale-dependent mass/tracer descriptors as candidate feature groups; compare against an equally flexible standard null. Any gain can reflect ordinary structure formation, not new laws.
- P0-M: use the Pi basis for dimensional screening and avoid counting derived identities as independent inputs. This basis does not reduce the entire 57-family catalogue to three variables.
- B1/NICEIL/BABE: validated nuclear response and material histories precede any coupling from field structure to intrinsic nuclear stability. Do not make abundance variation evidence for H2.
- B2: use calibrated independent material clocks; control formation age, population renewal, ionization and temperature. Infer any residual jointly with astrophysical nuisance models.
- B3/CMAT: add scalar-gradient/Hessian and scale-dependent expansion diagnostics to the existing joint geometry likelihood; require null simulations, cross-patch consistency and holdout sky regions.
- H6c alternative dynamics: only after specifying a regular relativistic or otherwise covariant model with a physical field, stress-energy/boundary conditions and light propagation, compare redshift-distance, time dilation, CMB, BAO, lensing, kSZ, structure growth and (when available) redshift drift. A finite exterior, preferred center, expansion shear or backreaction is not inferred solely from D_M.

Submodule interfaces (proposed): GERG models the observation window and correlated sky selection; MATTER tracks units and provenance; BABE and NICEIL supply formation and nuclear state/response models; time-matters and Objectivity distinguish proper/relational time and physical dimensionless coupling; SEED screens independent parameters; quasars is an astrophysical context reference, not a calibrated absorption catalogue. No changes to the 16 gitlinks or upstream projects.

## 6. Next experiment B4-F (proposed, not executed)

Before fitting real data, build common-epoch synthetic fields and corresponding past-light-cone mocks. Compare homogeneous background plus correlated local structure, anisotropic/multiple-center fields, tracer bias and formation gradients against a finite regular radial model with injected signal. Pre-register observable scales, derivative estimator and smoothing, covariance, selection, held-out patches and false-center criteria. Measure false-positive rate, recovery coverage, degeneracy and incremental predictive gain. A failed geometry test does not invalidate P0. If an external-field model has no independent observable or violates established tests, stop that branch. Keep conventional n=3 null first; n=4..6 remain mathematical exploration.

## 7. Reproduction and limits

The [original Python scan](../analysis/fractal/scan.py) and [summary](../results/fractal/summary.json) are byte-identical to the supplied ZIP. The complete scan was rerun on Python 3.13.5 / NumPy 2.3.5; four tabular outputs and JSON summary matched exactly after decompressing GZIP. The [checksum manifest](../results/fractal/reproduction.json) allows regeneration of all 826,334 table rows (773,520 + 40,290 + 9,724 + 2,800). Large generated tables and original archive are not committed; regenerate them using the [analysis instructions](../analysis/fractal/README.md). GZIP header timestamps are not part of the content checks. The new [guard script](../analysis/fractal/radial_guard.py) was separately executed and is synthetic.

No real galaxy, lensing, CMB, nuclear age or tidal-field data were ingested. There is no empirical fit, new discovery, covariant exterior-field solution, or estimate of our actual distance to a cosmic center. The previous negative results N01–N12 remain intact; H6 is an exploratory branch, not a replacement of P0 or H0.

## B4-F1/F2 completed synthetic pilots (I-0007/I-0008)

The next experiment above has begun with restricted ideal-correction 3D mocks, not a fully realistic survey or a relativistic alternative. [Benchmark report](B4F-CENTER-BENCHMARK.md) records two preregistered method tests: derivative guard failed sensitivity (76/400 strong radial); pooled quadratic passed targeted toy gates (400/400) but rejected nonquadratic R2 and accepted exactly identical shared-formation nuisance 400/400. Uncorrected lookback generated an apparent observer-centered profile in the first method. No new physical geometry or empirical evidence; B4-F3 must use independently calibrated geometry-sensitive observables and model-specific light cones.
