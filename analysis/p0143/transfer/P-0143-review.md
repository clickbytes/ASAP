# Red-team of draft P-0143 (A5, 28 Dec 2026). No DESI data read. Ran a6/deliver/power.py on SDSS only.

## Verdict
Do not freeze as written. Arithmetic/thresholds are coherent for two outcomes, but the test is close to predetermined
and cannot answer the SDSS-scale question.

## Worst problems (ranked)
1. **SESOI is undetectable and "supported" is unreachable for plausible truths.** power.py: at true -0.012, P(supported)=0;
   at true -0.03 (the smallest effect of interest) P(supported)<=0.01 and P(contradicted)=0, i.e. ~99% inconclusive.
   "Supported" needs observed < about -0.032, so under an SDSS-like -0.012 only aperture bias beyond -0.02 can produce it.
   Expected result is "contradicted" or "inconclusive", set by the allowance, not by N.
2. **The two rules test different things.** Supported establishes only true < 0 (obs+0.03<0), not a "large" decrease
   (title, question). Contradicted establishes true > -0.03.
3. **F0 is circular.** F0 uses far parents "in supported classes"; support needs >=30 *entering* galaxies; entry needs F0.
4. **G3 is not outcome-blind.** The star-forming cut computes log([NII]/Ha), which is the indicator itself.
5. **Precedence clash.** A run can be Supported and also Inconclusive (width > 0.01). The width rule is redundant (bounds
   are already used conservatively) and DESI censoring could trigger it arbitrarily.
6. **Allowance not anchored.** "0.024 dex across the near shell" is not the relevant lever: the contrast spans z~0.04
   to ~0.17; 0.60/unit z extrapolates to ~0.08. The slope also mixes selection, aperture and evolution. -0.03 is
   therefore neither a bound nor an estimate. +0.01 is defensible for N2 line selection alone (my redshifting test:
   -0.003 to +0.003), not for calibration/N/O, which nothing here measures.
7. **Parent weights** (before line selection) give large weight to high-mass, high-Dn4000 classes where the entering
   share is tiny and z-dependent (SDSS bptclass=1 share at (10.75,1.7): 0.49 near, 0.008 far). This amplifies selection.
8. **Overlap adds no new evidence.** For galaxies with both spectra, DESI contrast = SDSS contrast + (far-near of the
   DESI-SDSS difference), identically. If the near shell is mostly overlap, "confirmation" is SDSS plus aperture.
9. **Open forks** ("To pin", settled after G2 counts could be seen): DN4000 column, error rescaling for underestimated
   faint-line errors (moves F0, 3-sigma and censoring bounds), release. Fix all now.
10. **Leaks.** SDSS Y values are known for overlap galaxies, so DESI Y there is predictable; anyone running G3 sees [NII].

## Replacement text (if P-0143 is kept)
Title: "Is the DESI N2 contrast below the aperture-and-selection allowance? (large-effect screen)". Add to the lead:
"This screen has essentially no power for true changes between -0.04 and -0.012 dex."

Entry floor: "Before any line flux is read: parent classes = classes with >=30 parent galaxies in both near and far (G2).
F0 = 3 x median Ha flux error (inverse-variance column only, as released, no rescaling) of all far-shell parents in
parent classes with ivar>0. F0 is committed as a number before the flux columns are read."

G3: "A committed script applies entry and star-forming cuts and writes only class x shell counts. It writes no flux,
ratio, Y or per-galaxy flag; its output is committed before the contrast script runs. No person inspects line columns."

Decision: "Evaluate in this order: (1) failed gate: Inconclusive. (2) B_hi+hw+0.03<0: 'negative beyond the allowance'
(shows true<0, not true<=-0.03). (3) B_lo-hw-0.01>-0.03: 'no decrease as large as 0.03'. (4) Otherwise Inconclusive."
Delete the B_hi-B_lo>0.01 clause.

Weights: "w_k proportional to the harmonic mean of near and far parent counts; report parent-pooled as sensitivity."

## A design that IS informative at ~0.012 dex: measure the aperture term first
It measures aperture, not evolution. SDSS covering x = 1.5"/r50 changes from 0.40 (near) to 0.76 (far) at fixed
class weights (0.28 dex in log x).

**Step 1a, no instrument term (cleanest; uses MaNGA maps already committed, not DESI).** For star-forming MaNGA galaxies
in the classes, sum fluxes in circular apertures of radius x*r50 and compute N2 at x=0.40 and 0.76 (SDSS) and at 0.20
and 0.38 (DESI). A_SDSS = mean[Y(0.76)-Y(0.40)], A_DESI = mean[Y(0.38)-Y(0.20)], same galaxies and class
weights. Committed data hold up to 320 assigned targets (results/nebulae); their classes need a positional match to
the SDSS table (not checked). Limits: PSF differs from far-galaxy fibres (convolve or restrict to large x*r50), near-shell galaxies stand in
for far ones, R/Re units must be matched to r50 (check definitions). If per-galaxy scatter is 0.03 dex and N=200
(assumed), SE ~0.002 dex.

**Step 1b, paired SDSS-DESI, same TARGET (1" match, |dz|<0.001).** d = Y_SDSS(3") - Y_DESI(1.5"), per shell and class.
DESI-SDSS spans a factor 2 in diameter (0.30 dex), and in the far shell it covers x 0.38-0.76, the interval the SDSS
contrast needs. Caveat that decides the design: a constant pipeline offset c and a gradient g cannot be separated from
means (d = c + g*log 2). Therefore fit BOTH spectra with one code (tool support for SDSS spectra not checked), or take
c = d - g_MaNGA*log(rho) and test that c does not vary with z. Seeing makes the effective ratio rho < 2: measure it from
the two fibre fluxes, not assume 2. Projection (A4, untested): ~23,000 near and ~4,000 far pairs; with pair scatter
0.05 dex (assumed) SE of the aperture term is ~0.001 dex.
Output: A_hat with interval, and SDSS corrected = Delta_SDSS(N2 floor) - A_hat. Rule: aperture explains at least half
if |A_hat|-hw >= 0.006 with the SDSS sign; less than a quarter if |A_hat|+hw < 0.003; otherwise partial. Freeze before
reading any DESI line value; this consumes the overlap for blindness.

**Step 2 (optional, later commit).** Near-far DESI on galaxies not used in step 1, corrected by A_DESI, allowance
= 2*SE(A) + 0.004 (selection; model-dependent), supported if B_hi+hw-A+allow<0, "no decrease of 0.012" if
B_lo-hw-A-allow>-0.012. With SE(A)=hw=0.002 this only marginally separates -0.012 from 0 (supported needs corrected < -0.010,
rejection needs > -0.002); SE(A)~0.001 from step 1b makes it usable. It needs a disjoint near sample (unverified;
SV3 overlap suggests it may not exist). Even then it shows a proxy change in a selected sample, not evolution
(N/O, ionisation remain).
