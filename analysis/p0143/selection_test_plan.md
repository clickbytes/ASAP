# Artificial-redshifting test of line-detection selection (exploratory, post hoc)
Written 2026-12-28T13:06:19Z, BEFORE running the simulation.

Prior knowledge (so not a blind prediction): observed standardized contrasts -0.0490 (O3N2), -0.0161 (N2); near shell
trimmed to the far selection share by top [OIII] S/N gave -0.041 / -0.023; bptclass==1 share within the 13 classes falls
from 0.67 to 0.23.

## Method
- Parent: near-shell (0.02<z<0.06) galaxies of the analysis sample (bptclass 1, all cuts) in the 13 classes. Their
  measured fluxes are taken as truth.
- Each parent gets a random donor from ALL far-shell quality galaxies (any bptclass) of the same class: donor z and
  the donor's four line errors jointly.
- Flux scale s, bracket:
  S1 inverse-square (DL_near/DL_far)^2, fibre gains nothing (strongest dimming);
  S2 S1 x exponential-disc curve-of-growth gain F(1.5"/r50_far)/F(1.5"/r50_near), no PSF, r50 angular ~ 1/DA (central);
  S3 constant surface brightness, S1 x (DA_far/DA_near)^2 = ((1+zn)/(1+zf))^4 (weakest);
  S4 stress: extra common dimming per class tuned so simulated survival equals the observed far/near ratio of
     bptclass==1 share (all quality galaxies, shell 4 over shell 1).
  Constant covering fraction is the same as S1 (same part of the galaxy, flux ~ DL^-2); S3 is the other extreme.
- Noise: add Gaussian noise sqrt(max(err_donor^2-(s*err_near)^2,0)) independently per line; simulated error = donor error.
- Selection: emulate bptclass==1 as S/N>t_line on all four lines + below the Kauffmann (2003) curve, on the noisy
  fluxes; also O3N2 domain (-1.1,1.7). t_line read from the minimum flux/err among real bptclass==1 rows (only
  columns available; report how well the rule reproduces bptclass).
- Effect: per class mean Y(simulated survivors, noisy fluxes) - mean Y(parent passing the same emulator unredshifted);
  standardized with the original 13 weights. Also the effect using noiseless Y of survivors (pure selection).
  50 random realisations; report mean and spread. O3N2 and N2.
- Not modelled: evolution of line luminosity with z, PSF, AGN mixing into larger apertures, metallicity gradients
  (an aperture effect on Y, not selection), galaxies too weak to be selected even nearby.

## Prediction
O3N2 selection shift (far minus near sense): S1 -0.015 (range -0.008 to -0.025), S2 -0.007, S3 about 0, S4 -0.02.
So selection explains roughly 15% (central), at most about 50%, of -0.049. N2 shift smaller in absolute value,
between 0 and -0.008.
