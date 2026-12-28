# Selection-robust primary estimand (written 2026-12-28T13:07:19Z, before computing it or any candidate on the new parent sample)

## Not blind
Already seen on the BPT=1 sample: O3N2 -0.049; N2 -0.016; four-line luminosity floor at z=0.14 -0.014 (N2 -0.024);
H-alpha-only floor -0.050. Nothing has been computed on the N2-only parent sample.

## Primary: Eb
- Parent: astroML SDSS DR8 rows, same dedup, 0.02<z<0.22, ugriz photometry, r-profile, D4000 and mass quality cuts
  as the replay. No bptclass and no [OIII]/H-beta requirement.
- Entry: H-alpha flux S/N>=3 (catalogue errors).
- Star-forming: log([NII]6584/H-alpha) < -0.4 (Stasinska et al. 2006 N2-only limit, from memory).
- Indicator: Y = 8.743 + 0.462 N2 (Marino 2013), N2 clipped at -1.6.
- [NII] S/N<3: censored. Upper limit N2u = log10((max(F,0)+3 sigma)/F_Ha). Y in [Y(-1.6), Y(min(N2u,-0.4))].
  Objects with N2u>=-0.4 have uncertain class; kept in the bounds (dropping them is a listed sensitivity).
- Classes: mass 0.25 dex x D4000 0.10, >=30 in each of four shells, pooled weights; far minus near.
- For GAMA: freeze the SDSS class list and weights; renormalise over classes with >=30 in GAMA near and far.

## Why, on bias grounds only
1. [OIII] is the line whose detection limit moves the sample and it enters both the classification and O3N2.
   Eb needs neither [OIII] nor H-beta, so those limits cannot select the sample.
2. H-alpha and [NII] are strong; [NII] non-detections are bounded instead of dropped.
3. A common luminosity floor (candidate a) truncates on a quantity inside the indicator, and fibre luminosity
   depends on aperture, so the floor is harsher on near galaxies: it swaps one selection asymmetry for another.
4. N2 is less sensitive to ionisation conditions than O3N2 (which rests on [OIII]/H-beta).
Remaining biases: aperture (not removable), H-alpha detection limit, N/O and ionisation dependence of N2,
truncation at the -0.4 cut (cuts on Y itself in both shells; expected to attenuate), residual AGN, continuum
subtraction errors, MPA-JHU line errors used without the recommended rescaling.

## Decision rule
The sign reversal is "supported" only if the upper identification bound of the contrast plus its 95% jackknife
half-width is below 0, with >=5 classes. Otherwise "not supported".

## Candidates, all to be reported
E0 (O3N2 BPT=1, known); Ea14, Ea22 (O3N2 BPT=1 with four-line common floor at z=0.14 / 0.22);
Eb (primary); Eb_det ([NII] detections only); Eb_noamb; Eb_cut02 (cut -0.2); Eb_HaSN5;
Eb_Ha14, Eb_Ha22 (Eb with a common H-alpha floor at z=0.14 / 0.22; floor flux = 3 x median H-alpha error).
Also reported: the catalogue (unmatched) contrast and galaxies per shell for each.

## Results (appended 2026-12-28T13:08:12Z; text above unchanged)

**Sign reversal under the primary Eb: NOT SUPPORTED** (decision rule not met: identification bounds span zero).
Eb bounds [-0.144, +0.125] dex, with jackknife [-0.147, +0.128]; the width comes mostly from [NII] non-detections
whose star-forming class is unknown (N2u >= -0.4). "at_limit" puts censored objects at their upper value.
Secondary candidates lean negative at about -0.01 dex but do not replace the primary.
bound_lo/hi = identification bounds; lo_ci/hi_ci = outer 95% jackknife ends; half = half-width at at_limit.
shells 1-4: entry = galaxies passing selection, matched = in retained classes, censored = [NII] S/N<3 (entry).

```
E0 parent size 143414 (replay: 143414)
       c  classes  n_near  n_far  catalogue  bound_lo  bound_hi   lo_ci   hi_ci  at_limit    half
      E0       13    4166   6721    +0.0871   -0.0490   -0.0490 -0.0513 -0.0466   -0.0490 +0.0023
    Ea14        5     453   2558    +0.0982   -0.0144   -0.0144 -0.0197 -0.0090   -0.0144 +0.0054
    Ea22        1      30     78    +0.0990   +0.0097   +0.0097 -0.0079 +0.0273   +0.0097 +0.0176
      Eb       27    5927  20294    +0.0603   -0.1439   +0.1253 -0.1468 +0.1282   -0.0087 +0.0010
  Eb_det       16    4073  13557    +0.0649   -0.0093   -0.0093 -0.0103 -0.0083   -0.0093 +0.0010
Eb_noamb       17    4113  13707    +0.0620   -0.0144   -0.0078 -0.0159 -0.0064   -0.0096 +0.0012
Eb_cut02       32   12354  46224    +0.0712   -0.1117   +0.0519 -0.1145 +0.0560   -0.0160 +0.0011
Eb_HaSN5       19    4232  14026    +0.0629   -0.0246   +0.0028 -0.0267 +0.0047   -0.0094 +0.0012
 Eb_Ha14       14    3750  12043    +0.0542   -0.0147   -0.0101 -0.0164 -0.0089   -0.0101 +0.0012
 Eb_Ha22       12    2411  11068    +0.0383   -0.0127   -0.0107 -0.0143 -0.0094   -0.0107 +0.0013
entry
shell         1       2      3      4
c                                    
E0        55005   55124  24216   9069
Ea14       4890   22842  21513   9067
Ea22        521    5147   7101   6951
Eb        68959   81017  48776  30041
Eb_det    59742   66849  37479  19787
Eb_noamb  60570   68099  39153  21301
Eb_cut02  87442  125657  89412  59491
Eb_HaSN5  62873   69651  39352  21453
Eb_Ha14   31953   65296  43177  28842
Eb_Ha22   12439   47698  35928  23648
matched
shell         1      2      3      4
c                                   
E0         4166  19194  19350   6721
Ea14        453   7191  11356   2558
Ea22         30    652    917     78
Eb         5927  32009  40712  20294
Eb_det     4073  23873  30179  13557
Eb_noamb   4113  24134  30709  13707
Eb_cut02  12354  60759  78616  46224
Eb_HaSN5   4232  24668  31306  14026
Eb_Ha14    3750  23300  29393  12043
Eb_Ha22    2411  20263  27586  11068
censored
shell        1      2      3      4
c                                  
E0           0      0      0      0
Ea14         0      0      0      0
Ea22         0      0      0      0
Eb        9217  14168  11297  10254
Eb_det       0      0      0      0
Eb_noamb   828   1250   1674   1514
Eb_cut02  9217  14168  11297  10254
Eb_HaSN5  3162   2870   2275   2059
Eb_Ha14     21   1234   5762   9055
Eb_Ha22      1     21    462   4095
all quality-cut galaxies per shell [114042, 198522, 170793, 150540] ; of which H-alpha S/N<3 [9173, 25372, 36521, 54525]
```
Script: scripts/robust.py
