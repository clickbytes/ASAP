# Aperture prior: large (r=4.5 kpc) minus small (r=1.2 kpc) (2026-12-28)

Sign: value in the large aperture minus value in the small one. Calibrations (Marino 2013): O/H = 8.743 + 0.462 N2; O/H = 8.533 - 0.214 O3N2. These radii are the SDSS 3" fibre at z=0.18 and z=0.04, so this is the expected far-minus-near shift from aperture alone for the same galaxies.

## Prior to compare with the MaNGA measurement
| | N2 index | O/H from N2 | O3N2 index | O/H from O3N2 |
|---|---|---|---|---|
| logM <= 10.3 | -0.03 | -0.014 | +0.12 | -0.025 |
| logM > 10.3 | -0.06 | -0.027 | 0.00 | 0.000 |

Expect roughly **0 to -0.03 dex** in O/H for a median spiral, with very large galaxy-to-galaxy scatter. These are differences of published median curves, not medians of per-galaxy differences, and have no propagated uncertainty.

## 1. CALIFA growth curves: Iglesias-Paramo et al. 2016, ApJ 826, 71
https://arxiv.org/abs/1605.03490 . Reading level: section (text of 3.1.3-4.1 and conclusions; Tables 15, 19, 25; figures not read).
- x(N2) and x(O3N2) are the index inside radius r minus the index at the largest aperture (zero at 1.5 Reff). 165 spirals to 2.5 R50, 133 to 1.5 Reff; AGN excluded.
- Median CALIFA spiral Reff = 6.68 kpc, so r=1.2 and 4.5 kpc are 0.18 and 0.67 Reff (my linear interpolation between rows).

| Median curve | at 0.18 Reff | at 0.67 Reff | large - small |
|---|---|---|---|
| N2, logM<=10.3 (Table 15) | 0.061 | 0.031 | -0.030 |
| N2, logM>10.3 | 0.077 | 0.019 | -0.058 |
| O3N2, logM<=10.3 (Table 19) | -0.216 | -0.099 | +0.117 |
| O3N2, logM>10.3 | -0.059 | -0.062 | -0.003 |

Sensitivity if Reff = 4.5 kpc (0.27 and 1.0 Reff), O/H large - small: N2 -0.017 / -0.023; O3N2 -0.030 / -0.003 (low / high mass).

Also, Table 25 (SDSS galaxies, CALIFA corrections drawn at random; fibre minus integrated O/H). I subtract the 0.02<z<0.05 value from the 0.15<z<0.20 value. This equals large-minus-small only approximately, because the two bins hold different galaxies.
| log M | N2 | O3N2 |
|---|---|---|
| 9.1-9.7 | -0.016 | -0.021 |
| 9.7-10.3 | -0.014 | -0.020 |
| 10.3-10.9 | -0.019 | -0.002 |
| 10.9-11.5 | -0.017 | -0.001 |

The paper states the maximum average fibre-versus-integrated effect is about 0.047 dex (11%).

## 2. MaNGA gradients: Belfiore et al. 2017, MNRAS
https://arxiv.org/abs/1703.03813 . Reading level: abstract. O/H gradient about flat at logM=9.0 and as steep as -0.14 dex per Re at logM=10.5 (R23; stated to be equivalent with O3N2).
My toy conversion, not from the paper: exponential disc, Re=4.5 kpc, linear gradient, light-weighted mean radius 0.17 Re (r<1.2 kpc) and 0.57 Re (r<4.5 kpc): **-0.06 dex** at logM=10.5, about 0 at logM=9. It ignores central flattening (which the paper reports at higher mass), line-flux weighting, diffuse gas and seeing, so treat it as the steep end.

## 3. Kewley, Jansen & Geller 2005
https://arxiv.org/abs/astro-ph/0501229 . Reading level: abstract. Nuclear minus global metallicity is about +0.14 dex for late-type spirals (largest systematic case) when the aperture holds <20% of B26 light. Different calibration and aperture definition: **not convertible** to these radii. Use only as an outer bound on the size.

## Not covered
- Iglesias-Paramo 2013 (Halpha growth curves): not read.
- No SAMI or MaNGA aperture-correction measurement of N2/O3N2 was extracted. Tables 21-24 of the 2016 paper include SAMI apertures, but the arXiv copy lists only the first rows.

## Cautions for the comparison
MaNGA should be measured the same way (flux summed in the aperture, then the ratio; median over galaxies), with the same star-forming selection. PSF of about 2.5" blurs the 1.2 kpc aperture for galaxies beyond z about 0.03 (general knowledge, not from these sources).
