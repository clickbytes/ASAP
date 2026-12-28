# DESI DR1 main-bright: covariate-only gate, measured (2026-12-28)

**GATE PASSED.** Rule (predeclaration.md, written 13:23:49 UTC, run started 13:24:14): keep every class floor(4*LOGMSTAR) x floor(10*DN4000) with >=30 galaxies in both near (0.02<z<0.06) and far (0.14<=z<0.22); pass if >=8. No outcome column was read. Selection is as predeclared; there is no star-forming cut.

## Classes with >=30 in both shells (galaxies near / far in those classes)
| Set | hp01 | hp02 | pooled |
|---|---|---|---|
| all | 70 (12,278 / 124,410) | 76 (18,120 / 176,844) | 86 (35,522 / 312,617) |
| development matches removed (1") | 69 (9,266 / 121,955) | 72 (12,374 / 170,200) | 86 (26,252 / 311,132) |
| outside development footprint | 42 (2,462 / 24,823) | 16 (845 / 5,044) | 53 (4,643 / 42,380) |

Margin, pooled: classes with >=100 in both: 62 (all), 58 (matches removed), 11 (outside footprint).

## Per file
| | hp01 | hp02 |
|---|---|---|
| rows | 1,017,041 | 1,358,627 |
| BGS_BRIGHT good galaxies | 708,494 | 933,849 |
| near: good / with usable covariates | 30,969 / 23,018 | 44,383 / 34,143 |
| far: good / with usable covariates | 207,996 / 139,906 | 268,065 / 190,988 |
| matched to development sample, near / far | 3,572 / 620 | 6,612 / 1,056 |
| 1 deg2 cells outside development footprint | 650 of 2,448 (27%) | 364 of 2,523 (14%) |
| usable near / far galaxies outside it | 6,400 / 38,829 | 3,790 / 18,085 |
| download | 0.86 GB, 77 s | 1.14 GB, 101 s |

Total 2.00 GB, 3 min 0 s (13:24:14 to 13:27:14 UTC). No TARGETID is duplicated across the two files; the z partition sums to the total in both.

## What this does and does not show
- Two of 12 main-bright files already pass. Counts in the full survey can only be equal or larger under the same class rule.
- It supersedes the SV3 projection in [the SV3 note](sv3-feasibility.md), including the warning that removing SDSS objects might empty the near classes: removing development-sample matches leaves 86 pooled classes. That warning remains open for removal of **all** SDSS-spectroscopy objects, which was not tested: the development sample is only the line-S/N-selected star-forming subset.
- "Unmatched" means not in the development sample, not "never observed by SDSS". "Outside footprint" means a 1 deg2 cell with no development galaxy.
- Counts include quiescent and AGN galaxies. Cells usable for O/H will be fewer after a star-forming and line-S/N cut, which cannot be applied without reading line columns. High-D4000 classes will shrink most.
- About a quarter to a third of good-redshift shell galaxies fail the covariate quality cuts (D4000 range or error, or mass; not broken down).
- DESI classes are not the SDSS classes (see [the SV3 note](sv3-feasibility.md): only 22-24% of matched galaxies keep their class), so this is a new estimand, not a transfer of the SDSS weights.
- Fibre aperture (1.5") remains the main confound.

## Reproduce
python -I analysis/p0143/desi/count.py counts.json results/sdss-sky/sdss-replay.zip URL_hp01 URL_hp02
URLs are in counts.json, with every Range request and its timestamp. Base: https://data.desi.lbl.gov/public/dr1/vac/dr1/fastspecfit/iron/v4.0/catalogs/
Needs numpy and scipy. Data: DESI DR1, CC BY 4.0; cite the DR1 paper and include the DESI and FastSpecFit acknowledgments.

SHA-256: predeclaration.md 514ade6228bb0175d3d19d2c525081bd4fac17576b7bc7ece9440a7f18c8f486; count.py abe2a2c4d4ab493180f626a2751815bb733f2813088d84f22940b2f528481ca0; counts.json 94e87e474be2cf3b08d6cfcd396186e26dc8451e6c4fd24c9b638a174428f2df
