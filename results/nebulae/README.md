# Nebular spectra, imaging and observing decisions

The [research report](../../iterations/I-0010.md) gives the conclusions, controls and experimental chronology. The [workbook](nebular-research.xlsx) recomputes the oxygen proxy from the four flux sums and weighted mean O3N2 for 317 survey-host entries. Its selection sheets recompute the P-0009, P-0010 and P-0011 headline contrasts from per-galaxy errors. The science reference is the complete, selected, mapped population of each host. Each statistical unit for inference is a galaxy.

## Source data and credit

| Input | Unit, release and selection | Access and provenance |
|---|---|---|
| [PHANGS–MUSE snapshot](phangs-dr11.fits.gz) | 31,399 rows, 75 columns. Nebular aperture flux in 10⁻²⁰ erg s⁻¹ cm⁻². Catalogue geometry, flags, raw/corrected fluxes and uncertainties retained. | ESO TAP FITS query over the full DR1.1 table, with complete original FITS headers under the gzip wrapper. SHA-256 of decompressed bytes is `07362c128769bba950cff584e6ddd546008d87a455b4bcc145d773f455e355c9`. A fresh query can receive a new extension identifier. Compare the rows by SOURCE_ID. [Catalogue](https://www.eso.org/qi/catalog/show/436) · [Release and CC BY 4.0 terms](https://www.eso.org/rm/api/v1/public/releaseDescriptions/235) |
| MaNGA DR17 DRPall and DAP MAPS | HYB10-MILESHC-MASTARSSP, redux v3_1_1, DAP v3.1.0. Line-flux values in 10⁻¹⁷ erg s⁻¹ cm⁻² per spaxel. Measurement units within a galaxy are spatially correlated. | Each manifest records selection counts, plate-IFU, galaxy ID, coordinates, z, URLs, bytes, SHA-256 and source failures. [First 80](transfer-sources.json) · [Next 160](holdout/transfer-sources.json) · [SDSS data use](https://www.sdss4.org/collaboration/) · [DAP product model](https://sdss-mangadap.readthedocs.io/en/latest/datamodel.html) |
| eCALIFA | Published membership IDs from the combined table, uncorrected individual tables joined by region ID. Hα-weighted spaxel means within regions. The label “raw” here refers to the published pre-diffuse-correction extraction. | The website describes a larger survey than the 725 hosts in this specific downloaded combined table. All 349 candidate host files were retrieved. Local native cache and original checksums, with derived per-galaxy sufficient statistics in Git. [File manifest](califa-sources.json) · [Espinosa-Ponce et al.](https://arxiv.org/abs/2003.07865) · [Author archive](https://ifs.astroscu.unam.mx/CALIFA/HII_regions/) |
| Legacy Surveys DR9 optical pre-imaging | 256 × 256 native r-band FITS samples, 0.262″/pixel. Reprojected to MaNGA world coordinates, bilinear interpolation, clip negative values to zero. Field priority uses variation in summed image intensity. | Native cutouts in local cache, derived field summaries in Git. Manifest includes exact request URLs and checksums. [Development images](legacy-sources.json) · [P-0010 images](holdout/legacy-sources.json) · [Cutout API](https://www.legacysurvey.org/svtips/) · [DR9 description](https://www.legacysurvey.org/dr9/description/) |

Based on data obtained from the ESO Science Archive Facility with DOI [10.18727/archive/47](https://doi.org/10.18727/archive/47), and on data products produced by the PHANGS consortium. Catalogue and survey credit goes to Santoro et al. (2022), Groves et al. (2023, 2025) and Emsellem et al. (2022). The native PHANGS table has been gzip-compressed for storage. Derived arrays, figures and workbook document the transformations applied in ASAP. [ESO acknowledgments and references](https://www.eso.org/rm/api/v1/public/releaseDescriptions/235) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

The spectroscopy uses Sloan Digital Sky Survey IV MaNGA and the extended CALIFA catalogue distributed by C. Espinosa-Ponce and collaborators. The broadband data were produced by the DESI Legacy Imaging Surveys, including DECaLS and BASS optical imaging in r. Use the survey acknowledgments in publications. [SDSS-IV credit](https://www.sdss4.org/collaboration/) · [eCALIFA credit](https://ifs.astroscu.unam.mx/CALIFA/HII_regions/) · [Legacy Surveys credit](https://www.legacysurvey.org/acknowledgment/)

## Three observing orders for NGC 628

Start with the same 18 occupied PHANGS fields used in the map of NGC 628. They fall into three radial groups of six fields. Shuffle each group independently, then alternate among the groups until every field appears once. After nine visits, every group is half sampled. The factor of two that expands each sampled flux sum to the full group size cancels in the ratios and the weighted mean.

| Random seed | First nine field IDs, in visit order | Estimated mixing, dex | Estimate minus full map, dex |
|---:|---|---:|---:|
| 1 | 6, 11, 0, 13, 17, 9, 5, 16, 10 | −0.018640 | −0.001540 |
| 2 | 5, 8, 9, 14, 16, 15, 13, 2, 4 | −0.015740 | +0.001360 |
| 3 | 6, 16, 15, 13, 1, 9, 14, 11, 10 | −0.017331 | −0.000231 |

All three permutations give −0.017100 dex after 18 visits. The differences at half coverage arise because each selection includes different regions. The seeds are consecutive and the galaxy is the existing map example. This retrospective exercise illustrates sampling error. The registered comparison of observing strategies uses 100 orders per galaxy and the protocols' own random streams. [Field inputs](fields-60.json) · [Full-map reference](mixing.json) · [Registered design](../../protocols/P-0006.md)

Run this Python example from the repository root. Field IDs are zero-based. The fifth statistic in the field file is the sum of Hα times the calibrated abundance offset from the intercept, −0.214 × Hα × O3N2.

```python
import json
import math
from pathlib import Path
from random import Random

root = Path("results/nebulae")
galaxy = json.loads((root / "fields-60.json").read_bytes())["NGC0628"]
strata = galaxy["radial_stratum"]
stats = galaxy["sufficient_statistics"]
groups = [[i for i, group in enumerate(strata) if group == k] for k in range(3)]
assert [len(group) for group in groups] == [6, 6, 6]

def mixing(fields):
    hb, o3, ha, n2, centered_y_sum = map(sum, zip(*(stats[i] for i in fields)))
    return -0.214 * math.log10((o3 / hb) / (n2 / ha)) - centered_y_sum / ha

reference = mixing(range(len(stats)))
for seed in (1, 2, 3):
    rng = Random(seed)
    draws = [rng.sample(group, len(group)) for group in groups]
    order = [i for triplet in zip(*draws) for i in triplet]
    assert sorted(order) == list(range(18))
    estimate = mixing(order[:9])
    print(seed, order[:9], f"{estimate:.6f}", f"{estimate - reference:+.6f}")
```

## How to reproduce

From the repository root, install the pinned Python dependencies, check the frozen inputs and replay the numeric results in a temporary directory. The run used Python 3.14.7, NumPy 2.5.4, SciPy 1.18.1, Astropy 8.0.3 and Matplotlib 3.11.2. The offline replay reads the packaged fields and arrays. The native replay also rebuilds the eCALIFA endpoint, MaNGA spaxel arrays and Legacy WCS matches from FITS inputs. It compares JSON values and each array, including masks, invalid estimates, field orders and probabilities. Both modes leave the reference outputs in place.

```sh
python -m pip install -r asap-b0-pilot/requirements.txt
python analysis/nebulae/verify.py
python analysis/nebulae/reproduce.py
```

For a fresh native cache, run the following in sequence. Source builders check existing manifests. They cache files in `data-local/nebulae/` and reuse verified local copies. A separate clone is convenient when refetching from an evolving archive. The signed historical results refer to the manifests committed here.

```sh
python analysis/nebulae/transfer_sources.py
python analysis/nebulae/transfer_sources.py --holdout
python analysis/nebulae/transfer_sources.py --feedback
python analysis/nebulae/califa_sources.py
python analysis/nebulae/legacy_imaging.py --source-dir results/nebulae --fetch-only
python analysis/nebulae/legacy_imaging.py --source-dir results/nebulae/holdout --fetch-only
python analysis/nebulae/legacy_imaging.py --source-dir results/nebulae/feedback --fetch-only
python analysis/nebulae/reproduce.py --native-cache data-local/nebulae
python analysis/nebulae/verify.py --native-cache data-local/nebulae
```

For a new ESO copy, request `SELECT * FROM PHANGS_DR1_NebCat` at `https://archive.eso.org/tap_cat/sync` with `REQUEST=doQuery`, `LANG=ADQL`, `FORMAT=fits` and `MAXREC=50000`. The table and FITS units are documented by ESO. A new copy with different service headers requires an explicit row-level comparison to the sealed input. [ESO programmatic access](https://www.eso.org/rm/api/v1/public/releaseDescriptions/235)

## Which file answers which question?

| Files | How to read them |
|---|---|
| [mixing.json](mixing.json), [MaNGA](manga-transfer.json), [eCALIFA](califa-transfer.json) | Per-host sample count, four summed fluxes in Hβ, [O III], Hα, [N II] order, Hα-weighted mean q, pooled and resolved Y and difference D in dex. Each survey retains its native flux scale in JSON. Cut flows and sensitivity definitions are explicit. |
| [fields-60.json](fields-60.json), [fields-30.json](fields-30.json), [acquisition.json](acquisition.json) | PHANGS cell coordinates, radial stratum, parent and passing counts, four flux totals and a fifth statistic Σ(−0.214 Hα q). A cell with zero passing regions contributes zero sums. Compare host MAE, signed error or probability of returning a finite estimate by budget. |
| [diagnostics.json](diagnostics.json), [apertures.json](apertures.json) | Exact log-ratio decomposition, first-order flux uncertainties conditional on independent line errors, sulfur and Balmer diagnostics, Hα-fraction shift and aperture-by-aperture contrasts. The full physical uncertainty includes calibration and covariance. |
| [Development estimator transfer](imaging.json), [P-0009 host replay](holdout/holdout.json) | Raw and adjusted estimates and selection rules use different assumptions. A positive “reference minus compared” MAE favors the compared method. Hα guidance for these two experiments comes from existing spectroscopy. |
| [r-band fields](holdout/legacy-fields.json), [r-band host results](holdout/legacy.json), [interval calibration](calibration/legacy.json), [robustness](robustness.json) | Continuum footprint counts, imaging coverage, radial strata, r-light and shuffled-light sums, spectral reference statistics, signed errors, conditional losses and validation gates. The 42 interval-calibration galaxies have disjoint IDs from the 102 P-0010 galaxies. |
| `manga-spaxels.npz`, `manga-radius.npz`, `manga-quality.json` in each MaNGA block | Per plate-IFU, the fitted fluxes, inverse variances and bit masks for four main lines and both [S II] lines; Hα equivalent width and mask; R/Re; DAP quality. The [extraction code](../../analysis/nebulae/transfer.py) names each FITS extension and channel. |
| `traces-30.npz`, `traces-60.npz`, `imaging-*.npz`, and the block-specific `*traces.npz` | Numeric NumPy archives, readable with `np.load(..., allow_pickle=False)`. Keys encode the galaxy, method and quantity. Saved orders index fields starting at zero. Error = estimated D minus full mapped D, in dex. Each row is a replay episode; these rows share a galaxy. Probabilities are conditional on preceding visits. |
| [P-0011 model](feedback-fit.json), [MaNGA manifest](feedback/transfer-sources.json), [r-image manifest](feedback/legacy-sources.json), [fresh-host results](feedback/feedback.json) | Risks for four feedback weights on 144 development galaxies. The new 80 assigned galaxies yielded 49 evaluation hosts. Spectral arrays, fields, held-out decisions, probabilities and signed errors are in the feedback directory. |
| [Workbook](nebular-research.xlsx), [mixing figure](mixing.png), [budget curves](field-selection.png), [NGC 628 map](ngc628.png) | The workbook's five sheets contain host values, formula summaries and frozen bootstrap limits. Figures use the saved results. Run `python analysis/nebulae/figures.py` to regenerate the PNGs. The [workbook builder](../../analysis/nebulae/workbook.mjs) accepts the data directory, output XLSX and preview directory in a Node environment providing `@oai/artifact-tool`. |

The [protocols](../../protocols/P-0006.md) explain the frozen choices and when previous results became known. The [code directory](../../analysis/nebulae) contains the calculations. The [source register](../../sources/README.md) lists the evidence level and limitations of each resource.

One upstream PHANGS metadata ambiguity is retained in the FITS headers. The comment for `DEPROJ_R_REFF` says effective-radius units, while the TAP table sets its unit card to arcsec. The PHANGS scheduler uses only within-host ranks of this column. The 30″ and 60″ field sizes use sky coordinates directly. MaNGA aperture comparisons use the pipeline's independent R/Re plane.
