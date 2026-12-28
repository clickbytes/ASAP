# Licences and usage terms of third-party inputs (read 2026-12-28)

Read by one agent from the pages listed, not re-verified by a second reader, and not legal advice. [Input guide](DATA-INPUTS.md) · [Manifest](../research/inputs-manifest.json)

"Allowed" means the page read grants redistribution. "Unclear" means no grant was found on the pages read; it is not a finding that redistribution is forbidden. Quotes are copied from the fetched page text.

| Source (manifest use) | Redistribution | Attribution | URL read | Quote |
|---|---|---|---|---|
| SDSS DR7, DR8, DR17 (MaNGA, APOGEE, quasar catalogue) | Allowed: public domain | Citation and acknowledgement requested | https://www.sdss4.org/collaboration/image-use-policy/ | "All SDSS data released in our public data releases is considered in the public domain." |
| astroML-data repository (copy of DR8 extract) | Unclear for the repository itself; data are SDSS | As SDSS | https://api.github.com/repos/astroML/astroML-data | "\"license\":null" |
| DESI DR1 | Allowed: CC BY 4.0 | Required | https://data.desi.lbl.gov/doc/acknowledgments/ | "Users are free to share, copy, redistribute, adapt, transform, and build upon the DESI data available through this website for any purpose" |
| Gaia (query batches) | Allowed for non-commercial use: CC BY-NC 3.0 IGO | Required | https://www.cosmos.esa.int/web/gaia-users/license | "Gaia data are distributed under the CC BY-NC 3.0 IGO license." |
| CALIFA DR3 | Allowed with conditions | Required, with webpage reference | https://califa.caha.es/CALIFA_3rd_DATA_RELEASE.html | "Any distribution of CALIFA data to third parties should include a reference to this webpage and the above publishing requirements." |
| eCALIFA HII-region catalogue (analysis/nebulae) | Unclear: no statement on the catalogue page | Not found | https://ifs.astroscu.unam.mx/CALIFA/HII_regions/ | "We distribute here the full catalog of HII regions" |
| PHANGS-ALMA | Unclear: acknowledgement terms only | Required | https://almascience.eso.org/alma-data/lp/PHANGS/ | "To acknowledge the use of PHANGS data, please cite both canonical references" |
| ESO archive (applies only to ESO-hosted products such as PHANGS-MUSE) | Allowed: CC BY 4.0 | Required | https://archive.eso.org/cms/eso-data-access-policy.html | "ESO data files (both raw and processed data) may be distributed by third parties" |
| GAMA DR4 | Unclear | Required in publications | https://www.gama-survey.org/dr4/ | "If you are using GAMA DR4 data in a publication then please cite" |
| VizieR/CDS catalogues (xGASS, xCOLD GASS, ALLSMOG, APOKASC-3, PAST, Hunt, OCCASO, Gaia-ESO, PHANGS tables) | Unclear per catalogue: check each catalogue's own licence | Required (cite data and CDS service) | https://cds.unistra.fr/legals/ | "All Users must comply with the User licence specific to each Dataset." |
| ACT DR5 cluster catalogue (LAMBDA) | Not found | Not found | https://lambda.gsfc.nasa.gov/product/act/actpol_dr5_szcluster_catalog_info.html | (no licence statement on page) |
| JADES DR4, jades-dr4-goods-s.fits | Allowed: CC BY 4.0 (FITS header) | Required | local FITS header; https://creativecommons.org/licenses/by/4.0/ named in it (not fetched) | "LICENSE = 'CC BY 4.0'" |
| JADES DR4, jades-dr4-combined.fits | Unclear: **no licence string in the local file** | Acknowledgement requested | https://jades-survey.github.io/scientists/data.html (page is mainly DR5) | "Users of JADES DR4 spectroscopy should cite the JADES DR4 papers" |
| CAMELS (SIMBA, IllustrisTNG, Astrid) | Unclear | Citation requested | https://camels.readthedocs.io/en/latest/citation.html | "Please consider citing the relevant papers if you use CAMELS data." |
| CEERS NIRSpec metadata | Not found | Not found | https://ceers.github.io/releases.html | (no licence statement on page) |
| GALAH DR4 | Not found | "Cite us" link only | https://www.galah-survey.org/dr4/overview/ | "Cite us" |
| NASA Exoplanet Archive (Kepler DR25) | Not found | Required (acknowledgment text) | https://exoplanetarchive.ipac.caltech.edu/docs/acknowledge.html | "Please include the following standard acknowledgment in any published material" |
| AME2020+/NUBASE (IAEA, mass_1.mas26, nubase_1.mas26) | Not found: site refused the request (403) | Not found | https://www-nds.iaea.org/amdc/ | none read |
| arXiv PDFs and tables taken from them (1812.06926, 1302.6530) | Unclear/no reuse grant: arXiv non-exclusive licence only | Cite paper | https://arxiv.org/licenses/nonexclusive-distrib/1.0/license.html | "I grant arXiv.org a perpetual, non-exclusive license to distribute this article." |
| sMILES SSP archive | Allowed for non-commercial use: CC BY-NC 4.0 (the README PDF is CC BY-ND) | Required | https://data.lancashire.ac.uk/id/eprint/388/ | "License:Creative Commons: Attribution-Noncommercial 4.0" |
| aMIST grid (Zenodo 22937956) | Allowed: CC BY 4.0 | Required | https://zenodo.org/api/records/22937956 | "\"license\": {\"id\": \"cc-by-4.0\"}" |
| NebulaBayes 0.9.9 wheel | Allowed: MIT | Keep licence notice | https://pypi.org/pypi/NebulaBayes/json | "\"license\":\"MIT" |
| numpy, h5py (python-deps) | Allowed: BSD-style | Keep copyright notice | https://raw.githubusercontent.com/numpy/numpy/main/LICENSE.txt ; https://raw.githubusercontent.com/h5py/h5py/master/LICENSE | "Redistribution and use in source and binary forms, with or without modification, are permitted" |
| Legacy Surveys cutouts (analysis/nebulae) | Unclear: depends on layer | Required (acknowledgment) | https://www.legacysurvey.org/acknowledgment/ | "the user is responsible for ensuring that they are in compliance with any licensing terms for the relevant layer." |
| Pantheon+ | Not found (README; GitHub licence endpoint 404) | Not found | https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/README.md | (no licence statement) |
| DES-SN5YR | Not found (same checks) | Not found | https://raw.githubusercontent.com/des-science/DES-SN5YR/main/README.md | (no licence statement) |
| CobayaSampler bao_data | Not found (same checks) | Not found | https://raw.githubusercontent.com/CobayaSampler/bao_data/master/README.md | (no licence statement) |
| FRB sample (liamconnor) | Unclear: LICENSE file is empty | Not found | https://api.github.com/repos/liamconnor/frb_baryon_connor2024/license | "\"size\":0" |
| Cosmic-chronometer covariance (Moresco) | Unclear: project has no licence | Required (cite original papers) | https://gitlab.com/mmoresco/CCcovariance/-/raw/master/README.md | "please remember to cite the original papers providing the measurements" |

Not covered: the other packages under python-deps, submodules, and the SIMBA simulation code.

VizieR catalogues carry per-dataset licences that still need checking one by one.
