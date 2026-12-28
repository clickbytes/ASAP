# Fibre-aperture term: method written before computation

Written 2026-12-28T13:27:53Z (UTC). Exploratory, post hoc. Not a preregistration.

Already known when written: I-0133 values (-0.049 O3N2, -0.016 N2); I-0010, including a -0.064 dex
O3N2 change from 0.5 Re to the full MaNGA footprint; the first lines of an earlier aperture replay
(.git/asap-session-inputs/manga-aperture-transfer.json) with small positive median terms under
simulated seeing. The 80 MaNGA maps are previously examined development data.

Expected sign: large minus small aperture NEGATIVE (negative gas-metallicity gradients), for O3N2
more than N2. Expected size a few hundredths of a dex for O3N2.

Data: 80 MaNGA DR17 HYB10 MAPS on disk; redshifts from results/nebulae/feedback/transfer-sources.json;
mass and fibre D4000 by 2 arcsec sky match to the pinned astroML SDSS DR8 tables.

Radii: 1.5 arcsec (SDSS) and 0.75 arcsec (DESI) at the median z of the near and far SDSS class
members (flat LCDM H0=70, Om=0.3). Circular on the sky, partial spaxels by 10x10 subsampling.
Spaxels: all four lines with DAP mask 0, ivar>0, finite flux; no per-spaxel S/N or sign cut.
Coverage >= 0.9 of the circle area in both apertures. Aperture cuts on summed flux in BOTH
apertures: S/N>=3 on four lines (spaxels treated as independent), Kauffmann star-forming,
O3N2 in (-1.1, 1.7).
Statistic: paired large-minus-small; median and mean; 10,000 host bootstrap draws; splits at
median mass and D4000; reweighting to the I-0133 mass x D4000 class weights over occupied classes.
PSF sensitivity: near radius enlarged in quadrature by half of 2.5 arcsec FWHM; far radius enlarged
by half of an assumed 1.4 arcsec SDSS FWHM; also coverage threshold 0.5 and S/N 0.
Fraction: term divided by the SDSS contrast of the same indicator. This is not an additive
decomposition of the SDSS contrast.
