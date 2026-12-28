# A4: can DESI DR1 carry the near-vs-far test? (2026-12-28, covariates only)

## Short answer
Feasible in projection, not yet shown on the DR1 main sample. DESI re-observes SDSS galaxies, so it gives **instrument** independence. A **galaxy-disjoint** near sample is a separate, unmeasured problem.

## What was counted
FastSpecFit Iron v4.0, `fastspec-iron-sv3-bright.fits` (One-Percent survey). HTTP range reads of the METADATA and SPECPHOT HDUs only; the FASTSPEC (emission-line) HDU was never requested. Only RA, Dec, Z, ZWARN, DELTACHI2, SPECTYPE, targeting bits, r fluxes, LOGMSTAR, DN4000 (+ivar) were analysed (APERCORR was loaded, not used). Selection: GALAXY, ZWARN=0, DELTACHI2>40, BGS_BRIGHT bit, Dn4000 in 0.5-3 with error <=0.2. **No star-forming cut** (it needs lines), so class counts are upper bounds for the analysis sample.

- BGS_BRIGHT good galaxies: 150,205. Near (0.02<z<0.06): 7,845 (6,107 with usable Dn4000 and mass). Far (0.14<=z<0.22): 40,301 (32,872).
- 13 classes use floor(4 logM), floor(10 D4000), as in `statistics_sky.py`.

### Variables do not map one-to-one
2,570 galaxies matched by position (1") to the SDSS replay sample (only its ra, dec, z, d4000, mass read):
- mass: SDSS minus FastSpecFit LOGMSTAR = -0.034 dex (median), with LOGMSTAR taken as stored. The data model says h=1.0; applying +0.31 for that gives a 0.34 dex mismatch. Resolve this before freezing a protocol.
- D4000: SDSS `d4000` minus DESI DN4000 = +0.083 (median). DN4000 is the narrow, emission-line-subtracted index; a definitional difference in the SDSS column is my inference.
- Same class after calibration: only 22-24%. The classes are not portable; define them inside DESI, or recompute the SDSS definition from DESI spectra.

| SV3 calibration | near per class | far per class | classes >=30 in both |
|---|---|---|---|
| offset | 17,40,8,26,38,14,22,30,17,11,14,20,17 | 303 to 1338 | 3/13 |
| linear D4000 (0.616x+0.588) | 5,53,2,33,57,20,43,33,35,15,35,24,45 | 95 to 1775 | 8/13 |

(Using the documented +0.31 mass shift and no D4000 calibration: 9/13; that mapping disagrees with SDSS, so do not use it.)

**SV3 alone does not reliably pass**, and would fail after a star-forming cut.

### Projection to DR1 main (extrapolation, not a count)
Main-bright merged files hold 6,445,927 targets against 265,293 in SV3 bright: factor 24.3. A crude star-forming fraction per near class (DESI r<17.77 galaxies that are in the SDSS star-forming sample) gives projected near counts >=30 in 13/13 (offset) or 10/13 (linear); far counts stay above 100 with the overall far fraction (0.05-0.09). **Projected pass of the >=8/13 gate.** Assumes SV3 is representative and that DESI line S/N cuts keep a similar fraction; neither is tested (line S/N was not queried).

## Re-observation and independence
- 2,614 SV3 galaxies with good redshifts are also in the SDSS discovery sample with |dz|<0.001: DESI does take new spectra of SDSS galaxies. This is measured; I found no documentation sentence stating the policy.
- Same galaxies = not an independent sample. In SV3, 967 of 7,845 near and 168 of 40,301 far galaxies are in the SDSS star-forming sample.
- **Warning:** all or nearly all near class galaxies have r<17.77, the SDSS main limit. Removing SDSS-observed galaxies may empty the near classes, as in GAMA. A disjoint test would have to use DESI sky that SDSS DR8 spectroscopy did not cover (for example much of the south galactic cap). Not counted.

## Instrument and data facts
- Coverage: [BGS Bright r<19.5, BGS Faint 19.5-20.175](https://arxiv.org/abs/2208.08512); both windows are populated.
- Fibre 1.5" (same paper): 1.2 kpc at z=0.04, 4.6 kpc at z=0.18 (my calculation), against SDSS 2.4 and 9.1. Near fibres sample very central gas; with negative metallicity gradients this can push far-near negative, the sign of the SDSS result. APERCORR rescales flux, it cannot undo gradients.
- Flux calibration: [6-10% (DR1 paper, Table 6)](https://arxiv.org/abs/2503.14745). BGS exposures are short compared with SDSS (from general knowledge, not checked), so line S/N selection will differ.
- [FastSpecFit data model](https://fastspecfit.readthedocs.io/en/latest/fastspec.html): LOGMSTAR (Chabrier), DN4000 (Balogh 1999 narrow, lines subtracted), DN4000_OBS, DN4000_MODEL, line fluxes with inverse variances.
- [Known issues](https://fastspecfit.readthedocs.io/en/latest/iron.html): faint-line flux uncertainties are underestimated (affects S/N cuts); DN4000_IVAR errors implied are 15-40% too large; emission-subtracted DN4000 is affected by an extinction bug in FLUX_SYNTH; some inverse variances unphysically large. Record the VAC version.
- Licence: [CC BY 4.0](https://data.desi.lbl.gov/doc/acknowledgments/), cite the DR1 paper, include the DESI acknowledgment text; FastSpecFit has its own acknowledgments page.

## Access route
- Works: `https://data.desi.lbl.gov/public/dr1/vac/dr1/fastspecfit/iron/v4.0/catalogs/` with HTTP Range (254 MB for SV3 in under a minute). Main-bright is 12 files up to about 5.6 GB each; range-reading METADATA+SPECPHOT alone would cut the volume.
- Unreliable today: Astro Data Lab anonymous TAP (`https://datalab.noirlab.edu/tap/sync`). One table list succeeded at 13:09:34 UTC (desi_dr1 has zpix, photometry, emfit, stellar_mass_emline, agngal and an SDSS DR17 crossmatch `x1p5__zpix__sdss_dr17__specobj`; no FastSpecFit table seen). All later data and column queries failed with a connection-pool timeout; the REST query service timed out. No count came from Data Lab, so no transport truncation check applies to it.
- Transport check for the file route: byte lengths asserted per request, row widths match NAXIS1, TARGETID identical between HDUs and unique, and the z partition sums to the total (150,205).

## Query log and code
- The query log (not packaged) (timestamped TAP, REST and Range requests; the 13:09:34 table list preceded logging)
- SV3 scripts and covariate arrays were working files and are not packaged

## Suggested next step
Count DR1 main-bright (METADATA+SPECPHOT), with classes defined in DESI variables, inside and outside the SDSS spectroscopic footprint, before registering any outcome.
