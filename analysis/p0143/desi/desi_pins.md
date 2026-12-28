# DESI pins for draft P-0143 (2026-12-28T13:29Z)

No table data were requested. Full record: `desi_pins.json`; every requested byte range: `range_log_all.tsv`.

## Files
Base: https://data.desi.lbl.gov/public/dr1/vac/dr1/fastspecfit/iron/v4.0/catalogs/
Official SHA-256: https://data.desi.lbl.gov/public/dr1/vac/dr1/fastspecfit/iron/v4.0/catalogs/dr1_vac_dr1_fastspecfit_iron_v4.0_catalogs.sha256sum (copy: `official.sha256sum`). Digests are the publisher's; files were not downloaded.

| File (`fastspec-iron-main-bright-nside1-*.fits`) | Bytes (HEAD) | Rows | SHA-256 |
| --- | ---: | ---: | --- |
| hp00 | 448378560 | 101838 | `ea2a9f0050010596fa45fb24fd2633d9e37a01ea274b92c395761ec9490b035f` |
| hp01 | 4476185280 | 1017041 | `cf4b168a62b2c2f446140c0bb4e69292766c93f7a8fc70f711b7941ba8e1a612` |
| hp02 | 5979507840 | 1358627 | `13a83562447fbf5addea65b3aaacbabdd308be0bba76e50bc01c8fcefdb68617` |
| hp03 | 1776346560 | 403581 | `b160a27b5b925c83ae826a64258aa8ada0cf04fe2148804fc2d3c5462ab62887` |
| hp04 | 4320207360 | 981600 | `5c486234e5d16c4d5b7ffa0c7c0519acf92a399d5d9c2080bd31cd108859e227` |
| hp05 | 1325139840 | 301057 | `a3423304afeea4a924fe93cb10ba8e60e0bb507e2bcedd1750852bd4cc659976` |
| hp06 | 5930377920 | 1347464 | `fb54803c984cef893dd34a3cf0eb445a12b4c33b7deb24f918a2a995cdee61b7` |
| hp07 | 2965190400 | 673711 | `96e33d9b0a0593a724808b36615382e048f92bae1bf9369d0265c13967746535` |
| hp08 | 359896320 | 81734 | `f5bb72b8fe67ceed1c1ebfee5da05a97a665c6c9cc200692a56cb46fe20c4ddb` |
| hp09 | 294422400 | 66856 | `e3655719e1092c5c9f9a6b2f6d72676fc42613bdc690ed75da3a6f98988c8a34` |
| hp10 | 200741760 | 45570 | `8b14b934a44112f2b0497b1d6330a4bcad20c7d2174b2be129bb40b85d6ec2ae` |
| hp11 | 294387840 | 66848 | `c3021e90f16619a934e195e7b9922da7ab47777008e4a20ce5f0376b6d0c0392` |

Total 28370782080 bytes.

## Columns (from header blocks of 12 files; identical schema)
- **METADATA**: TARGETID (K), SURVEY (4A), PROGRAM (6A), BGS_TARGET (K), DESI_TARGET (K), RA (D), DEC (D), Z (D), ZWARN (K), DELTACHI2 (D), SPECTYPE (6A), Z_RR (D)
- **SPECPHOT**: LOGMSTAR (E), LOGMSTAR_IVAR (E), DN4000 (E), DN4000_IVAR (E), DN4000_OBS (E), DN4000_MODEL (E), DN4000_MODEL_IVAR (E)
- **FASTSPEC**: HALPHA_FLUX (E), HALPHA_FLUX_IVAR (E), HALPHA_BOXFLUX (E), HALPHA_BOXFLUX_IVAR (E), NII_6584_FLUX (E), NII_6584_FLUX_IVAR (E), NII_6584_BOXFLUX (E), NII_6584_BOXFLUX_IVAR (E), HBETA_FLUX (E), HBETA_FLUX_IVAR (E), HBETA_BOXFLUX (E), HBETA_BOXFLUX_IVAR (E), OIII_5007_FLUX (E), OIII_5007_FLUX_IVAR (E), OIII_5007_BOXFLUX (E), OIII_5007_BOXFLUX_IVAR (E)

Rows are aligned by position across METADATA, SPECPHOT and FASTSPEC only if TARGETID agrees; check that at execution.

## Data model
[fastspec.html](https://fastspecfit.readthedocs.io/en/latest/fastspec.html): LOGMSTAR is "Logarithmic stellar mass (h=1.0, Chabrier 2003 IMF)". DN4000 is from the emission-line subtracted spectrum, DN4000_OBS from the observed one; DN4000_IVAR serves both. Line fluxes are in 1e-17 erg/(cm2 s), with inverse variances in the matching inverse-square unit; the headers carry no unit for these columns.
A4 found that LOGMSTAR as stored matches SDSS masses and that adding an h shift does not. Record only; the protocol bins the stored value.

## Known issues to decide before freezing ([iron.html](https://fastspecfit.readthedocs.io/en/latest/iron.html), v4.0)
- Emission-line subtracted DN4000 is affected by a Galactic-extinction bug. The draft must choose DN4000 or DN4000_OBS knowingly.
- Faint-line FLUX_IVAR is too large, so 3 sigma cuts and the [N II] upper limit u are too tight. BOXFLUX_IVAR is unaffected.
- DN4000_IVAR errors are 15-40% too large; the (0, 0.2] error cut acts on them.
- The page prints the v4.0 release date as "2027 (Exact date TBD)", although the files are public. Confirm the release status.

## Licence
[CC BY 4.0](https://data.desi.lbl.gov/doc/acknowledgments/): cite the DR1 paper and include the DESI acknowledgment text there. [FastSpecFit](https://fastspecfit.readthedocs.io/en/latest/acknowledgments.html): cite Moustakas et al. (2026).

## Audit
1242 header ranges of 2880 bytes; 0 outside a header; 0 in files without a complete walk. Data blocks were skipped by size arithmetic.

## Still open
- BGS_BRIGHT bit value of BGS_TARGET (not in headers; take from a pinned desitarget version)
- SDSS DR8 position list and checksum
- script commit, synthetic tests, software versions
- per-byte-range digests
