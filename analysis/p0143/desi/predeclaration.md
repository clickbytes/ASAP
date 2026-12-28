# DESI DR1 main-bright covariate-count gate: predeclaration

Written 2026-12-28T13:23:49Z, before any request to a main-bright file.
Prior knowledge: covariate-only counts of the SV3 bright file (a different survey file) have been seen, and the documented main-bright row counts per file. No main-bright row has been read. No outcome (line flux, error, S/N, EW, metallicity) has been read for any DESI object.

## Data
FastSpecFit Iron v4.0, fastspec-iron-main-bright-nside1-hpNN.fits. HTTP Range reads of the primary header, METADATA and SPECPHOT only; FASTSPEC is never requested. Columns parsed: TARGETID, RA, DEC, Z, ZWARN, DELTACHI2, SPECTYPE, BGS_TARGET, LOGMSTAR, DN4000, DN4000_IVAR.

## Files (fixed by rule, not by content)
1. hp01.
2. hp02, only if hp01 finishes downloading within 200 s. Planned volume about 0.97 GB + 1.30 GB (limit 3 GB, 8 min). If hp01 alone would exceed the limit, the run stops and reports that.
Gate is evaluated on the pooled counts of the files processed (also reported per file). It is a lower bound for the full survey.

## Selection
SPECTYPE=GALAXY, ZWARN=0, DELTACHI2>40, BGS_TARGET bit 1 (BGS_BRIGHT), 0.5<=DN4000<=3, DN4000_IVAR>0 with 1/sqrt(IVAR)<=0.2, LOGMSTAR>0 (finite), unique TARGETID. No star-forming cut.
Shells: near 0.02<z<0.06; far 0.14<=z<0.22.

## Class rule and gate
Class = (floor(4*LOGMSTAR as stored), floor(10*DN4000)). Keep every class with >=30 galaxies in BOTH shells. PASS if at least 8 such classes exist.

## Secondary diagnostics (do not change the gate)
a. Same counts after removing galaxies within 1 arcsec of a galaxy in the SDSS development sample (galaktyki.csv.gz; only ra, dec read).
b. Sky: equal-area cells of 1 deg2 (RA step 1 deg, uniform step in sin Dec). A cell is outside the development footprint if it holds no development galaxy. Report the fraction of the file's occupied cells and of its near/far galaxies outside, and the class counts there.
