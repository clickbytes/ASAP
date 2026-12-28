# Pre-declared variants (written 2026-12-28T13:02:51Z, before any variant was computed)

Prior knowledge: the published baseline numbers (+0.087 catalogue, -0.049 standardized) and the archive
column names/summary statistics were seen. No variant contrast had been computed.

Estimand: far (0.14<=z<0.22) minus near (0.02<z<0.06) mean Y, standardized on classes, pooled weights.
Baseline B00: mass width 0.25, offset 0; D4000 width 0.10, offset 0; >=30 per class in all four shells;
weights = pooled counts over all four shells. All variants change one thing from B00 unless stated.
Adequate support = >=5 classes. Interval = spatial delete-one-cell jackknife (fixed classes/weights).

## Gate set (G1: every adequately supported one must be < 0)
Every variant here keeps mass x D4000 conditioning.
- B00 baseline
- Mass width: M010, M015, M050 (dex). Mass offset (fraction of 0.25): Mo25, Mo50, Mo75
- D4000 width: D025, D050, D200. D4000 offset (fraction of 0.1): Do25, Do50, Do75
- Joint: J_fine (0.10 x 0.05), J_coarse (0.50 x 0.20)
- Min count: N10, N100
- Support: S_nf (>=30 near and far only; weights pooled near+far); S_nf10 (same, >=10)
- Weights (all-four support): W_near, W_far, W_equal
- Near lower edge: Z03, Z04
- Edges: E_near05, E_near07 (near upper edge), E_far12, E_far16 (far lower), E_far18, E_far20 (far upper),
  E_shift_m (all four edges -0.01, near lower stays 0.02), E_shift_p (all edges incl. lower +0.01)
- [OIII]5007 S/N: SN5, SN10
- All four lines S/N (only if the pinned source FITS can be obtained and blob-verified): ALL5, ALL10
- Aperture/size extra dimension: R_ang (petror50 arcsec edges 1.5,2,2.5,3,4,6), R_ang2 (edges 2,3),
  R_kpc (physical R50 edges 2,3,4,6,9 kpc)
- Star-formation extra dimension (flat LCDM H0=70 Om=0.3; fibre flux, no aperture correction):
  H_raw (log L_Halpha, 0.25 dex), H_dust (Balmer-decrement corrected, Cardelli k_Ha=2.53,k_Hb=3.61, 0.25 dex),
  H_dust50 (0.50 dex), H_sd (dust-corrected L_Ha per physical fibre area, 0.25 dex),
  H_ssfr (dust-corrected L_Ha / total mass, 0.25 dex); SFR_cat (catalogue sfr column, 0.25 dex, if present)
- Completeness (no K/evolution correction; r = modelmag_r - extinction_r):
  Mr210, Mr215, Mr220 (absolute cut M_r < value), Mr_class (M_r 0.5 mag extra dimension),
  r176 (apparent r<17.6), Mass105 (log M>=10.5)
- AGN: AGN_K (below Kauffmann 2003 curve), AGN_K01 (0.1 dex below it)
- Data quality: Q_flux (drop absurd fluxes >1e7), Q_d4000 (d4000_err<=0.03)
- Combined: C_sfr_ap (mass x D4000 x H_dust50 x R_ang2), C_complete (Mr215 + H_dust50),
  C_z04_ap (Z04 + R_ang2)

## Diagnostic set (not part of G1; for attribution)
- U catalogue (no conditioning); O_mass (mass only); O_d4000 (D4000 only); O_mass_sfr (mass x H_dust, no D4000);
  O_mass_r (mass x R_ang)
- I_N2: Marino N2 indicator Y=8.743+0.462*N2 (different observable)
- T_shells: standardized means per original shell and per finer z bins with fixed B00 classes
- T_classes: per-class contrasts; T_nearz: trend with z inside the near shell at fixed class
- T_reg: class fixed effects + far dummy, adding log r50 and log L_Ha covariates

Aperture note: the 1.5 arcsec fibre radius covers disjoint physical radii in the near and far shells,
so physical aperture cannot be matched by any variant here; only the covering ratio 1.5/r50 can.

## POST HOC additions (written 2026-12-28T13:05:10Z, after the gate and diagnostic results were seen)
Not part of G1.
- P_N2: every gate variant repeated with the N2 indicator
- P_comp: split of the contrast into [OIII]/Hbeta and [NII]/Halpha parts for selected variants
- P_Loiii_z, P_Lall_z (z = 0.10, 0.14, 0.18): keep a galaxy only if its [OIII] (all four) line flux, moved to
  distance z, would still exceed the floor flux F0 = 3 x median catalogue error of that line (equalises the line
  luminosity limit for z below that value; far galaxies above it are not fully equalised)
- P_near06: far minus the 0.06-0.10 shell and 0.10-0.14 shell (adjacent-shell contrasts, fixed B00 rule)
- POST HOC 2 (written 2026-12-28T13:05:43Z, after P_L* results): P_single_line: the same z=0.14 floor on one line at a time
  (H-alpha, H-beta, [NII], [OIII]) and at z=0.12 for [OIII], to see which line's detection limit matters.
