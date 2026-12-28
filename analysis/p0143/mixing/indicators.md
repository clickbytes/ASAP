# Indicators and rules listed before computing D under them (2026-12-28T13:22:49Z)

Not blind: published O3N2 results and a colleague's report that MaNGA N2 gives D>0 in every host were known.
D = Y(sum of fluxes) - sum_i w_i Y(F_i), w = H-alpha share, per host; median over hosts with host bootstrap.
Calibration constants and ranges below are quoted from memory except M13 O3N2 (repo); verify before citing.

**Note, 28 December 2026, after the run.** The constants were checked against the calibration papers and agree. The ranges for the linear N2, N2S2Hα and S calibrations were not found in those papers: treat them as assumed. The S-calibration dust correction is a choice made here.

| id | formula for 12+log(O/H) | stated range | lines |
|---|---|---|---|
| O3N2_M13 | 8.533 - 0.214 O3N2 | -1.1 < O3N2 < 1.7 | Hb, [OIII]5007, Ha, [NII]6584 |
| O3N2_PP04 | 8.73 - 0.32 O3N2 | -1 < O3N2 < 1.9 | same |
| N2_M13 | 8.743 + 0.462 N2 | -1.6 < N2 < -0.2 | Ha, [NII] |
| N2_PP04lin | 8.90 + 0.57 N2 | -2.5 < N2 < -0.3 | Ha, [NII] |
| N2_PP04cub | 9.37 + 2.03 N2 + 1.26 N2^2 + 0.32 N2^3 | -2.5 < N2 < -0.3 | Ha, [NII] |
| N2S2Ha_D16 | 8.77 + y + 0.45 (y+0.3)^5, y = log([NII]/[SII]) + 0.264 N2 | -1.1 < y < 0.5 | Ha, [NII], [SII]6716+6731 |
| Scal_PG16 | Pilyugin & Grebel 2016 S calibration (two branches at log N2' = -0.6) | 7.0 < Y < 8.8 | Hb, [OIII], [NII], [SII]; dust corrected |

O3N2 = log([OIII]/Hb) - log([NII]/Ha); N2 = log([NII]/Ha). [OIII]4959 and [NII]6548 taken as 1/3 of the
stronger line. PG16 needs dust correction: Balmer decrement 2.86, Cardelli RV=3.1
(k: Hb 3.61, [OIII] 3.47, Ha 2.53, [NII] 2.52, [SII] 2.43), applied to each region and, separately, to the summed flux.
Other calibrations are not used: those needing [OII] or auroral lines are not available in all three inputs.

## Rules
- R_pub (primary): exactly the published rows of each survey, same rows for every indicator; report the share
  of rows and pooled values outside each stated range. Indicators needing [SII] use rows with positive [SII].
- R_range: additionally require each row and the pooled value inside the indicator range (host needs >=30 rows).
- R_noO3 (N2 indicators only): rows selected on Ha and [NII] S/N>=5 and N2 < -0.4, no [OIII]/Hb or BPT
  (PHANGS and eCALIFA; MaNGA additionally keeps its EW cut).
- W_equal: equal weights on R_pub rows (shows what stops being forced).
- Host bootstrap: 10000 draws, seed 27071, median of hosts. Surveys are not pooled.
