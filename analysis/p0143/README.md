# Scripts of the 28 December stress tests

[Session record](../../docs/SESSION-2026-12-28-STRESS.md) · [Next steps](../../docs/NEXT-STEPS.md) · [Input data](../../docs/DATA-INPUTS.md)

The folder name is the branch's first question. It holds the code for I-0133 to I-0141, not only for the rejected P-0143.

Run from the repository root. Times are one replay on 28 December 2026 (Windows, Python 3.14.7, NumPy 2.5.4, pandas 3.1.2, SciPy 1.18.1, astropy 8.0.3), five jobs in parallel, with inputs already on disk. Write `--out-dir` outside the repository to compare with the committed files.

| Record | Command | Needs beyond the repository | Time |
|---|---|---|---:|
| I-0133 | `python -B analysis/p0143/run.py --out <file.json>` | two pinned astroML FITS files (downloaded if absent) | 55 s |
| I-0135 | `python -B analysis/p0143/nebular/run.py --out-dir <dir>` | — | 39 s |
| I-0136 | `python -B analysis/p0143/mixing/compute.py --fetch --out-dir <dir>` | eCALIFA files, 78 MB | 26 s |
| I-0137 | `python -B analysis/p0143/aperture/aperture.py --maps <dir> --out-dir <dir>` | 80 MaNGA maps of the feedback manifest, FITS files | 17 s |
| I-0139 | `python -B analysis/p0143/doublet/doublet_check.py --out-dir <dir>` | — | 36 s |
| I-0139 | `python -B analysis/p0143/doublet/absorption_test.py --templates-dir <dir> --out-dir <dir>` | SDSS DR7 templates `spDR2-000` to `-022` | 26 s |
| I-0139 | `python -B analysis/p0143/doublet/absorption_sensitivity.py --templates-dir <dir> --out-dir <dir>` | the same | 128 s |
| I-0140 | `python -B analysis/p0143/calibration/calibration_check.py --gama <csv> --out-dir <dir>` | `gama_sdss.csv`, not committed; `--fetch` instead sends a GAMA line query | 3 s |
| I-0141 | `python -I -B analysis/p0143/aperture/p0144.py run --repo . --drpall <fits> --roster analysis/p0143/aperture/roster.json --maps <dir> --out-dir <dir>` | MaNGA drpall v3_1_1 and 160 maps, about 1.2 GB | 16 s on downloaded maps; about 7 min with the download |
| I-0141 post hoc | `aperture/psf_sensitivity.py` and `aperture/desi_radii.py`, both `--maps --drpall --out-dir` | the same maps | 18 s, 17 s |
| Power tables | `transfer/power.py`, `transfer/power_at_counts.py`, `transfer/power_p0143.py` | — | 2 s, 4 s, 5 s |

The three `transfer` scripts write their tables in place.

Not replayed in that pass, because they query a remote archive:

* [GAMA covariate gate](gama/README.md) (I-0134): portal queries for covariates only.
* [DESI covariate gate](desi/desi_main.md) (I-0138): about 2 GB of range reads; the original run took 3 minutes.

Some diagnostics quoted in I-0133 were computed in the working run and are not reproduced by these scripts; the record says which.
