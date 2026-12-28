# A9 candidate causes of the -1875 ppm [O III] spacing offset

Written 2026-12-28T13:30:45Z, before any test. All tests are post hoc: the result, the data and doublet.py are known.
Seen before writing: doublet.py, the column list and first four rows of dublety.csv.

| ID | Candidate | Test |
|---|---|---|
| H1 | Wrong laboratory wavelengths or air/vacuum mix | Recompute q0 from NIST air values with Edlen/Ciddor conversion and from level energies |
| H2 | Pixel conversion (loglam grid, centres) | Check grid step; shift grid by half a pixel; injection on the same grid |
| H3 | Continuum model, neighbours (He I 5016 near 5007), asymmetry | Mask He I; constant/quadratic continuum; double-Gaussian or core-only fits; residual stack |
| H4 | Window edges | Vary +-850 km/s window |
| H5 | Initial values and bounds | Vary start and bounds; count shifts |
| H6 | Inverse-variance weights and masks | Uniform weights, smoothed ivar; ignore and_mask; split by masked pixels |
| H7 | Sky lines | Split by distance to sky lines |
| H8 | S/N-dependent fit bias (key) | Inject lab-spaced doublets at observed amplitude, width, z into line-free real noise of the same spectrum; same fit_line |
| H9 | Redshift / observed wavelength dependence | Regress on z; split by shell and plate epoch |
| H10 | Unweighted mean dominated by noisy or outlying fits; sampling fluctuation | Median, trimmed, inverse-variance means; S/N thresholds; chi2 of scatter against formal errors |
