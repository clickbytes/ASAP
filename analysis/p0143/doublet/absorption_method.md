# Stellar-continuum subtraction: method and expectation

Written 2026-12-28T13:41:41Z, before any template fit. Post hoc: the I-0139 numbers are known.

Method: 23 SDSS stellar cross-correlation templates (spDR2-000 to 022, classic.sdss.org), non-negative combination with a degree-4 multiplicative Legendre polynomial, over rest 4500-5300 A with emission lines masked ([O III] +-700 km/s, so absorption under the lines is predicted from other features). Stellar velocity and extra broadening chosen on a grid by chi-square. The full model is subtracted and both lines refitted with the archived fit_line and the same quality cuts. Compare on the same spectra with and without subtraction.

Expectation if absorption causes the offset: the lowest-contrast third moves at least halfway to zero (inverse-variance -3429 to above -1700 ppm), the highest third changes by less than 400 ppm, and the inverse-variance mean moves toward zero from -952. Control: the real-pixel injection bias (-285 ppm weighted, -788 unweighted) should shrink when injected into the subtracted spectra. If the control does not improve, the test is inconclusive whatever the offset does.
