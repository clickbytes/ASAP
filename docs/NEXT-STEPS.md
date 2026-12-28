# What the 28 December stress tests leave standing, and what to do next

Short navigation note for I-0133 to I-0141. The [session record](SESSION-2026-12-28-STRESS.md) has the method, reviews, errors and checks. All work reuses development data or covariates; only [I-0141](../iterations/I-0141.md) was preregistered, and none of it is an independent validation. No status of H0–H6 changes.

## Where the headline results stand

| Result | What held | What did not |
|---|---|---|
| SDSS far-minus-near oxygen, −0.049 dex (O3N2) | Negative in all 54 adequately supported variants ([I-0133](../iterations/I-0133.md)) | N2 gives −0.016 dex; a selection-robust N2 estimand does not determine the sign. In 134 MaNGA galaxies a larger aperture alone gives −0.019 dex, 39% (28–54%) of the contrast; the share is not additive and the frozen reading is undetermined ([I-0141](../iterations/I-0141.md)) |
| Negative gas-mixing difference | Reproduces for O3N2 ([I-0010](../iterations/I-0010.md)) | Positive by construction with N2 and the same weights ([I-0136](../iterations/I-0136.md)) |
| Image-guided field choice | Frozen numbers reproduce | The area-variance comparator can be worse than uniform choice; at equal pixel cost and 8-spaxel width the gain over uniform choice spans zero ([I-0135](../iterations/I-0135.md)) |
| Calibration on repeated exposures | Reproduces exactly | It is one constant offset: pipeline agreement, not accuracy ([I-0140](../iterations/I-0140.md)) |
| [O III] spacing offset, −1,875 ppm | Reproduces | Depends on weighting and continuum; the negative sign disappears in one post hoc continuum fit (supported, not proven); not evidence about α ([I-0139](../iterations/I-0139.md)) |

## Next, in order of expected information

1. **Separate aperture from resolution.** Degrade spatially resolved maps to the SDSS seeing and fibre, or repeat with higher-resolution data. P-0144 has no seeing model. At DESI-sized radii the same maps give −0.006 dex for O3N2, a PSF-diluted post hoc input, not a DESI measurement.
2. **A DESI DR1 test.** The covariate gate passes ([I-0138](../iterations/I-0138.md)) and the files are [pinned](../analysis/p0143/desi/desi_pins.md). It needs a new design: an aperture model, a parent sample that does not depend on [O III], and verdict rules that can return either answer at a 0.01 dex effect. The [first draft](../protocols/P-0143.md) was rejected. No DESI line value has been read.
3. **A selection-independent parent sample** for the SDSS contrast, so that line detection is part of the estimand.
4. **Field selection:** fix the cost unit and include uniform choice as a baseline in any new protocol.

## Engineering and data

* A [workflow draft](../.github/workflows/check.yml) runs the offline checks; it has never run on the hosting service or on Linux.
* [Input guide](DATA-INPUTS.md) and [licence table](DATA-LICENCES.md). A sampled fetch worked; the full set has not been fetched. Redistribution terms are unclear for several sources.
* The session copy of the inputs is on the same machine as the original. An off-machine backup is still missing.
