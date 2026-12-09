# Interactive demonstrator

Open [index.html](index.html) locally in a modern browser after cloning or downloading the repository. The page is self-contained and does not fetch any network resources; GitHub's file viewer may display HTML source rather than execute it. GitHub Pages deployment has not been enabled or verified.

Four linked modules: (1) signed alpha-drift screen with an explicitly labeled exploratory sweep, (2) renewing-population and two-clock inverse, (3) conditional radial age tomography and dipole degeneracy, (4) reference FLRW age and horizon. Reset restores saved model inputs. The page embeds selected results from I-0002–I-0004; figures in docs/figures are separate publication graphics.

Validation: 19 JavaScript model and static markup checks were executed during construction (anchor/threshold, mean-age limits, rank deficiency, radial difference, horizon and age, unique IDs and referenced controls). No actual browser automation, visual screenshot QA or deployment test has been performed. The controls are an explanatory prototype, not an empirical fit or a full relativistic solver.

Additional wiring test: the embedded script was executed against a minimal JavaScript DOM stub; 14 assertions checked initial output, exploratory crossing, narrow-mode clamp, renewal limit, singular inverse, zero curvature, H0 change, reset and all chart SVG strings. The first run failed a two-decimal horizon display check with 5,000 integration steps; resolution was raised to 20,000 and the displayed value was checked against the reference within 0.02 Gly (allowing display rounding). No layout or browser-engine behavior verified. Fixed the narrow range step to allow exact zero and reserved more space for radial labels.
