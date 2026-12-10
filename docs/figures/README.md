# Visual catalogue

Ten original SVGs generated from saved I-0002–I-0004 JSON results and conceptual diagrams. Colors are semantic: teal for controls/conditional results, blue for model/input, gold for open/conditional questions, red for rejected unconditional implications. Every graphic is a research presentation, not observational evidence.

| Figure | What it shows |
|---|---|
| [01](01-overview.svg) | Full research arc |
| [02](02-hypothesis-map.svg) | Hypotheses, null, open candidates and negative results |
| [03](03-three-clocks.svg) | Three time quantities and stability definitions |
| [04](04-stability-screen.svg) | Log-scale threshold comparison and restricted bound |
| [05](05-environment-and-clocks.svg) | Empirical charge-state control versus synthetic inverse algebra |
| [06](06-inverse-time.svg) | Different cosmological ages and population renewal saturation |
| [07](07-geometry.svg) | No-center FLRW versus a conditional radial profile |
| [08](08-tomography.svg) | Synthetic conditional inversion, uncertainty and degeneracy |
| [09](09-size.svg) | Age×c, Hubble radius, horizon and observable diameter |
| [10](10-architecture.svg) | Proposed sibling roles and interfaces |

From repository root, run `node tools/render-figures.mjs` to regenerate the SVGs and `node tools/render-figures.mjs --check` to compare byte-for-byte. The construction checked basic tag nesting, metadata and absence of invalid numeric strings. Full visual QA in a browser/graphics renderer is still outstanding. Do not read diagram radii or sketches as measured physical positions.

## Primary postulate (static concept figure)

[11 — Redshift-conditioned matter evolution](11-redshift-matter.svg): primary P0 workflow. This is a standalone SVG, not an output of the ten-figure generator, and does not plot new numerical results. See [P0](../REDSHIFT-MATTER-EVOLUTION.md).

## P0-F concept figure

[12 — Multiscale field and center inference](12-fractal-field.svg): normalized spherical toy slopes and conditional inverse diagnostics. Static concept artwork, not one of the ten generated SVGs, and not an observed sky map.

## B4-F benchmark figure (generated)

[13 — Synthetic center candidate acceptance](13-center-benchmark.svg) compares recorded outcomes, not empirical center detection. Regenerate `node tools/render-b4f.mjs` or check with `node tools/render-b4f.mjs --check`. Data from both saved B4-F JSON files. No browser rendering audit.
