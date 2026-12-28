# Two-hour research log

2026-12-28 · 10:24:31–12:24:31 UTC planned. Starting point [I-0128](../iterations/I-0128.md), revision 467ba24. Six GPT-6.1 Sol specialists rotate through three slots. The coordinator reviews each result and assigns the next unresolved check. All reanalyses remain exploratory. Register new predictions before scoring. Preserve prior decisions.

| Direction | First dependency | Follow-up decision |
|---|---|---|
| 01 clocks | Cross-survey calibration | Test identifiability of shape under selection |
| 02 spatial | Compression loss | Compare spatial summaries with nuisance projection |
| 03 chemistry | Group labels and completeness | Verify joins before abundance access |
| 04 gravity | Endpoint ambiguity | Test whether independent constraints reduce the span |
| 05 scales | Curvature power | Require shared-formation controls |
| 06 measurement | External field metadata | Verify aperture and wavelength support before flux access |

## Log in UTC

- 10:24 · Launched 03, 05 and 06. Initial priorities are group support, estimator power and third-field metadata. Second rotation covers 01, 02 and 04. Later cycles depend on the first findings.
- 10:32 · 03 found 559,028 rows and an apparent group schema mismatch. 06 recovered complete MAST pagination and is checking custom aperture metadata with transport provenance. 05 tested local polynomial estimators and identified missing-corner sensitivity. Keep calibration and outcomes closed.
- 10:35 · 03 and 05 finished first pass. The 05 reviewer reproduced 03 with staged metadata. 01 and 02 launched. Next checks include DR7/DR8 bridge coverage and missing-stencil bias. 06 recovered 313 medium MSA IDs, with 306 numeric matches per grating. Source identity remains unresolved.
- 10:36 · 04 launched. Offline integration via python -B tools/check-round2.py passed 03 (1.489 s), 05 (0.175 + 0.109 s) and 06 (0.154 s). See [03](round2/03.md), [05](round2/05.md), [06](round2/06.md).
