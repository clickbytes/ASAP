# Independent high-precision boundary and uncertainty-threshold review

2026-12-28 · Follow-up to [the earlier independent review](inventory-review.md). No prior number, protocol, lead implementation or 06 file changed. The [new checker](high_precision_inventory_review.py) uses Python standard-library Decimal at 80-digit precision and bisection **in proper time**, without importing either reviewed implementation. Its [saved numerical review](high-precision-inventory-review.json) contains every result.

All **seven finite P-0135 endpoints** agree with the saved inventory results within 1.006×10⁻¹¹ Gyr, comfortably inside the integration check's 10⁻⁸ Gyr tolerance and the displayed five-decimal summaries. For each endpoint, independent feasibility conditions switch truth value across offsets of ±10⁻⁸ Gyr. This checks both disconnected S=1.15 branches rather than assuming a connected inverse interval. The unbounded S=0.8 endpoint is not a finite numerical root and was not assigned a fictitious upper age.

The checker evaluates four direct moment feasibility margins: nonnegative added surviving slow inventory, unit source cap, the Jensen minimum fast inventory, and the maximum fast inventory. It locates the active boundary from these conditions and bisects a small proper-time bracket around each reported endpoint. The starting bracket uses the saved value; hence this verifies each claimed boundary and side transition, not an exhaustive independent search for all possible branches. The prior convex derivation supplies completeness under the stated assumptions.

For 06, a separate derivation finds the smallest possible inventory in the young branch. At normalized ratio r, the zero-source duration solves exp[−(b−a)T]=r. For later young durations, maximum-fast feasibility requires S≥[exp(−aT)−exp(−bT)]/(1−r). Its derivative is positive up to the pivot defined by b exp(−bT)=a exp(−aT), so its minimum over that interval is the closed-duration boundary. This gives the inventory floor without importing 06's direct threshold formula.

For each allowed ratio-error half-width, bisection first solves for that closed duration, then independently solves `0.8×10^epsilon=S_floor`. The threshold comparison is:

| Ratio log10 half-width, dex | Young-exclusion inventory floor | Maximum S log10 half-width, dex |
|---:|---:|---:|
| 0 | 0.9591232725699663 | 0.07878444203099167 |
| 0.01 | 0.9550015541189956 | 0.07691409134023715 |
| 0.05 | 0.9386910467309067 | 0.06943268857721908 |

All three floor values and all three half-width thresholds agree with 06 within 10⁻¹²; the largest half-width discrepancy is 5.524×10⁻¹⁷ dex. Exclusion requires a **strictly smaller** uncertainty bound. Equality admits the boundary solution. The rounded I-0130 statements “below 0.07878” and “below 0.07691” are conservative relative to these exact-model values, not reversed inequalities.

**R2-01-R03.** No endpoint or threshold defect was found at the reported accuracy. This closes the earlier numerical-review gap for the finite endpoints and the three robust-threshold cases, conditional on the mathematical model. It does not validate any instrument precision, real conserved tracer, initial calibration, production cap, yield or proper-time mapping. Decimal arithmetic is high precision, not a formal directed-rounding interval proof; constants are the stipulated decimal half-lives, not newly exact nuclear measurements.

Execution: `python -B analysis/round2/01/high_precision_inventory_review.py` completed in 0.764 s internal runtime with TEMP/TMP from the helper-selected `round2-01` build job. Seven endpoint comparisons/side changes and all three uncertainty-threshold/floor comparisons passed; 101 direct young-branch samples per case also satisfied the independent floor inequality. No new observations or empirical scores were used. All added files remain in 01.
