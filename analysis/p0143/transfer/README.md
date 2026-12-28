# Transfer estimator and power (designed, not registered)

`estimator.py` takes a table (`z, d4000, logmass, oxygen, block`) and returns the three-way decision for the
far-minus-near contrast with SDSS reference weights. `python -B analysis/p0143/transfer/power.py` recomputes
`power_table.csv` from the committed SDSS replay ZIP (development data, simulated sample sizes).
`power_at_a2_counts.csv` uses the GAMA covariate counts of [I-0134](../../../iterations/I-0134.md). [power_at_counts.py](power_at_counts.py) rewrites it from [the saved expected counts](expected_counts.json).

The minimum count per class and shell was lowered to 2 after the GAMA counts were seen. Any future use must
declare that relaxation. No protocol was frozen and no GAMA outcome was read.
