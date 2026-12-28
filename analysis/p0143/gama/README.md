GAMA DR4 covariate-only feasibility of the SDSS near-far test (2026-12-28): G2 failed; no GAMA line or metallicity quantity was queried.
Run from the repository root (Python with numpy, pandas, scipy; DATA is a new directory outside the checkout; needs network for query.py):
`python -I -B analysis/p0143/gama/query.py analysis/p0143/gama/queries.json DATA && python -I -B analysis/p0143/gama/count.py DATA`
Portal defect (SQL is cut at a `<` followed by a non-space): `truncation.py DATA` demonstrates it; `replay.py DATA` re-runs the round2/06 queries.
`counts.json`, `replay.json`: aggregates only. `predeclaration.txt`: written before counting. `*.jsonl`: request logs with UTC times and SHA-256.
