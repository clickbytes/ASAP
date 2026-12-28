# Retained role overlap: a metadata-only follow-up to P-0131

2026-12-28 · Exploratory support characterization on the original 79,572 retained rows. No oxygen, emission-line or outcome-result field is read. No new score or scientific inclusion rule is proposed. The [script](role-support.py) uses the independent metadata-only roster implementation with its score flag absent; native linkage and original roster checks run before summarization. [Aggregate](role-support.json).

**R2-03-SUP01:** 9,182 provisional multirow catalogue groups contribute retained targets. Of these, 1,092 have both reference and other roles, 1,713 have only a reference, and 6,377 have only others. A reference is the original NYU row equaling the unmodified column-11 label; this is not a validated physical central. The 1,092 both-role groups contain 1,136 other rows. Falsifier: a corrected original-row mapping or same-input roster replay changes these counts. These are exact catalogue counts, with no sampling interval or claim of population completeness.

**R2-03-SUP02:** 182 both-role groups contain an other row in the reference's original quarter-dex mass bin; 183 other rows meet that descriptive condition. Only 32 groups contain an other row in the same complete original stratum as their reference, with 32 such other rows. The stratum jointly bins shell, redshift, log mass, D4000 and angular radius. These are coarse-bin overlap diagnostics, not matched physical profiles or a newly selected comparison. Mass-bin equality is necessary but insufficient for full-stratum equality. Falsifier: an indexing or bin-identity error changes these counts.

| Original shell | Reference rows | Other rows | Groups with both roles within shell | Both with shared mass bin | Both with shared full stratum |
|---|---:|---:|---:|---:|---:|
| 1 | 1,154 | 3,850 | 560 | 72 | 15 |
| 2 | 1,273 | 3,580 | 444 | 89 | 15 |
| 3 | 349 | 1,110 | 78 | 20 | 2 |
| 4 | 29 | 123 | 4 | 1 | 0 |

Global both-role support includes categories on opposite sides of shell boundaries; consequently it need not equal the sum of within-shell both-role counts. Groups must remain whole in uncertainty calculations. The other-only majority means the role coefficients in the original retained roster are substantially comparisons across groups, rather than a paired within-host comparison.

**R2-03-SUP03:** among both-role groups, first average the other covariates within each group, subtract that group's reference, then weight groups equally. Mean other-minus-reference differences are −0.40969 dex in log stellar mass, −0.04999 in D4000, −0.24989 in log2 angular radius and −3.385e-6 in redshift. The corresponding medians are −0.37489 dex, −0.05005, −0.22879 and −4.314e-6. Full 5th/50th/95th percentile vectors are saved. These measurements show covariate sorting in the observed conditional sample. They do not measure an outcome bias or prove that covariates explain a role association.

Read this support together with the inherited quality, aperture and completeness limits. The B0 star-forming/line-quality selection can omit a catalogue reference while retaining companions, and the clean-neighbour rule also removes whole groups with missing historical spectra or corrected members. A reference missing from this roster is not an absent galaxy. Halo membership, true physical central status, unobserved companions and mass-dependent selection remain uncertain. Exact same-stratum pairing is available in only 32 groups; using it for a new scientific comparison would materially change the population and requires its own prospective support/precision decision before any outcome access.

Reproduce with `python -B analysis/round2/03/role-support.py $build.TOOLCHAIN_DIR`, after running the build helper and assigning its TEMP/TMP to the interpreter. The first metadata pass took 33.922 s. The final pass, explicitly requiring both categories within each reported shell rather than projecting global both-role flags into every shell, passed in 30.527 s. Raw rows and identifiers remain in memory; no local identifiers are transmitted and no third-party rows are exported. Source review confirms that the called metadata branch does not execute its optional outcome loader. This is support analysis, not independent validation or a change to any prior prediction.
