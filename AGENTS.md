# Working in ASAP

Read README, HYPOTHESIS, ROADMAP, sources and the last iteration before changing anything. Use English in repository records. Do not silently adopt new hypotheses or change status to make results look positive.

This is a lightweight record-oriented bootstrap inspired by clickbytes/research-boilerplate, not a copy of its generated build/release tooling. Do not claim compatibility with that tooling or tag a release before migration. Preserve the initial protocol and history. New predictions must be committed separately before their results; label prior knowledge and exploratory screens. Record one immutable statement per claim, evidence with reading level, status, units, uncertainty, source lineage, and a falsifier. Update status via a dated note; do not delete failed hypotheses. New IDs are unique. Link all computations and data provenance. Separate observations, derived statements, model-dependent calculations, and open conjectures.

Rules: distinguish epoch t_U, proper time tau, preparation age a, and local history; only dimensionless variations are observable; distinguish energetic permission, actual decay width, and population abundance; missing data is not stability. Separate neutral atomic and bare nuclear masses, charge states, excitation energies and selection rules. Never tune on the held-out validation set. Correlated observations count once unless covariance is modeled. Do not export third-party datasets without verified license. Use synthetic data for controls and label it.

Before pushing: execute the analysis tests where possible, record actual commands and runtime, report failures and missing data, verify the remote commit. No fabricated preregistration, measurements, or claims of independent validation. No changes to sibling projects without explicit authorization.

## Consolidated programme

Read [master](docs/MASTER-RESEARCH.md), [negative results](docs/NEGATIVE-RESULTS.md), [observation protocol](docs/OBSERVATION-PROTOCOL.md) and [handoff](docs/AGENT-HANDOFF.md) as the current navigation. H0–H5 are distinct: do not infer a center from an age dipole alone, a physical boundary from a horizon, or an intrinsic clock from a changing mean population age. Run `node tools/check.mjs` for saved numeric results and generated SVGs; update the state manifest and record actual checks. The demo is an illustrative, local HTML tool and must remain prominently labeled synthetic/conditional. No external empirical result may be inferred from it.

## Sibling references

Use [SUBMODULES.md](docs/SUBMODULES.md) and `research/submodules.json`; the 16 gitlinks are pinned read-only research references. Initialize direct submodules without recursion by default. Do not move pins automatically or edit/push upstreams. Verify license and API compatibility before reuse; parent-specific nested pins are authoritative for that parent. Keep pin registry and Git index synchronized (`node tools/check-submodules.mjs`).

## Primary research postulate P0

Read [redshift-conditioned matter evolution](docs/REDSHIFT-MATTER-EVOLUTION.md). Treat redshift as a model-dependent emission-epoch prior and predict population distributions conditional on environment, formation and observations. B0 compares fair held-out baselines using standard physics. Do not conflate element enrichment with individual atom age or changing nuclear laws.

## P0-M variable registry

Use [the multidimensional parameter catalogue](docs/MATTER-EVOLUTION-PARAMETERS.md) and `research/parameter-catalog.json`. Separate quantities by inferential role, retain units, provenance and covariance, never expose target-derived inputs to validation, and do not claim a minimal predictive parameter set before preregistered held-out testing. Keep variable additions justified by physical relevance and measurable predictive gain. No source or submodule changes without review.

## P0-F / H6 multiscale discipline

Read [FRACTAL-FIELD](docs/FRACTAL-FIELD.md). Retain the original 57-family registry and nine linked descriptor families separately. Distinguish k variables, n spatial dimensions, enclosed-mass D_M and tracer D_q. The original bounded scan is historical, not preregistered; preserve its source and summary byte-for-byte. Require null and nonradial controls, multi-patch consistency, correct light cone, provenance and independent observations before a geometry claim. Use `analysis/fractal/verify.py` and `radial_guard.py` for this optional module. No inferred new law, center or exterior from scale identities.

## B4-F frozen mock results

P-0004/P-0005 pre-result protocols and I-0007/I-0008 records are historical; never retune their thresholds after seeing results. Reproduce `node analysis/fractal/b4f1.mjs` and `node analysis/fractal/b4f2.mjs`. Software assertions passing does not erase the failed sensitivity gate or identical shared formation observations. B4-F3 needs an independent geometry-sensitive physical forward model and realistic nuisance; B0 remains primary. No submodule changes without review.
