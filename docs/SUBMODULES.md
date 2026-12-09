# Pinned sibling repositories

Snapshot 2026-12-09. ASAP now references all 13 projects identified in its research documents plus NOVA, quasars and time-matters-paradox-studies discovered in their upstream submodule declarations. These are **actual Git submodules** (mode 160000), not copied source trees. The pins are commits resolved from the upstream default-branch refs on this date; `master` for SEED, `main` for all others. They are reproducible reference snapshots, not jointly tested APIs. The earlier evidence audit records historical blob hashes separately; pinning a newer commit is not a new verification of a scientific claim.

## Direct submodule registry

| Project (pinned tree) | Checkout path | Commit (short) | Role | Proposed responsibility |
|---|---|---|---|---|
| [NICEIL](https://github.com/clickbytes/NICEIL/tree/9c36a171e9bdcb4d3d167e66fa99bc1882358a37) | `related/NICEIL` | `9c36a171e9bd` | core | Nuclear states, separation energies and stability atlas. |
| [BABE](https://github.com/clickbytes/BABE/tree/c7fbd185ea1dc4324cb06d5c03e0fba32f8f488a) | `related/BABE` | `c7fbd185ea1d` | core | Formation, reaction and reset histories; conservation-constrained populations. |
| [SEED](https://github.com/clickbytes/SEED/tree/69425004d1baec92c87928e0598b3451e6bcff36) | `related/SEED` | `69425004d1ba` | core | Dimensionless parameter basis and independent prediction methodology. |
| [SPECIAL-THEORY-OF-OBJECTIVITY](https://github.com/clickbytes/SPECIAL-THEORY-OF-OBJECTIVITY/tree/c9946cb371c8ea8a7d79e251bcbbe72737149b00) | `related/SPECIAL-THEORY-OF-OBJECTIVITY` | `c9946cb371c8` | core | O6 scale-ratio candidate and invariant clock comparisons; not confirmation. |
| [MATTER](https://github.com/clickbytes/MATTER/tree/4c7fbd0b5ddc7f50d860aff07a456f9bc0b302e7) | `related/MATTER` | `4c7fbd0b5ddc` | core | Provenance, state/context representation and evidence lineage. |
| [time-matters](https://github.com/clickbytes/time-matters/tree/d5a13735bbb0a6959e480645c4eba931214e0908) | `related/time-matters` | `d5a13735bbb0` | core | Proper time, relational clocks and distinction between physical effects and conventions. |
| [mass-confusion](https://github.com/clickbytes/mass-confusion/tree/02534cb51fda9150e8c7dae99a30a82f09aadac7) | `related/mass-confusion` | `02534cb51fda` | core | Composition-dependent scale hypotheses and neutron-lifetime controls. |
| [GERG](https://github.com/clickbytes/GERG/tree/fb958865da5adeff6cd497fa44f8e31014bd3939) | `related/GERG` | `fb958865da5a` | core | Observational windows, selection and reconstruction methodology for CMAT. |
| [half-life-3](https://github.com/clickbytes/half-life-3/tree/dfb5cec41d9df2a896a1897455ca6dd6311a4dd8) | `related/half-life-3` | `dfb5cec41d9d` | support | Radiocarbon and cross-chronometer calibration controls. |
| [fate-of-carbon](https://github.com/clickbytes/fate-of-carbon/tree/112cec555a2523753485e613dda26c601eee5651) | `related/fate-of-carbon` | `112cec555a25` | support | Material provenance and carbon history; downstream use of validated bounds. |
| [FORMULA-OF-LIFE](https://github.com/clickbytes/FORMULA-OF-LIFE/tree/64dd4c2d0060d805ebf972fc33d00fb9c9e2c168) | `related/FORMULA-OF-LIFE` | `64dd4c2d0060` | support | Population balance and renewal analogies; not a nuclear or cosmological prediction. |
| [dessert](https://github.com/clickbytes/dessert/tree/531ad8e064572b3763bff2b9efa262b9f31e762a) | `related/dessert` | `531ad8e06457` | support | High-energy threshold/matching context for SEED; no temporal drift inferred. |
| [time-will-tell](https://github.com/clickbytes/time-will-tell/tree/20898983deef264bc65042683a1efd1ddfb96b86) | `related/time-will-tell` | `20898983deef` | reference | Historical alternative project; ASAP remains the owner-selected destination. |
| [NOVA](https://github.com/clickbytes/NOVA/tree/bbbd836535425d0eae35e9b9288137d500b7ef91) | `related/NOVA` | `bbbd83653542` | transitive-reference | MATTER's underlying relational machine; ASAP does not implement a separate VM. |
| [quasars](https://github.com/clickbytes/quasars/tree/85e8605fa86dcecd07a6855603e6f53f1fa83f8e) | `related/quasars` | `85e8605fa86d` | transitive-reference | Astrophysical context referenced by time-matters and Objectivity; not a calibrated alpha-absorption dataset. |
| [time-matters-paradox-studies](https://github.com/clickbytes/time-matters-paradox-studies/tree/4fc33a7f4332376b82e36e2fd82d855c9dd0b64c) | `related/time-matters-paradox-studies` | `4fc33a7f4332` | transitive-reference | Timing-reference and paradox controls referenced by time-matters. |

The full 40-character commit IDs, URLs and purposes are recorded in [research/submodules.json](../research/submodules.json) and [.gitmodules](../.gitmodules); the Git tree is authoritative for gitlink SHAs. Core = direct scientific reference; support = auxiliary/downstream; reference = historical only; transitive-reference = independently pinned access to a project already referenced by a sibling.

## Checkout and update

```sh
git clone https://github.com/clickbytes/ASAP.git
cd ASAP
git submodule sync
git submodule update --init --checkout
git submodule status
node tools/check-submodules.mjs
```

For an existing clone, pull the current main before running the commands from sync onward. Initialize **without --recursive** by default. Objectivity references time-matters, SEED, dessert, mass-confusion and quasars; time-matters references Objectivity, SEED, dessert, mass-confusion, quasars and time-matters-paradox-studies. MATTER references NOVA; dessert references SEED. These are repository-level cross-references, not a claim of a cycle at identical commit SHAs. A recursive checkout can expand multiple historical versions of the same repo; the direct snapshots here make that unnecessary for ordinary reading. If a particular upstream build needs its own nested pins, initialize that specific nested dependency using its parent's recorded commit and instructions. Do not silently substitute ASAP's direct NOVA or SEED pin for an upstream project's own nested pin.

The existing ASAP numerical analyses and demonstrator run without initialized submodules. Submodule checkout or pin updates do not establish ABI/API compatibility, independent scientific replication or licensing rights. Do not execute unfamiliar upstream scripts automatically. Review licenses and dataset terms before actual reuse; upstream code and datasets retain their own terms. To update a pin, explicitly review the upstream diff and commit, update the gitlink and registry together, rerun validation and record what changed. Do not use blanket `git submodule update --remote` as a scientific release procedure. Never edit or push sibling repositories as part of this repository without explicit authorization.
