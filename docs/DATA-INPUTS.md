# Research inputs

The analysis scripts read about 29.7 GB of inputs from `.git/asap-session-inputs`. Git does not track that directory, so it is described by [the input manifest](../research/inputs-manifest.json): path, size, SHA-256, retrieval route, referencing scripts and licence status for each of 2108 files.

## Fetch and verify

Python 3, standard library only. Run from the root of the main checkout; in a linked worktree `.git` is a file, so give another target directory.

```sh
python -B tools/fetch-inputs.py .git/asap-session-inputs --list-groups
python -B tools/fetch-inputs.py .git/asap-session-inputs --dry-run
python -B tools/fetch-inputs.py .git/asap-session-inputs --group manga
python -B tools/verify-inputs.py .git/asap-session-inputs
```

[The fetch script](../tools/fetch-inputs.py) resumes partial downloads, gives a file its final name only when its SHA-256 matches, and never overwrites an existing file that differs. [The verify script](../tools/verify-inputs.py) only reads. The full set is large; select groups.

## Coverage

| Retrieval | Files | Meaning |
| --- | ---: | --- |
| `http`, `repository`, `zip-member` | 434 | automatic (about 28.7 GB) |
| `http`, query not byte-stable | 3 | listed, not fetched: the live query no longer returns the same bytes |
| `script` | 76 | Gaia query batches: `analysis/gaia-rvs-chemical-tag.py --fetch` |
| `extract` | 6 | particle-ID arrays extracted from CAMELS snapshots |
| `local` | 47 | locally produced text, tables and records; not downloadable |
| `manual` | 21 | export by hand, or no route recorded |
| `pip` | 1521 | `python-deps` |

`python-deps` was built with CPython 3.14 on 64-bit Windows:

```sh
python -m pip install --target .git/asap-session-inputs/python-deps h5py==3.16.0 numpy==2.5.5
```

A reinstall is not byte-identical, so the verify script skips it unless `--all` is given.

## What was tested (2026-12-28)

`retrieval.check` in the manifest records the evidence for each `http` URL:

- `sha256-verified` (191): downloaded or range-read and identical.
- `size-and-edge-bytes` (135): length equal; first and last 64 KiB identical. Includes all 40 CAMELS SIMBA files.
- `verified-by-size` (5): length equal only.
- `query-not-byte-stable` (3): a live catalogue query whose output no longer has the same bytes; the fetch script lists them and does not fetch them.
- `live-not-verified` (1): a live archive query that reports no length.

A real fetch of 41 sampled entries covering every source host verified 40; the exception was one of the three queries above, which the script then skipped by design after this test. The full set has not been fetched.

The CAMELS SIMBA addresses follow the public CAMELS directory layout; earlier records held only relative paths. One recorded address (APOKASC-3 table4) returned HTTP 404.

## Limits

- 129 of 587 files outside `python-deps` had no digest elsewhere in the repository. For those, the manifest digest is the first recorded one: it describes the local copy, not an upstream release.
- Server contents can change. A SHA-256 mismatch means the file is not the one used here; do not update the manifest to silence it.
- `jades-dr4-goods-s.fits` looks like an incomplete download, and no script names it.
- A second copy of the inputs exists on the original machine. It is not an off-site backup.

## Licences

Most entries are `unverified`: public access is not permission to redistribute. Do not commit or republish third-party data. Exceptions are recorded in `licence_status`; the sMILES archive is declared non-commercial (CC BY-NC 4.0).

## Licence check (2026-12-28)

Terms were read for the main third-party sources; see [the table](DATA-LICENCES.md). Redistribution grants were found for SDSS (public domain), DESI (CC BY 4.0), Gaia and sMILES (non-commercial only), aMIST (CC BY 4.0), CALIFA DR3 (with conditions), NebulaBayes, numpy and h5py, among others listed there. Where no grant was found, keep treating the data as unverified and do not republish it. The manifest entry for `jades-dr4-combined.fits` claimed a CC BY 4.0 file header that is not there; it was corrected.
