# Reproduce the fractal-field scan

The original source is imported byte-for-byte; see [I-0006](../../iterations/I-0006.md), [summary](../../results/fractal/summary.json) and [checksum manifest](../../results/fractal/reproduction.json).

From ASAP's root (Linux/macOS or a Linux environment; the original scan uses /dev/null when --permutations is omitted, so always use the commands below for portability):

```sh
python -m pip install -r analysis/fractal/requirements.txt
python analysis/fractal/verify.py --out output/fractal
python analysis/fractal/radial_guard.py
```

The verify command runs the original scan with --permutations and compares the SHA-256 of all outputs to the supplied archive's content; with --verify-only it checks existing generated files. The archive was reproduced locally under Python 3.13.5 / NumPy 2.3.5 on 2026-12-10 in 6.508 seconds (wall time; not a speed guarantee). All five content hashes matched. The compressed tables contain timestamp-dependent GZIP headers, so hashes compare decompressed bytes. Different Python/NumPy/platform versions may change floating-point formatting/roundoff; strict mismatch must be investigated, not silently ignored.

Generated tables: ordered_permutations.tsv.gz (773,520 rows), dimensionless_products.tsv.gz (40,290), subset_summary.tsv (9,724), radial_inverse.tsv (2,800), plus summary.json. These four tables and original ZIP are generated/untracked artifacts, not checked into Git; the exact summary and checksum manifest are tracked. Put generated outputs outside tracked paths and do not commit them accidentally. The original script is unchanged. The guard emits the full synthetic diagnostic cases to stdout; its [summary](../../results/fractal/guard-summary.json) records the local run. These tools do not require initialized submodules and are not an observational pipeline.

The existing Node.js checker remains unchanged and independent of this optional Python dependency; use the commands here for this module. No arbitrary functions or full 57-family combinatorial scan are implied.

## Additional common-center benchmark

The new dependency-free JS scripts are `node analysis/fractal/b4f1.mjs` and `node analysis/fractal/b4f2.mjs` from ASAP root; compare [B4-F1 JSON](../../results/fractal/b4f1.json) and [B4-F2 JSON](../../results/fractal/b4f2.json). Both use separate pre-result protocols and fixed seeds. Exact saved JSON re-execution in a JS isolate; 81 software assertions. See [benchmark report](../../docs/B4F-CENTER-BENCHMARK.md) for negative result, paired formation degeneracy, ideal correction and limitations. Original Python scan source/checksums are unchanged. The central Node checker now also includes these two dependency-free JS benchmarks, not the optional Python module.
