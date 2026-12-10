# Reproduce

No dependencies besides Node.js (ES2020 or newer). From repository root:

```sh
node analysis/screen.mjs > /tmp/asap-screen.json
```

All 28 assertions executed in the connector's JavaScript runtime on 2026-12-09; Node invocation is a reproducibility command, not an independently executed run. Compare numerical values with [screen.json](../results/screen.json), allowing floating-point roundoff. No external mass data fetched. The tests verify algebra, signs, integration, synthetic inference and model-bound screening, not real nuclear-response accuracy. All input values are dated anchors from S05, S07–S12 and BABE I-0014. 

## Inverse direction

```sh
node analysis/inverse.mjs > /tmp/asap-inverse.json
```

24 assertions executed in the connector's JavaScript runtime. Reproduce [inverse.json](../results/inverse.json); tests cover analytic FLRW age, numerical refinement, calibrated age recovery, renewal, formation bias, production ratio and rate-age nonidentifiability. No real cosmological fit. Synthetic control values are explicitly recorded. The rounded Planck H0 and matter density are inputs, not new estimates. 

## Radial tomography

```sh
node analysis/tomography.mjs > /tmp/asap-tomography.json
``

23 assertions executed in connector JavaScript runtime. See [results](../results/tomography.json). Fixed seed 20261209, synthetic 2000 draws. No external data or actual LTB fit; Node invocation supplied for independent reproduction.

## Consolidation and reproducibility

All three saved research scripts were fetched and re-executed in a JavaScript isolate on 2026-12-09 (I-0005); 75 assertions passed and each serialized JSON exactly matched the corresponding saved result. Node.js instructions below are for reproducibility; no independent Node/CI run was verified here. Use Node.js 20+ with no npm dependencies.

```sh
node tools/check.mjs
node tools/render-figures.mjs --check
```

The checker compares all three analysis outputs against the saved JSON, checks figure regeneration, verifies the demo model snapshot and its pure functions, and checks relative Markdown file links. See [demo validation](../results/demo-validation.json) for the separately executed 19 pure/static and 14 DOM-stub checks, including a fixed horizon integration issue. No real browser layout or deployment test. See [I-0005](../iterations/I-0005.md).

## Fractal-field module (optional Python)

I-0006 imports the original Python scan and exact summary, reproduces all five content hashes, and adds a separate synthetic radial guard. See [reproduction instructions](fractal/README.md) and [manifest](../results/fractal/reproduction.json). Run `python analysis/fractal/verify.py --out output/fractal` after installing its pinned NumPy requirement; run `python analysis/fractal/radial_guard.py` for symmetry counterexamples. These optional Python checks are separate from the existing 75 Node assertions.

## B4-F1 and B4-F2

Run `node analysis/fractal/b4f1.mjs` and `node analysis/fractal/b4f2.mjs` (no npm dependencies). Both saved programs were re-executed from GitHub in a JavaScript isolate and returned exactly the stored JSON. 55+26 software assertions; one prespecified scientific-method performance gate failed in F1, recorded separately from software correctness. `node tools/render-b4f.mjs --check` checks the new result figure. [Benchmark report](../docs/B4F-CENTER-BENCHMARK.md). The optional original Python fractal scan remains separate. The central Node checker now includes B4-F scripts; no full Node/CI run verified for this update. The concurrent B0 import records a pre-existing cross-platform figure check issue.
