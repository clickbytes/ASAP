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
