# Choosing an observation with a contextual bandit

The B0 pilot asks which extra photometric band is worth measuring for a galaxy when only a quarter of the sample can receive one extra observation. This exploratory SDSS replay compares two tabular policies with the simple rule selected in the original pilot. The test outcomes had already been studied. The exercise measures the value of those decisions on archival galaxies. Independent survey validation remains open. [Original protocol](../asap-b0-pilot/PROTOKOL.md) · [Original results](../asap-b0-pilot/RAPORT.md)

## What goes on each axis

| Array | Axes | Entry |
|---|---|---|
| Galaxy population, 4 × 26 × 25 | Redshift shell × stellar mass (0.25 dex) × D4000 (0.1) | Number of galaxies and mean gas oxygen proxy, stored separately. Empty cells have count zero and missing mean. |
| Acquisition policy with 3 features, 4 × 4 × 4 × 4 | Redshift × colour g−r × apparent magnitude r × action | Expected reduction in squared oxygen prediction error (dex²). |
| Acquisition policy with 4 features, 4 × 4 × 4 × 4 × 4 | Same three features × angular half-light radius in r (arcsec) × action | Same reward and budget, with separate estimates by apparent size. |

The four actions are to skip or reveal one of the bands u, i and z. A band includes its archived photometric uncertainty. The filter named z and the spectroscopic redshift are different input fields. Mass and D4000 characterize the population used to audit the result. The acquisition policy sees only its pre-observation features. The underlying oxygen predictors use the same original inexpensive inputs for both policies, including size.

![Four redshift slices of the galaxy count cube, on shared mass and D4000 axes](../results/bandit/population-cube.png)

The population cube contains 143,414 galaxies in 474 of 2,600 cells. The farthest shell contains 9,069 galaxies, compared with 55,005 in the nearest shell. A white cell is empty in this selected catalogue. Common coverage becomes particularly important when comparing near and far populations. [Population measurement and selection](../iterations/I-0009.md) · [Definition of distortion](RESEARCH-TREE.md)

## Archival comparison

The original pilot fitted predictors to one set of spectroscopic plates. A second set of 25,008 galaxies on 397 plates supplied the quartile cuts and mean reward for each action. For each training galaxy the action reward was the squared error of the base predictor minus the squared error after revealing the band. All three archived bands were available for judging these alternatives. Estimates use 32 equivalent observations of shrinkage toward the global band mean (3 features) or the corresponding three-feature cell (4 features). The 3-feature table had one of 64 cells with fewer than 32 training galaxies. The 4-feature table had 56 of 256 such cells.

The original validation plates selected the reference rule of observing band i for the bluest quarter by g−r. Both tables rank each galaxy by its best predicted band gain and spend the same integer budget. Ties across galaxies for the tables use a fixed random ordering. Each extra band has unit cost. The reward and the allocation model assume a single extra band per galaxy. The exposed band values and oxygen targets play no role in the allocation decision. [Original predictors, split and paired bootstrap](../asap-b0-pilot/analysis.py) · [Contextual bandit formulation](https://arxiv.org/abs/1003.0146)

| Policy | Oxygen RMSE, 0.02 < z < 0.12 (dex) | Oxygen RMSE, 0.12 ≤ z < 0.22 (dex) | Reconstructed D on matched test objects (dex) |
|---|---:|---:|---:|
| Simple rule | 0.043587 | 0.039455 | +0.12230 |
| 3-feature table | 0.043717 | 0.039441 | +0.12195 |
| 4-feature table | 0.043665 | 0.039508 | +0.12182 |

The main test used 24,315 galaxies on 388 held-out plates, with 6,078 bands acquired per strategy. Relative to the simple rule, the 3-feature table reduced mean squared error by −0.60% (95% interval −1.09% to −0.09%) and the 4-feature table by −0.36% (−0.89% to +0.14%). Adding size to the 3-feature table gave +0.24% (−0.15% to +0.63%). Positive percentages indicate lower error. The intervals use 2,000 paired resamples of plates. The higher-redshift comparison used 933 bands for 3,735 galaxies on 377 plates from the same held-out split. All these redshifts enter the highest policy bin. The 4-feature gain over 3 features there was −0.34% (−1.05% to +0.33%). The earlier pilot's continuous adaptive policy also had an inconclusive advantage over the simple rule in the main test, +0.34% (−0.17% to +0.82%). [Original numerical result](../asap-b0-pilot/wyniki.json) · [Tabular replay](../results/bandit/replay.json)

We also reconstructed selection distortion, D = catalogue contrast − standardized contrast. Each contrast subtracts the mean oxygen proxy in the near redshift shell from that in the far shell. We kept the original 13 common mass/D4000 classes and pooled reference weights. On the 28,009 test galaxies in both analyses, the spectroscopic oxygen proxy gave **D = +0.13755 dex**. Replacing the oxygen proxy with each policy's predictions, including the base predictions for skipped galaxies, yielded the final column above. All three underestimated D by about 0.015 dex. These are descriptive paired point estimates on the eligible subset across all four shells. The larger original catalogue gave +0.13605 dex. This comparison quantifies reconstruction error under the chosen population definition. [Estimator, reference weights and uncertainties for the original catalogue](RESEARCH-TREE.md)

## Next test for the science objective

1. Define the quantity to recover in advance. Start with D, or compare the standardized oxygen contrasts for group and isolated galaxies when an independent catalogue with membership and completeness is available. Preserve a randomly observed control sample with recorded nonzero observation probabilities across target populations.
2. Construct a sequential state from available bands, their errors, coverage of the relevant population cells and the remaining observing time. Choose an object and band or stop. Reveal the archived measurement, update the uncertainty estimate and repeat. If direction on the sky becomes a feature, keep the survey footprint, local depth and calibration in the validation design.
3. Score the policy by how accurately it recovers the reference D at a fixed exposure budget. For a retrospective training episode with known reference, the reward can be the decrease in squared error of the estimated D per step, with an explicit cost if exposure times differ. During observation use expected gain conditional on measurements already available. Reserve independent plates or a second survey for scoring, test interval coverage, and compare with stratified random allocation and the simple rule. A smaller absolute D is not the objective.

## Reproduce

From the repository root, use a cache directory outside the checkout. The first run verifies both source FITS parts, trains the original predictors and writes per-object predictions. The second reads those and the committed SDSS population archive. The default destination is `results/bandit`. The two commands can use the same cache as the original pilot.

```sh
python -m pip install -r asap-b0-pilot/requirements.txt
python -B asap-b0-pilot/analysis.py --cache ../asap-b0-cache --out ../asap-b0-cache/b0-replay.json
python -B analysis/bandit-tensor.py --predictions ../asap-b0-cache/predictions.npz
```

The array archive stores `population_count`, `population_mean_oxygen`, bin coordinates, `n_3D`, `n_4D`, `Q_3D`, `Q_4D` and the policy quartile cuts. The JSON gives feature and action order, all results, uncertainty intervals and realized band counts. [Analysis script](../analysis/bandit-tensor.py) · [Arrays](../results/bandit/tensors.npz) · [Numerical results](../results/bandit/replay.json)

On 2026-12-10 a fresh cache containing just the two checksum-verified FITS inputs reproduced the upstream predictions and the downstream products. The predictor run took 17.5 s and the table and figure run took about 5 s. All ten saved arrays, the parsed JSON and the rendered PNG agreed between runs. On Windows, `node tools/check.mjs` passed the 156 numerical assertions and stopped at a pre-existing generated SVG difference. A disposable LF checkout stopped at `06-inverse-time.svg`; after regenerating its figures the complete checker passed there.
