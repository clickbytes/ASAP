#!/usr/bin/env node
// Exploratory, synthetic-only paired degradation diagnostic.
// It tests whether resolving joint age/chemistry structure separates a true
// analogue from a hard negative with identical one-dimensional marginals,
// and whether a low-dimensional integrated spectrum erases that distinction.

const SETTINGS = Object.freeze({
  seed: 20261228,
  replicates: 300,
  starsPerPopulation: 256,
  resolvedCompleteness: 0.85,
  resolvedMeasurementSigma: [0.35, 0.04, 0.025], // Gyr, dex, dex
  distantApertureContamination: 0.15,
  distantIndexNoiseSigma: 0.012,
  bootstrapReplicates: 10000,
});

const FEATURE_NAMES = ["age_gyr", "feh_dex", "mgfe_dex"];
const FEATURE_SCALE = [6, 0.6, 0.3];
const INTRINSIC_SIGMA = [0.75, 0.07, 0.035];
const MODES = Object.freeze({
  young: [3.0, 0.15, 0.02],
  old: [9.0, -0.45, 0.30],
});
const CHANNELS = Object.freeze([
  [1.0, 0.0, 0.0],
  [0.0, 1.0, 0.0],
  [0.0, 0.0, 1.0],
  [0.7, 0.3, 0.0],
  [0.0, 0.4, 0.6],
]);

function makeRng(seed) {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let value = state;
    value = Math.imul(value ^ (value >>> 15), value | 1);
    value ^= value + Math.imul(value ^ (value >>> 7), value | 61);
    return ((value ^ (value >>> 14)) >>> 0) / 4294967296;
  };
}

function normal(rng) {
  let u = 0;
  let v = 0;
  while (u === 0) u = rng();
  while (v === 0) v = rng();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}

function makeStar(mode, rng) {
  const mean = MODES[mode];
  return mean.map((value, dimension) => value + INTRINSIC_SIGMA[dimension] * normal(rng));
}

function drawPopulation(rng) {
  const count = SETTINGS.starsPerPopulation;
  const half = count / 2;
  const population = [];
  for (let i = 0; i < half; i += 1) population.push(makeStar("young", rng));
  for (let i = 0; i < half; i += 1) population.push(makeStar("old", rng));
  return population;
}

function drawMatchedPair(rng) {
  const half = SETTINGS.starsPerPopulation / 2;
  const youngAge = [];
  const oldAge = [];
  const richFeh = [];
  const poorFeh = [];
  const lowMg = [];
  const highMg = [];
  for (let i = 0; i < half; i += 1) {
    youngAge.push(MODES.young[0] + INTRINSIC_SIGMA[0] * normal(rng));
    oldAge.push(MODES.old[0] + INTRINSIC_SIGMA[0] * normal(rng));
    richFeh.push(MODES.young[1] + INTRINSIC_SIGMA[1] * normal(rng));
    poorFeh.push(MODES.old[1] + INTRINSIC_SIGMA[1] * normal(rng));
    lowMg.push(MODES.young[2] + INTRINSIC_SIGMA[2] * normal(rng));
    highMg.push(MODES.old[2] + INTRINSIC_SIGMA[2] * normal(rng));
  }

  const analogue = [];
  const hardNegative = [];
  for (let i = 0; i < half; i += 1) {
    analogue.push([youngAge[i], richFeh[i], lowMg[i]]);
    analogue.push([oldAge[i], poorFeh[i], highMg[i]]);
    hardNegative.push([youngAge[i], richFeh[i], highMg[i]]);
    hardNegative.push([oldAge[i], poorFeh[i], lowMg[i]]);
  }
  return { analogue, hardNegative };
}

function assertSameMarginals(left, right) {
  for (let dimension = 0; dimension < FEATURE_NAMES.length; dimension += 1) {
    const a = left.map((row) => row[dimension]).sort((x, y) => x - y);
    const b = right.map((row) => row[dimension]).sort((x, y) => x - y);
    for (let i = 0; i < a.length; i += 1) {
      if (a[i] !== b[i]) throw new Error(`Matched-pair marginal invariant failed for ${FEATURE_NAMES[dimension]}`);
    }
  }
}

function resolvedObserve(population, rng) {
  const selected = [];
  for (const star of population) {
    if (rng() >= SETTINGS.resolvedCompleteness) continue;
    selected.push(star.map((value, dimension) => value + SETTINGS.resolvedMeasurementSigma[dimension] * normal(rng)));
  }
  return selected;
}

function summary(population, dimensions) {
  const count = population.length;
  const means = dimensions.map((dimension) => population.reduce((sum, row) => sum + row[dimension], 0) / count);
  const covariance = dimensions.map((dimensionA, indexA) => dimensions.slice(indexA).map((dimensionB) => {
    let sum = 0;
    for (const row of population) sum += (row[dimensionA] - means[indexA]) * (row[dimensionB] - means[dimensions.indexOf(dimensionB)]);
    return sum / (count - 1);
  }));
  return { means, covariance };
}

function distributionScore(reference, candidate, dimensions) {
  const ref = summary(reference, dimensions);
  const value = summary(candidate, dimensions);
  let score = 0;
  for (let i = 0; i < dimensions.length; i += 1) {
    const scaleA = FEATURE_SCALE[dimensions[i]];
    const meanDelta = (ref.means[i] - value.means[i]) / scaleA;
    score += meanDelta * meanDelta;
    for (let j = i; j < dimensions.length; j += 1) {
      const scaleB = FEATURE_SCALE[dimensions[j]];
      const covarianceDelta = (ref.covariance[i][j - i] - value.covariance[i][j - i]) / (scaleA * scaleB);
      score += covarianceDelta * covarianceDelta;
    }
  }
  return score;
}

function meanFeatures(population) {
  return FEATURE_NAMES.map((_, dimension) => population.reduce((sum, row) => sum + row[dimension], 0) / population.length);
}

function spectrum(population, background, rng) {
  const sourceMean = meanFeatures(population).map((value, dimension) => value / FEATURE_SCALE[dimension]);
  const backgroundMean = meanFeatures(background).map((value, dimension) => value / FEATURE_SCALE[dimension]);
  const contamination = SETTINGS.distantApertureContamination;
  const mixedMean = sourceMean.map((value, dimension) => (1 - contamination) * value + contamination * backgroundMean[dimension]);
  return CHANNELS.map((channel) => {
    const noiseless = channel.reduce((sum, weight, dimension) => sum + weight * mixedMean[dimension], 0);
    return noiseless + SETTINGS.distantIndexNoiseSigma * normal(rng);
  });
}

function squaredDistance(left, right) {
  return left.reduce((sum, value, index) => sum + (value - right[index]) ** 2, 0);
}

function hardNegativeWin(analogueScore, hardNegativeScore) {
  if (hardNegativeScore < analogueScore) return 1;
  if (hardNegativeScore === analogueScore) return 0.5;
  return 0;
}

function mean(values) {
  return values.reduce((sum, value) => sum + value, 0) / values.length;
}

function quantile(sortedValues, probability) {
  const position = (sortedValues.length - 1) * probability;
  const lower = Math.floor(position);
  const upper = Math.ceil(position);
  if (lower === upper) return sortedValues[lower];
  const fraction = position - lower;
  return sortedValues[lower] * (1 - fraction) + sortedValues[upper] * fraction;
}

function bootstrapInterval(values, rng) {
  const bootstrapMeans = [];
  for (let iteration = 0; iteration < SETTINGS.bootstrapReplicates; iteration += 1) {
    let total = 0;
    for (let i = 0; i < values.length; i += 1) total += values[Math.floor(rng() * values.length)];
    bootstrapMeans.push(total / values.length);
  }
  bootstrapMeans.sort((a, b) => a - b);
  return [quantile(bootstrapMeans, 0.025), quantile(bootstrapMeans, 0.975)];
}

function wilsonInterval(values) {
  if (values.some((value) => value !== 0 && value !== 1)) return null;
  const successes = values.reduce((sum, value) => sum + value, 0);
  const count = values.length;
  const z = 1.959963984540054;
  const z2 = z * z;
  const denominator = 1 + z2 / count;
  const center = (successes / count + z2 / (2 * count)) / denominator;
  const halfWidth = z * Math.sqrt((successes / count) * (1 - successes / count) / count + z2 / (4 * count * count)) / denominator;
  return [center - halfWidth, center + halfWidth];
}

function metric(values, bootstrapRng) {
  const wilson = wilsonInterval(values);
  const interval = wilson ?? bootstrapInterval(values, bootstrapRng);
  return {
    hard_negative_top1_share: Number(mean(values).toFixed(4)),
    paired_replicates: values.length,
    interval_method: wilson ? "Wilson score interval across replicate-level binary outcomes" : "percentile bootstrap across replicate units (fractional ties)",
    interval_95: interval.map((value) => Number(value.toFixed(4))),
  };
}

const rng = makeRng(SETTINGS.seed);
const resolvedAgeOnly = [];
const resolvedFehOnly = [];
const resolvedJoint = [];
const distantIntegrated = [];
const selectedCounts = { reference: [], analogue: [], hard_negative: [] };

for (let replicate = 0; replicate < SETTINGS.replicates; replicate += 1) {
  const referenceLatent = drawPopulation(rng);
  const pair = drawMatchedPair(rng);
  assertSameMarginals(pair.analogue, pair.hardNegative);

  const referenceResolved = resolvedObserve(referenceLatent, rng);
  const analogueResolved = resolvedObserve(pair.analogue, rng);
  const hardResolved = resolvedObserve(pair.hardNegative, rng);
  selectedCounts.reference.push(referenceResolved.length);
  selectedCounts.analogue.push(analogueResolved.length);
  selectedCounts.hard_negative.push(hardResolved.length);

  const ageAnalogue = distributionScore(referenceResolved, analogueResolved, [0]);
  const ageHard = distributionScore(referenceResolved, hardResolved, [0]);
  const fehAnalogue = distributionScore(referenceResolved, analogueResolved, [1]);
  const fehHard = distributionScore(referenceResolved, hardResolved, [1]);
  const jointAnalogue = distributionScore(referenceResolved, analogueResolved, [0, 1, 2]);
  const jointHard = distributionScore(referenceResolved, hardResolved, [0, 1, 2]);
  resolvedAgeOnly.push(hardNegativeWin(ageAnalogue, ageHard));
  resolvedFehOnly.push(hardNegativeWin(fehAnalogue, fehHard));
  resolvedJoint.push(hardNegativeWin(jointAnalogue, jointHard));

  const background = drawPopulation(rng);
  const referenceSpectrum = spectrum(referenceLatent, background, rng);
  const analogueSpectrum = spectrum(pair.analogue, background, rng);
  const hardSpectrum = spectrum(pair.hardNegative, background, rng);
  distantIntegrated.push(hardNegativeWin(
    squaredDistance(referenceSpectrum, analogueSpectrum),
    squaredDistance(referenceSpectrum, hardSpectrum),
  ));
}

const degradationDelta = distantIntegrated.map((value, index) => value - resolvedJoint[index]);
const bootstrapRng = makeRng((SETTINGS.seed ^ 0xa5a5a5a5) >>> 0);
const results = {
  title: "Synthetic paired age/chemistry fingerprint degradation diagnostic",
  status: "exploratory synthetic control; no empirical outcome evaluated",
  question: "Does a hard negative with the same age, [Fe/H], and [Mg/Fe] marginals remain distinguishable when joint structure is resolved, and does unresolved linear-light integration erase that signal?",
  settings: SETTINGS,
  model: {
    latent_reference_and_analogue: "Equal mixture of young, metal-rich, low-[Mg/Fe] and old, metal-poor, high-[Mg/Fe] components with fixed Gaussian within-component scatter.",
    hard_negative: "Same exact one-dimensional feature values as its paired analogue, with [Mg/Fe] reassigned across the age/[Fe/H] components; joint covariance differs while each marginal is identical.",
    resolved_condition: "Independent 85% star retention and per-star Gaussian measurement errors; score uses standardized sample means and covariance entries.",
    distant_condition: "15% common aperture contaminant, five linear integrated-light channels, and independent Gaussian channel noise. The channels intentionally see only feature means, not cross-feature covariance.",
    target_unit: "One independently generated matched reference/analogue/hard-negative set per replicate.",
  },
  invariants: {
    paired_analogue_and_hard_negative_have_identical_sorted_marginals: "asserted for every replicate",
    pre_noise_integrated_signal_is_identical_for_each_paired_analogue_and_hard_negative: "follows from exact marginal equality and the linear channel model",
  },
  metric_definition: "Share of paired replicates where the hard negative scores closer to the reference than the true analogue; exact score ties count as 0.5. Per-condition binary-share intervals use Wilson score intervals; if a tie occurs, the share interval uses a percentile bootstrap. The paired degradation-delta interval uses a percentile bootstrap over replicate units.",
  results: {
    resolved_age_only: metric(resolvedAgeOnly, bootstrapRng),
    resolved_feh_only: metric(resolvedFehOnly, bootstrapRng),
    resolved_joint_age_feh_mgfe: metric(resolvedJoint, bootstrapRng),
    distant_integrated_linear_spectrum: metric(distantIntegrated, bootstrapRng),
    degradation_delta_distant_minus_resolved_joint: {
      mean: Number(mean(degradationDelta).toFixed(4)),
      paired_replicates: degradationDelta.length,
      bootstrap_95_interval: bootstrapInterval(degradationDelta, bootstrapRng).map((value) => Number(value.toFixed(4))),
    },
    resolved_selected_stars_per_population: {
      min: Math.min(...selectedCounts.reference, ...selectedCounts.analogue, ...selectedCounts.hard_negative),
      max: Math.max(...selectedCounts.reference, ...selectedCounts.analogue, ...selectedCounts.hard_negative),
      mean: Number(mean([...selectedCounts.reference, ...selectedCounts.analogue, ...selectedCounts.hard_negative]).toFixed(2)),
    },
  },
  limits: [
    "This is a constructed identifiability control, not a stellar-population synthesis model or an empirical survey simulation.",
    "The hard negative is designed to share all univariate marginals; the integrated-light operator is deliberately linear in those features, so loss of covariance information is expected by construction.",
    "The mock omits realistic age likelihoods, chemical calibration covariance, dust-dependent selection, stellar evolution libraries, kinematic migration, spatially varying PSFs, and survey completeness functions.",
    "The reported bootstrap intervals describe finite Monte Carlo variation under this fixed generator only; they do not quantify uncertainty for real populations.",
    "A successful synthetic contrast would not establish a solar analogue, a birth environment, or planet occurrence.",
  ],
};

process.stdout.write(`${JSON.stringify(results, null, 2)}\n`);
