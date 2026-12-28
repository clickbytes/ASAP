#!/usr/bin/env node
// Exploratory synthetic sensitivity control for an age–metallicity interaction.
// It tests whether a nonlinear integrated channel preserves the covariance
// contrast, and whether a fitted dust nuisance removes it when responses align.

const SETTINGS = Object.freeze({
  seed: 20261229,
  replicatesPerGridPoint: 300,
  starsPerPopulation: 256,
  interactionStrengthGrid: [0, 0.025, 0.05, 0.1, 0.2, 0.4, 0.8],
  dustCoefficientSigma: 0.25,
  channelNoiseSigma: [0.015, 0.015, 0.05, 0.05],
  analogueDetectionLowerBound: 0.8,
  wilsonZ95: 1.959963984540054,
});

const MODES = Object.freeze({
  young: [3.0, 0.15],
  old: [9.0, -0.45],
});
const INTRINSIC_SIGMA = [0.75, 0.07];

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

function drawAnalogue(rng) {
  const half = SETTINGS.starsPerPopulation / 2;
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
  for (let i = 0; i < half; i += 1) {
    youngAge.push(MODES.young[0] + INTRINSIC_SIGMA[0] * normal(rng));
    oldAge.push(MODES.old[0] + INTRINSIC_SIGMA[0] * normal(rng));
    richFeh.push(MODES.young[1] + INTRINSIC_SIGMA[1] * normal(rng));
    poorFeh.push(MODES.old[1] + INTRINSIC_SIGMA[1] * normal(rng));
  }
  const analogue = [];
  const hardNegative = [];
  for (let i = 0; i < half; i += 1) {
    analogue.push([youngAge[i], richFeh[i]], [oldAge[i], poorFeh[i]]);
    hardNegative.push([youngAge[i], poorFeh[i]], [oldAge[i], richFeh[i]]);
  }
  return { analogue, hardNegative };
}

function assertSameMarginals(left, right) {
  for (let dimension = 0; dimension < 2; dimension += 1) {
    const a = left.map((row) => row[dimension]).sort((x, y) => x - y);
    const b = right.map((row) => row[dimension]).sort((x, y) => x - y);
    for (let i = 0; i < a.length; i += 1) {
      if (a[i] !== b[i]) throw new Error("Matched-pair marginal invariant failed");
    }
  }
}

function interactionMoment(population) {
  let sum = 0;
  for (const [age, feh] of population) {
    const ageScaled = (age - 6) / 3;
    const fehScaled = (feh + 0.15) / 0.3;
    sum += ageScaled * fehScaled;
  }
  return sum / population.length;
}

function means(population) {
  let age = 0;
  let feh = 0;
  for (const row of population) {
    age += row[0];
    feh += row[1];
  }
  return [age / population.length, feh / population.length];
}

function integratedSignal(population, interactionStrength, dustCoefficient, dustResponse) {
  const [age, feh] = means(population);
  const signal = [age / 12, feh / 0.6, interactionStrength * interactionMoment(population), 0];
  for (let i = 0; i < signal.length; i += 1) signal[i] += dustCoefficient * dustResponse[i];
  return signal;
}

function observe(signal, rng) {
  return signal.map((value, channel) => value + SETTINGS.channelNoiseSigma[channel] * normal(rng));
}

function profiledDustScore(reference, candidate, dustResponse) {
  const difference = candidate.map((value, channel) => value - reference[channel]);
  const responseNorm = dustResponse.reduce((sum, value) => sum + value * value, 0);
  const fittedDustDifference = difference.reduce((sum, value, channel) => sum + value * dustResponse[channel], 0) / responseNorm;
  let score = 0;
  for (let channel = 0; channel < difference.length; channel += 1) {
    const residual = difference[channel] - fittedDustDifference * dustResponse[channel];
    const standardized = residual / SETTINGS.channelNoiseSigma[channel];
    score += standardized * standardized;
  }
  return { score, fittedDustDifference };
}

function hardNegativeWin(analogueScore, hardNegativeScore) {
  if (hardNegativeScore < analogueScore) return 1;
  if (hardNegativeScore === analogueScore) return 0.5;
  return 0;
}

function wilsonInterval(values) {
  if (values.some((value) => value !== 0 && value !== 1)) return null;
  const successes = values.reduce((sum, value) => sum + value, 0);
  const count = values.length;
  const z = SETTINGS.wilsonZ95;
  const z2 = z * z;
  const denominator = 1 + z2 / count;
  const center = (successes / count + z2 / (2 * count)) / denominator;
  const halfWidth = z * Math.sqrt((successes / count) * (1 - successes / count) / count + z2 / (4 * count * count)) / denominator;
  return [center - halfWidth, center + halfWidth];
}

function mean(values) {
  return values.reduce((sum, value) => sum + value, 0) / values.length;
}

function summarizePoint(interactionStrength, dustMode, values, dustFitErrors) {
  const interval = wilsonInterval(values);
  const falseMatchShare = mean(values);
  const analogueWinShare = 1 - falseMatchShare;
  return {
    interaction_strength: interactionStrength,
    dust_response: dustMode,
    hard_negative_top1_share: Number(falseMatchShare.toFixed(4)),
    analogue_top1_share: Number(analogueWinShare.toFixed(4)),
    paired_replicates: values.length,
    wilson_95_interval_for_hard_negative_share: interval.map((value) => Number(value.toFixed(4))),
    mean_absolute_fitted_relative_dust_coefficient: Number(mean(dustFitErrors.map(Math.abs)).toFixed(4)),
  };
}

function responseAlignment(interactionResponse, dustResponse) {
  const dot = interactionResponse.reduce((sum, value, channel) => sum + value * dustResponse[channel], 0);
  const interactionNorm = Math.sqrt(interactionResponse.reduce((sum, value) => sum + value * value, 0));
  const dustNorm = Math.sqrt(dustResponse.reduce((sum, value) => sum + value * value, 0));
  const cosine = dot / (interactionNorm * dustNorm);
  const projected = dustResponse.map((value) => (dot / (dustNorm * dustNorm)) * value);
  const residualNorm = Math.sqrt(interactionResponse.reduce((sum, value, channel) => sum + (value - projected[channel]) ** 2, 0));
  return { cosine_similarity: Number(cosine.toFixed(4)), unabsorbed_interaction_response_norm: Number(residualNorm.toFixed(4)) };
}

const rng = makeRng(SETTINGS.seed);
const dustResponses = Object.freeze({
  nonaligned: [0, 0, 0, 1],
  aligned: [0, 0, 1, 0],
});
const interactionResponse = [0, 0, 1, 0];
const points = [];

for (const interactionStrength of SETTINGS.interactionStrengthGrid) {
  for (const [dustMode, dustResponse] of Object.entries(dustResponses)) {
    const hardNegativeWins = [];
    const fittedDustErrors = [];
    for (let replicate = 0; replicate < SETTINGS.replicatesPerGridPoint; replicate += 1) {
      const referenceLatent = drawAnalogue(rng);
      const pair = drawMatchedPair(rng);
      assertSameMarginals(pair.analogue, pair.hardNegative);

      const referenceDust = SETTINGS.dustCoefficientSigma * normal(rng);
      const analogueDust = SETTINGS.dustCoefficientSigma * normal(rng);
      const hardNegativeDust = SETTINGS.dustCoefficientSigma * normal(rng);
      const reference = observe(integratedSignal(referenceLatent, interactionStrength, referenceDust, dustResponse), rng);
      const analogue = observe(integratedSignal(pair.analogue, interactionStrength, analogueDust, dustResponse), rng);
      const hardNegative = observe(integratedSignal(pair.hardNegative, interactionStrength, hardNegativeDust, dustResponse), rng);

      const analogueFit = profiledDustScore(reference, analogue, dustResponse);
      const hardFit = profiledDustScore(reference, hardNegative, dustResponse);
      hardNegativeWins.push(hardNegativeWin(analogueFit.score, hardFit.score));
      fittedDustErrors.push(analogueFit.fittedDustDifference - (analogueDust - referenceDust));
    }
    points.push(summarizePoint(interactionStrength, dustMode, hardNegativeWins, fittedDustErrors));
  }
}

const detectionBoundary = {};
for (const dustMode of Object.keys(dustResponses)) {
  const candidate = points.find((point) => point.dust_response === dustMode
    && point.analogue_top1_share >= SETTINGS.analogueDetectionLowerBound
    && (1 - point.wilson_95_interval_for_hard_negative_share[1]) >= SETTINGS.analogueDetectionLowerBound);
  detectionBoundary[dustMode] = candidate ? candidate.interaction_strength : null;
}

const output = {
  title: "Synthetic age–metallicity interaction and dust degeneracy control",
  status: "exploratory synthetic sensitivity grid; no empirical outcome evaluated",
  question: "Can a nonlinear integrated age×[Fe/H] response preserve the covariance contrast, and does an unconstrained dust nuisance absorb it when the two responses align?",
  settings: SETTINGS,
  model: {
    reference_and_analogue: "Equal mixture of young/metal-rich and old/metal-poor components.",
    hard_negative: "Same exact age and [Fe/H] marginals as its paired analogue, but the age–[Fe/H] assignments are reversed.",
    interaction_channel: "Strength multiplied by mean(((age−6)/3)×(([Fe/H]+0.15)/0.3)); expected sign follows the age–[Fe/H] covariance.",
    dust: "Independent Gaussian dust coefficients with the configured sigma; relative dust is profiled without a prior for each candidate/reference comparison.",
    noise: "Independent Gaussian noise per synthetic channel using the frozen channel-specific scales.",
    scoring: "Noise-standardized squared residual after least-squares projection of candidate-minus-reference onto the dust-response vector.",
    target_unit: "One independently generated matched reference/analogue/hard-negative set per replicate and grid point.",
  },
  response_geometry: {
    interaction_response: interactionResponse,
    nonaligned_dust_response: dustResponses.nonaligned,
    aligned_dust_response: dustResponses.aligned,
    nonaligned: responseAlignment(interactionResponse, dustResponses.nonaligned),
    aligned: responseAlignment(interactionResponse, dustResponses.aligned),
  },
  metric_definition: "Hard-negative share is the fraction of replicates where the hard negative scores closer to the reference than the true analogue; exact ties count as 0.5. Wilson intervals are across replicate-level binary outcomes.",
  proposed_detection_boundary: {
    rule: `Smallest tested interaction strength with analogue top-1 share ≥ ${SETTINGS.analogueDetectionLowerBound} and the Wilson lower bound for analogue share also ≥ ${SETTINGS.analogueDetectionLowerBound}.`,
    nonaligned_dust: detectionBoundary.nonaligned,
    aligned_dust: detectionBoundary.aligned,
    interpretation: "Grid values are illustrative model units, not calibrated astrophysical amplitudes.",
  },
  results: points,
  limits: [
    "This is a constructed identifiability exercise, not a population-synthesis calculation or an empirical survey simulation.",
    "The aligned case is structurally non-identifiable under this scoring rule: the unconstrained dust fit projects out the entire interaction response.",
    "The nonaligned case supplies a deliberately independent channel; it does not demonstrate that real dust and age/metallicity responses are separable.",
    "No prior or independent dust calibration is used. Constraining dust could change the boundary and would require its own frozen sensitivity analysis.",
    "The detection boundary applies only to this generator, noise, grid, sample size and scoring rule; it has no direct physical units or empirical interpretation.",
  ],
};

process.stdout.write(`${JSON.stringify(output, null, 2)}\n`);
