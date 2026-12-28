// P-0017 synthetic resolved-label classification control.
// The main experiment is intentionally separate from --self-test.

import fs from "node:fs";
import { createHash } from "node:crypto";
import path from "node:path";
import { fileURLToPath } from "node:url";

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const ARCHIVE_PATH = path.join(ROOT, "results", "smiles-redistribution.json");
const ARCHIVE_KEY = "strongest_weakest_pairs.snr_50.weakest";
const SEED = 271017;
const REPLICATES = 1000;
const SAMPLE_SIZES = [10, 30, 100, 300, 1000];
const LABEL_ACCURACIES = [1, 0.8, 0.6, 0.25];
const MARGINAL_EQUALITY_TOLERANCE = 1e-12;
const MODES = ["joint_age_metallicity", "age_only", "metallicity_only"];

function readArchivedWeights() {
  const contents = fs.readFileSync(ARCHIVE_PATH, "utf8").replace(/\r\n/g, "\n");
  const sha256 = createHash("sha256").update(contents).digest("hex");
  if (sha256 !== "9c8162bc43afa456e3086d1202062823b2e43e54a52b9a06be5bf546e5152390") {
    throw new Error("I-0015 archived weight file differs from the frozen input");
  }
  const archive = JSON.parse(contents);
  const node = ARCHIVE_KEY.split(".").reduce((value, key) => value?.[key], archive);
  if (!node?.plus_weights || !node?.minus_weights) throw new Error(`Missing archived weak pair at ${ARCHIVE_KEY}`);
  const plus = node.plus_weights.map((row) => row.map(Number));
  const minus = node.minus_weights.map((row) => row.map(Number));
  if ([plus, minus].some((matrix) => matrix.length !== 4 || matrix.some((row) => row.length !== 4))) {
    throw new Error("Archived distributions must both be 4 by 4");
  }
  return { plus, minus, snr: 50, sha256, source: "results/smiles-redistribution.json#" + ARCHIVE_KEY };
}

function sum(values) { return values.reduce((total, value) => total + value, 0); }

function normalize(probabilities) {
  const total = sum(probabilities);
  if (!Number.isFinite(total) || total <= 0) throw new Error("Categorical distribution has invalid total mass");
  return probabilities.map((value) => value / total);
}

function flatten(matrix) { return matrix.flat(); }

function featureMarginals(matrix) {
  const age = new Array(4).fill(0);
  const metallicity = new Array(4).fill(0);
  for (let ageBin = 0; ageBin < 4; ageBin += 1) {
    for (let metallicityBin = 0; metallicityBin < 4; metallicityBin += 1) {
      age[ageBin] += matrix[ageBin][metallicityBin];
      metallicity[metallicityBin] += matrix[ageBin][metallicityBin];
    }
  }
  return { age: normalize(age), metallicity: normalize(metallicity) };
}

function maxAbsoluteDifference(left, right) {
  return Math.max(...left.map((value, index) => Math.abs(value - right[index])));
}

function totalVariation(left, right) {
  return 0.5 * left.reduce((total, value, index) => total + Math.abs(value - right[index]), 0);
}

function commonMarginal(left, right, name) {
  const difference = maxAbsoluteDifference(left, right);
  if (difference > MARGINAL_EQUALITY_TOLERANCE) {
    throw new Error(`${name} marginal separation ${difference} exceeds protocol tolerance`);
  }
  // Archived grid sums can differ by roundoff at ~1e-17. Coalesce only after the
  // frozen tolerance check so a numeric residue cannot choose a model on a tie.
  return { probabilities: normalize(left.map((value, index) => (value + right[index]) / 2)), maxDifferenceBeforeCoalescing: difference };
}

function confusionMatrix(correctProbability) {
  const wrongProbability = (1 - correctProbability) / 3;
  return Array.from({ length: 4 }, (_, truth) =>
    Array.from({ length: 4 }, (_, observed) => truth === observed ? correctProbability : wrongProbability));
}

function confuseMarginal(probabilities, correctProbability) {
  if (correctProbability === 0.25) return new Array(4).fill(0.25);
  const confusion = confusionMatrix(correctProbability);
  return Array.from({ length: 4 }, (_, observed) =>
    probabilities.reduce((total, truthProbability, truth) => total + truthProbability * confusion[truth][observed], 0));
}

function confuseJoint(matrix, correctProbability) {
  if (correctProbability === 0.25) return new Array(16).fill(1 / 16);
  const confusion = confusionMatrix(correctProbability);
  const observed = new Array(16).fill(0);
  for (let trueAge = 0; trueAge < 4; trueAge += 1) {
    for (let trueMetallicity = 0; trueMetallicity < 4; trueMetallicity += 1) {
      const truthMass = matrix[trueAge][trueMetallicity];
      for (let seenAge = 0; seenAge < 4; seenAge += 1) {
        for (let seenMetallicity = 0; seenMetallicity < 4; seenMetallicity += 1) {
          observed[seenAge * 4 + seenMetallicity] += truthMass *
            confusion[trueAge][seenAge] * confusion[trueMetallicity][seenMetallicity];
        }
      }
    }
  }
  return observed;
}

function makeObservedModels(weights, mode, correctProbability) {
  const plusMarginal = featureMarginals(weights.plus);
  const minusMarginal = featureMarginals(weights.minus);
  const ageCommon = commonMarginal(plusMarginal.age, minusMarginal.age, "age");
  const metallicityCommon = commonMarginal(plusMarginal.metallicity, minusMarginal.metallicity, "metallicity");
  if (mode === "age_only") {
    const observed = confuseMarginal(ageCommon.probabilities, correctProbability);
    return {
      plus: observed,
      minus: observed,
      rawMarginalMaxDifference: ageCommon.maxDifferenceBeforeCoalescing,
    };
  }
  if (mode === "metallicity_only") {
    const observed = confuseMarginal(metallicityCommon.probabilities, correctProbability);
    return {
      plus: observed,
      minus: observed,
      rawMarginalMaxDifference: metallicityCommon.maxDifferenceBeforeCoalescing,
    };
  }
  return {
    plus: confuseJoint(weights.plus, correctProbability),
    minus: confuseJoint(weights.minus, correctProbability),
    rawMarginalMaxDifference: Math.max(
      ageCommon.maxDifferenceBeforeCoalescing,
      metallicityCommon.maxDifferenceBeforeCoalescing
    ),
  };
}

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

function sampleCounts(probabilities, sampleSize, random) {
  const counts = new Array(probabilities.length).fill(0);
  const total = sum(probabilities);
  if (Math.abs(total - 1) > 1e-12) throw new Error(`Observed category mass sums to ${total}`);
  let lastPositive = -1;
  for (let index = 0; index < probabilities.length; index += 1) {
    if (probabilities[index] < 0 || !Number.isFinite(probabilities[index])) throw new Error("Invalid categorical probability");
    if (probabilities[index] > 0) lastPositive = index;
  }
  if (lastPositive < 0) throw new Error("Categorical distribution has empty support");
  for (let draw = 0; draw < sampleSize; draw += 1) {
    const value = random() * total;
    let cumulative = 0;
    let chosen = lastPositive;
    for (let category = 0; category < probabilities.length; category += 1) {
      cumulative += probabilities[category];
      if (value < cumulative) {
        chosen = category;
        break;
      }
    }
    counts[chosen] += 1;
  }
  return counts;
}

function logLikelihoodRatio(counts, plus, minus) {
  let plusLogLikelihood = 0;
  let minusLogLikelihood = 0;
  let plusImpossible = false;
  let minusImpossible = false;
  for (let category = 0; category < counts.length; category += 1) {
    const count = counts[category];
    if (count === 0) continue;
    if (plus[category] === 0) plusImpossible = true;
    else plusLogLikelihood += count * Math.log(plus[category]);
    if (minus[category] === 0) minusImpossible = true;
    else minusLogLikelihood += count * Math.log(minus[category]);
  }
  if (plusImpossible && minusImpossible) throw new Error("Observed sample is impossible under both hypotheses");
  if (plusImpossible) return -Infinity;
  if (minusImpossible) return Infinity;
  const difference = plusLogLikelihood - minusLogLikelihood;
  const roundoff = counts.length * Number.EPSILON *
    (Math.abs(plusLogLikelihood) + Math.abs(minusLogLikelihood));
  return Math.abs(difference) <= roundoff ? 0 : difference;
}

function classificationCredit(logRatio, truth) {
  if (logRatio === 0) return 0.5;
  if (truth === "plus") return logRatio > 0 ? 1 : 0;
  return logRatio < 0 ? 1 : 0;
}

function classifyReplicates(model, sampleSize, random) {
  let plusCredit = 0;
  let minusCredit = 0;
  for (let replicate = 0; replicate < REPLICATES; replicate += 1) {
    const plusCounts = sampleCounts(model.plus, sampleSize, random);
    plusCredit += classificationCredit(logLikelihoodRatio(plusCounts, model.plus, model.minus), "plus");
    const minusCounts = sampleCounts(model.minus, sampleSize, random);
    minusCredit += classificationCredit(logLikelihoodRatio(minusCounts, model.plus, model.minus), "minus");
  }
  const plusAccuracy = plusCredit / REPLICATES;
  const minusAccuracy = minusCredit / REPLICATES;
  return {
    plusTruthAccuracy: plusAccuracy,
    minusTruthAccuracy: minusAccuracy,
    balancedAccuracy: (plusAccuracy + minusAccuracy) / 2,
  };
}

function runExperiment() {
  const weights = readArchivedWeights();
  const plusTotal = sum(flatten(weights.plus));
  const minusTotal = sum(flatten(weights.minus));
  if (Math.abs(plusTotal - 1) > 1e-12 || Math.abs(minusTotal - 1) > 1e-12) {
    throw new Error("Archived distributions do not have unit formed-mass totals");
  }
  const normalizedWeights = {
    ...weights,
    plus: weights.plus.map((row) => row.map((value) => value / plusTotal)),
    minus: weights.minus.map((row) => row.map((value) => value / minusTotal)),
  };
  const plusMarginal = featureMarginals(normalizedWeights.plus);
  const minusMarginal = featureMarginals(normalizedWeights.minus);
  const ageMarginalDifference = maxAbsoluteDifference(plusMarginal.age, minusMarginal.age);
  const metallicityMarginalDifference = maxAbsoluteDifference(plusMarginal.metallicity, minusMarginal.metallicity);
  if (ageMarginalDifference > MARGINAL_EQUALITY_TOLERANCE || metallicityMarginalDifference > MARGINAL_EQUALITY_TOLERANCE) {
    throw new Error("Archived weak pair does not preserve marginals within protocol tolerance");
  }

  const random = makeRng(SEED);
  const results = [];
  for (const mode of MODES) {
    for (const correctProbability of LABEL_ACCURACIES) {
      const model = makeObservedModels(normalizedWeights, mode, correctProbability);
      const tv = totalVariation(model.plus, model.minus);
      if ((mode !== "joint_age_metallicity" || correctProbability === 0.25) && tv > 1e-12) {
        throw new Error(`${mode} has unexpected category separation ${tv}`);
      }
      for (const sampleSize of SAMPLE_SIZES) {
        const accuracy = classifyReplicates(model, sampleSize, random);
        results.push({
          mode,
          correctPerFeatureLabelProbability: correctProbability,
          sampleSize,
          replicatesPerTruth: REPLICATES,
          ...accuracy,
          observableCategoryTotalVariation: tv,
          rawMarginalMaxDifferenceBeforeExactTieCoalescing: model.rawMarginalMaxDifference,
        });
      }
    }
  }

  const thresholdResult = results.find((result) =>
    result.mode === "joint_age_metallicity" &&
    result.correctPerFeatureLabelProbability === 0.8 &&
    result.balancedAccuracy >= 0.8);
  return {
    schema: "asap-resolved-mode-control/1",
    title: "Synthetic classification sensitivity for the archived weak age-metallicity mode",
    status: "synthetic-only categorical likelihood experiment; no stellar survey outcomes",
    archivedWeights: {
      source: weights.source,
      sourceSha256WithNormalizedLineEndings: weights.sha256,
      snrPerBin: weights.snr,
      shape: [4, 4],
      plusTotalBeforeNormalization: plusTotal,
      minusTotalBeforeNormalization: minusTotal,
      plusWeights: weights.plus,
      minusWeights: weights.minus,
      ageMarginalMaxDifference: ageMarginalDifference,
      metallicityMarginalMaxDifference: metallicityMarginalDifference,
    },
    design: {
      modes: MODES,
      labelAccuracyLevels: LABEL_ACCURACIES,
      errorAllocation: "For each feature, errors are uniform across the other three labels; feature errors are conditionally independent.",
      classPriors: "equal model probabilities",
      tieCredit: 0.5,
      sampleSizes: SAMPLE_SIZES,
      replicatesPerTruthPerGridCell: REPLICATES,
      seed: SEED,
      exactMarginalTieRule: "After verifying the archived marginal difference is <=1e-12, both marginal-control hypotheses use their normalized arithmetic-mean marginal, so float roundoff cannot break a true tie.",
      zeroProbabilityRule: "Only exact zero probabilities make a hypothesis impossible; no epsilon clipping is applied. Zero-count categories contribute nothing to log likelihood.",
    },
    results,
    firstSampleSizeAtJointLabelAccuracy0_8ReachingBalancedAccuracy0_8: thresholdResult?.sampleSize ?? null,
    uniformConfusionErasesJointContrast: results.filter((result) =>
      result.mode === "joint_age_metallicity" && result.correctPerFeatureLabelProbability === 0.25
    ).every((result) => result.observableCategoryTotalVariation === 0 && result.balancedAccuracy === 0.5),
    limits: [
      "Objects are sampled in proportion to formed mass from known archived 4x4 weights.",
      "Misclassification is an assumed categorical channel, not calibrated stellar age or metallicity performance.",
      "The sample-size threshold is conditional on known hypotheses, independent draws, these weights and idealized selection; it is not a survey requirement.",
    ],
  };
}

function selfTest() {
  let checks = 0;
  const check = (condition, label) => {
    if (!condition) throw new Error(label);
    checks += 1;
  };
  const weights = readArchivedWeights();
  const plusMarginal = featureMarginals(weights.plus);
  const minusMarginal = featureMarginals(weights.minus);
  const ageTie = commonMarginal(plusMarginal.age, minusMarginal.age, "age");
  const metallicityTie = commonMarginal(plusMarginal.metallicity, minusMarginal.metallicity, "metallicity");
  check(weights.plus.length === 4 && weights.minus.length === 4, "archived matrix dimensions");
  check(ageTie.maxDifferenceBeforeCoalescing <= MARGINAL_EQUALITY_TOLERANCE, "age marginals tie within tolerance");
  check(metallicityTie.maxDifferenceBeforeCoalescing <= MARGINAL_EQUALITY_TOLERANCE, "metallicity marginals tie within tolerance");
  const ageOnly = makeObservedModels(weights, "age_only", 0.8);
  const metalOnly = makeObservedModels(weights, "metallicity_only", 0.6);
  check(totalVariation(ageOnly.plus, ageOnly.minus) === 0, "age-only control exact tie");
  check(totalVariation(metalOnly.plus, metalOnly.minus) === 0, "metallicity-only control exact tie");
  const uniformPlus = confuseJoint(weights.plus, 0.25);
  const uniformMinus = confuseJoint(weights.minus, 0.25);
  check(uniformPlus.every((value) => value === 1 / 16), "uniform joint confusion plus");
  check(uniformMinus.every((value) => value === 1 / 16), "uniform joint confusion minus");
  check(totalVariation(uniformPlus, uniformMinus) === 0, "uniform confusion erases joint distinction");
  check(classificationCredit(0, "plus") === 0.5 && classificationCredit(0, "minus") === 0.5, "exact likelihood tie credit");
  check(logLikelihoodRatio([1, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0.5]) === Infinity, "minus-only zero support");
  check(logLikelihoodRatio([0, 0, 1], [0.5, 0.5, 0], [0, 0.5, 0.5]) === -Infinity, "plus-only zero support");
  check(logLikelihoodRatio([0, 1, 0], [0.5, 0.5, 0], [0, 0.5, 0.5]) === 0, "overlap-category likelihood tie");
  let impossibleBoth = false;
  try {
    logLikelihoodRatio([0, 0, 0, 1], [0.5, 0.5, 0, 0], [0, 0.5, 0.5, 0]);
  } catch (error) {
    impossibleBoth = error.message.includes("impossible under both");
  }
  check(impossibleBoth, "category impossible under both hypotheses is rejected");
  return { selfTest: "passed", syntheticAssertions: checks, mainScoreExecuted: false };
}

if (process.argv.includes("--self-test")) {
  process.stdout.write(`${JSON.stringify(selfTest(), null, 2)}\n`);
} else {
  process.stdout.write(`${JSON.stringify(runExperiment(), null, 2)}\n`);
}
