// Exploratory synthetic SN-like distance-modulus residual control.
// The angular patterns are design probes, not predictions from FLRW or LTB.

const config = {
  seed: 20261228,
  trials: 500,
  sigmaMag: 0.10,
  thetaMag: 0.12,
  calibrationSigmaMag: 0.035,
  interceptMag: 0.03,
  axis: [0.6, 0.8, 0],
  redshiftBins: [0.06, 0.15, 0.40, 0.90],
  identifiableShape: [0.15, 0.35, 0.65, 0.95],
  coverageCounts: [
    [34, 30, 26, 20],
    [10, 12, 14, 16],
    [26, 22, 18, 14],
    [14, 16, 18, 20],
    [18, 20, 22, 24],
    [12, 14, 16, 18],
    [28, 24, 20, 16],
    [8, 10, 12, 14],
    [20, 18, 16, 14],
    [9, 11, 13, 15]
  ]
};

const directions = [
  [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0],
  [0, 0, 1], [0, 0, -1], [1, 1, 0], [-1, 1, 0],
  [1, 0, 1], [-1, 0, 1]
].map(v => {
  const n = Math.hypot(...v);
  return v.map(x => x / n);
});

function dot(a, b) { return a.reduce((s, x, i) => s + x * b[i], 0); }

function rng(seed) {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6D2B79F5) >>> 0;
    let t = state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function gaussian(random) {
  return Math.sqrt(-2 * Math.log(Math.max(Number.MIN_VALUE, random()))) *
    Math.cos(2 * Math.PI * random());
}

function layout() {
  const rows = [];
  for (let d = 0; d < directions.length; d++) {
    for (let z = 0; z < config.redshiftBins.length; z++) {
      const count = config.coverageCounts[d][z];
      for (let i = 0; i < count; i++) rows.push({ direction: directions[d], zIndex: z });
    }
  }
  return rows;
}

function geometryTemplate(row, pattern) {
  const angular = dot(row.direction, config.axis);
  return pattern === "identifiable" ? angular * config.identifiableShape[row.zIndex] : angular;
}

function calibrationTemplate(row) { return dot(row.direction, config.axis); }

function observations(pattern, theta, gamma, seed) {
  const random = rng(seed);
  return layout().map(row => {
    const geometry = geometryTemplate(row, pattern);
    const calibration = calibrationTemplate(row);
    const signal = pattern === "exact-degenerate"
      ? (theta + gamma) * calibration
      : theta * geometry + gamma * calibration;
    return {
      ...row,
      geometry,
      calibration,
      y: config.interceptMag + signal + config.sigmaMag * gaussian(random)
    };
  });
}

function fitTwoPatterns(rows) {
  const n = rows.length;
  const mean = key => rows.reduce((s, row) => s + row[key], 0) / n;
  const meanY = mean("y"), meanGeometry = mean("geometry"), meanCalibration = mean("calibration");
  let gg = 0, gc = 0, cc = 0, gy = 0, cy = 0;
  for (const row of rows) {
    const g = row.geometry - meanGeometry;
    const c = row.calibration - meanCalibration;
    const y = row.y - meanY;
    gg += g * g;
    gc += g * c;
    cc += c * c;
    gy += g * y;
    cy += c * y;
  }
  const determinant = gg * cc - gc * gc;
  const scale = Math.max(gg * cc, 1);
  const correlation = gc / Math.sqrt(gg * cc);
  if (determinant <= 1e-12 * scale) {
    const combined = cy / cc;
    return {
      identifiable: false,
      rank: 2,
      templateCorrelation: correlation,
      combinedHatMag: combined,
      combinedSeMag: config.sigmaMag / Math.sqrt(cc),
      interceptHatMag: meanY - combined * meanCalibration
    };
  }
  const theta = (cc * gy - gc * cy) / determinant;
  const gamma = (gg * cy - gc * gy) / determinant;
  return {
    identifiable: true,
    rank: 3,
    templateCorrelation: correlation,
    thetaHatMag: theta,
    thetaSeMag: config.sigmaMag * Math.sqrt(cc / determinant),
    gammaHatMag: gamma,
    gammaSeMag: config.sigmaMag * Math.sqrt(gg / determinant),
    interceptHatMag: meanY - theta * meanGeometry - gamma * meanCalibration
  };
}

function quantile(values, p) {
  const sorted = [...values].sort((a, b) => a - b);
  const x = (sorted.length - 1) * p;
  const i = Math.floor(x);
  return sorted[i] + (x - i) * (sorted[Math.min(i + 1, sorted.length - 1)] - sorted[i]);
}

function summarizeIdentifiable() {
  const theta = [], gamma = [], covered = [], detected = [];
  for (let trial = 0; trial < config.trials; trial++) {
    const random = rng(config.seed + trial * 7919);
    const trueGamma = config.calibrationSigmaMag * gaussian(random);
    const fit = fitTwoPatterns(observations("identifiable", config.thetaMag, trueGamma, config.seed + 1000003 + trial));
    theta.push(fit.thetaHatMag);
    gamma.push(fit.gammaHatMag);
    covered.push(Math.abs(fit.thetaHatMag - config.thetaMag) <= 1.96 * fit.thetaSeMag);
    detected.push(Math.abs(fit.thetaHatMag / fit.thetaSeMag) > 1.96);
  }
  const mean = values => values.reduce((s, x) => s + x, 0) / values.length;
  return {
    template: "fixed-axis dipole multiplied by a prechosen redshift shape",
    coefficientRank: 3,
    trueGeometryAmplitudeMag: config.thetaMag,
    geometryAmplitudeMeanHatMag: mean(theta),
    geometryAmplitudeBiasMag: mean(theta) - config.thetaMag,
    geometryAmplitudeRmseMag: Math.sqrt(mean(theta.map(x => (x - config.thetaMag) ** 2))),
    geometryAmplitudeHatQuantilesMag: [quantile(theta, 0.025), quantile(theta, 0.5), quantile(theta, 0.975)],
    sharedCalibrationHatMeanMag: mean(gamma),
    nominal95GeometryIntervalCoverage: mean(covered.map(Number)),
    nominal95GeometryDetectionRate: mean(detected.map(Number))
  };
}

function summarizeExactDegenerate() {
  const combined = [], paired = [];
  let rank = null, templateCorrelation = null;
  for (let trial = 0; trial < config.trials; trial++) {
    const random = rng(config.seed + 2000003 + trial * 7919);
    const trueGamma = config.calibrationSigmaMag * gaussian(random);
    const trialSeed = config.seed + 3000017 + trial;
    const geometryWorld = observations("exact-degenerate", config.thetaMag, trueGamma, trialSeed);
    const calibrationOnlyWorld = observations("exact-degenerate", 0, trueGamma + config.thetaMag, trialSeed);
    const fit = fitTwoPatterns(geometryWorld);
    rank = fit.rank;
    templateCorrelation = fit.templateCorrelation;
    combined.push(fit.combinedHatMag);
    paired.push(Math.max(...geometryWorld.map((row, i) => Math.abs(row.y - calibrationOnlyWorld[i].y))));
  }
  const meanCombined = combined.reduce((s, x) => s + x, 0) / combined.length;
  return {
    template: "fixed-axis dipole at every redshift, identical to the shared calibration template",
    coefficientRank: rank,
    templateCorrelation,
    separateGeometryAndCalibrationAmplitudesIdentifiable: false,
    combinedAmplitudeMeanHatMag: meanCombined,
    pairedGeometryVersusCalibrationOnlyMaxAbsDifferenceMag: Math.max(...paired),
    interpretation: "Only geometry plus shared angular calibration is identified; the paired latent explanations produce the same observations."
  };
}

function run() {
  let assertions = 0;
  const check = (condition, label) => {
    if (!condition) throw new Error(label);
    assertions++;
  };
  const sample = layout();
  const plus = sample.filter(row => dot(row.direction, config.axis) > 0).length;
  const minus = sample.filter(row => dot(row.direction, config.axis) < 0).length;
  const identifiedProbe = observations("identifiable", 0.13, -0.02, config.seed + 4000001);
  const exactProbe = observations("exact-degenerate", 0.13, -0.02, config.seed + 4000001);
  const identifiedFit = fitTwoPatterns(identifiedProbe);
  const exactFit = fitTwoPatterns(exactProbe);
  const exactPairA = observations("exact-degenerate", 0.13, -0.02, config.seed + 5000003);
  const exactPairB = observations("exact-degenerate", 0, 0.11, config.seed + 5000003);
  const pairDiff = Math.max(...exactPairA.map((row, i) => Math.abs(row.y - exactPairB[i].y)));

  check(Math.abs(Math.hypot(...config.axis) - 1) < 1e-12, "axis is unit length");
  check(sample.length === config.coverageCounts.flat().reduce((s, x) => s + x, 0), "sample accounting");
  check(plus !== minus, "sky coverage is unequal about the fixed axis");
  check(identifiedFit.identifiable && identifiedFit.rank === 3, "redshift-varying geometry pattern is identifiable");
  check(!exactFit.identifiable && exactFit.rank === 2, "exact calibration degeneracy is rank deficient");
  check(pairDiff === 0, "paired exact-degenerate explanations have identical observations");
  check(Number.isFinite(identifiedFit.thetaSeMag) && identifiedFit.thetaSeMag > 0, "identified amplitude uncertainty is finite");

  return {
    schema: "asap-geometry-distance-control/1",
    scope: "exploratory synthetic SN-like distance-modulus residual design control; no FLRW/LTB forward model and no empirical data",
    config,
    design: {
      observations: sample.length,
      directionCount: directions.length,
      directionCoverageCounts: config.coverageCounts.map(row => row.reduce((s, x) => s + x, 0)),
      positiveVersusNegativeAxisCounts: { positive: plus, negative: minus },
      sharedAngularCalibration: "one unknown dipole coefficient shared across every redshift bin in each trial",
      noiseModel: "independent Gaussian measurement noise; calibration draw is shared, not repeated per observation"
    },
    identifiablePattern: summarizeIdentifiable(),
    exactDegeneratePattern: summarizeExactDegenerate(),
    softwareAssertions: assertions,
    caveat: "The redshift shapes are chosen synthetic templates. A recoverable coefficient is a design property here, not evidence that a physical cosmology generates it."
  };
}

console.log(JSON.stringify(run(), null, 2));
