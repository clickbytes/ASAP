// Exploratory synthetic distance-residual design control.
// Survey-by-direction offsets are shared across redshift bins within each cell.

const CONFIG = Object.freeze({
  seed: 20261228,
  trials: 400,
  sigmaMag: 0.10,
  geometryAmplitudeMag: 0.12,
  calibrationSigmaMag: 0.035,
  axis: [0.6, 0.8, 0],
  redshiftBins: [0.06, 0.15, 0.40, 0.90],
  redshiftShape: [0.15, 0.35, 0.65, 0.95],
  directionCounts: [12, 8, 10, 7, 9, 6, 11, 5, 8, 7],
  surveyRedshiftCoverage: {
    full_overlap: [[0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3]],
    two_bin_contrast: [[0, 1], [0, 1], [2, 3], [2, 3]],
    nested_one_bin: [[0], [1], [2], [3]]
  }
});

const DIRECTIONS = [
  [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0],
  [0, 0, 1], [0, 0, -1], [1, 1, 0], [-1, 1, 0],
  [1, 0, 1], [-1, 0, 1]
].map((vector) => {
  const norm = Math.hypot(...vector);
  return vector.map((value) => value / norm);
});

function dot(left, right) {
  return left.reduce((sum, value, index) => sum + value * right[index], 0);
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

function gaussian(random) {
  return Math.sqrt(-2 * Math.log(Math.max(Number.MIN_VALUE, random()))) *
    Math.cos(2 * Math.PI * random());
}

function buildCells(designName) {
  const coverage = CONFIG.surveyRedshiftCoverage[designName];
  const cells = [];
  for (let survey = 0; survey < coverage.length; survey += 1) {
    for (let direction = 0; direction < DIRECTIONS.length; direction += 1) {
      const zBins = coverage[survey];
      const countPerCoveredBin = CONFIG.directionCounts[direction] * (4 / zBins.length);
      cells.push({
        survey,
        direction,
        zBins,
        countPerCoveredBin,
        cellId: `${survey}:${direction}`
      });
    }
  }
  return cells;
}

function geometryTemplate(directionIndex, redshiftIndex) {
  return dot(DIRECTIONS[directionIndex], CONFIG.axis) * CONFIG.redshiftShape[redshiftIndex];
}

function buildRows(designName) {
  const rows = [];
  for (const cell of buildCells(designName)) {
    for (const redshiftIndex of cell.zBins) {
      const geometry = geometryTemplate(cell.direction, redshiftIndex);
      for (let observation = 0; observation < cell.countPerCoveredBin; observation += 1) {
        rows.push({
          survey: cell.survey,
          direction: cell.direction,
          redshiftIndex,
          cellId: cell.cellId,
          geometry
        });
      }
    }
  }
  return rows;
}

function calibrationDraw(cells, random) {
  const offsets = new Map();
  for (const cell of cells) offsets.set(cell.cellId, CONFIG.calibrationSigmaMag * gaussian(random));
  return offsets;
}

function simulate(designName, theta, calibration, seed) {
  const random = makeRng(seed);
  return buildRows(designName).map((row) => ({
    ...row,
    y: calibration.get(row.cellId) + theta * row.geometry + CONFIG.sigmaMag * gaussian(random)
  }));
}

function fitWithSurveyDirectionOffsets(rows) {
  const cells = new Map();
  for (const row of rows) {
    if (!cells.has(row.cellId)) cells.set(row.cellId, []);
    cells.get(row.cellId).push(row);
  }

  let information = 0;
  let covariance = 0;
  for (const cellRows of cells.values()) {
    const meanGeometry = cellRows.reduce((sum, row) => sum + row.geometry, 0) / cellRows.length;
    const meanY = cellRows.reduce((sum, row) => sum + row.y, 0) / cellRows.length;
    for (const row of cellRows) {
      const geometry = row.geometry - meanGeometry;
      information += geometry * geometry;
      covariance += geometry * (row.y - meanY);
    }
  }

  const scale = Math.max(1, rows.length);
  const identifiable = information > 1e-12 * scale;
  return {
    identifiable,
    rank: cells.size + (identifiable ? 1 : 0),
    nuisanceRank: cells.size,
    information,
    thetaHatMag: identifiable ? covariance / information : null,
    thetaSeMag: identifiable ? CONFIG.sigmaMag / Math.sqrt(information) : null
  };
}

function coverageSummary(designName) {
  const cells = buildCells(designName);
  const rows = buildRows(designName);
  const redshiftContrasts = cells.filter((cell) => cell.zBins.length > 1).length;
  const minZBinsPerSurvey = Math.min(...CONFIG.surveyRedshiftCoverage[designName].map((bins) => bins.length));
  const maxZBinsPerSurvey = Math.max(...CONFIG.surveyRedshiftCoverage[designName].map((bins) => bins.length));
  return {
    observations: rows.length,
    surveyCount: CONFIG.surveyRedshiftCoverage[designName].length,
    directionCount: DIRECTIONS.length,
    surveyDirectionCalibrationCells: cells.length,
    cellsWithWithinCellRedshiftContrast: redshiftContrasts,
    redshiftBinsPerSurvey: CONFIG.surveyRedshiftCoverage[designName],
    minRedshiftBinsPerSurvey: minZBinsPerSurvey,
    maxRedshiftBinsPerSurvey: maxZBinsPerSurvey
  };
}

function summarizeDesign(designName) {
  const rows = buildRows(designName);
  const thetaHats = [];
  const coverages = [];
  const detections = [];
  let lastFit = null;

  for (let trial = 0; trial < CONFIG.trials; trial += 1) {
    const random = makeRng(CONFIG.seed + trial * 7919 + designName.length * 104729);
    const calibration = calibrationDraw(buildCells(designName), random);
    const data = simulate(designName, CONFIG.geometryAmplitudeMag, calibration, CONFIG.seed + 1000003 + trial * 3571);
    const fit = fitWithSurveyDirectionOffsets(data);
    lastFit = fit;
    if (fit.identifiable) {
      thetaHats.push(fit.thetaHatMag);
      coverages.push(Math.abs(fit.thetaHatMag - CONFIG.geometryAmplitudeMag) <= 1.96 * fit.thetaSeMag);
      detections.push(Math.abs(fit.thetaHatMag / fit.thetaSeMag) > 1.96);
    }
  }

  if (!lastFit) throw new Error(`No fit generated for ${designName}`);
  const avg = (values) => values.reduce((sum, value) => sum + value, 0) / values.length;
  const design = coverageSummary(designName);
  return {
    ...design,
    identifiable: lastFit.identifiable,
    designMatrixRank: lastFit.rank,
    maximumRank: lastFit.nuisanceRank + 1,
    geometryInformation: Number(lastFit.information.toFixed(8)),
    expectedGeometryAmplitudeSeMag: lastFit.thetaSeMag,
    monteCarloTrials: CONFIG.trials,
    geometryAmplitudeMeanHatMag: thetaHats.length ? avg(thetaHats) : null,
    geometryAmplitudeBiasMag: thetaHats.length ? avg(thetaHats) - CONFIG.geometryAmplitudeMag : null,
    geometryAmplitudeRmseMag: thetaHats.length
      ? Math.sqrt(avg(thetaHats.map((value) => (value - CONFIG.geometryAmplitudeMag) ** 2)))
      : null,
    nominal95IntervalCoverage: coverages.length ? avg(coverages.map(Number)) : null,
    nominal95DetectionRate: detections.length ? avg(detections.map(Number)) : null
  };
}

function nestedExactPairCheck() {
  const designName = "nested_one_bin";
  const cells = buildCells(designName);
  const random = makeRng(CONFIG.seed + 7000001);
  const calibration = calibrationDraw(cells, random);
  const nestedCoverage = CONFIG.surveyRedshiftCoverage[designName];
  const calibrationOnly = new Map();
  for (const cell of cells) {
    const redshiftIndex = nestedCoverage[cell.survey][0];
    const fixedGeometry = geometryTemplate(cell.direction, redshiftIndex);
    calibrationOnly.set(cell.cellId, calibration.get(cell.cellId) + CONFIG.geometryAmplitudeMag * fixedGeometry);
  }
  const geometryWorld = simulate(designName, CONFIG.geometryAmplitudeMag, calibration, CONFIG.seed + 7000013);
  const calibrationWorld = simulate(designName, 0, calibrationOnly, CONFIG.seed + 7000013);
  return Math.max(...geometryWorld.map((row, index) => Math.abs(row.y - calibrationWorld[index].y)));
}

function run() {
  let assertions = 0;
  const check = (condition, label) => {
    if (!condition) throw new Error(label);
    assertions += 1;
  };

  const full = summarizeDesign("full_overlap");
  const partial = summarizeDesign("two_bin_contrast");
  const nested = summarizeDesign("nested_one_bin");
  const nestedPairDifference = nestedExactPairCheck();
  const fullRows = buildRows("full_overlap");
  const nestedRows = buildRows("nested_one_bin");
  const expectedObservations = 4 * CONFIG.directionCounts.reduce((sum, count) => sum + count, 0) * 4;

  check(Math.abs(Math.hypot(...CONFIG.axis) - 1) < 1e-12, "fixed axis is unit length");
  check(fullRows.length === expectedObservations, "full-overlap observation count");
  check(partial.observations === full.observations && nested.observations === full.observations, "designs have equal observation counts");
  check(full.cellsWithWithinCellRedshiftContrast === full.surveyDirectionCalibrationCells, "full design has within-cell contrast everywhere");
  check(partial.cellsWithWithinCellRedshiftContrast === full.cellsWithWithinCellRedshiftContrast, "two-bin design retains within-cell redshift contrast");
  check(nested.cellsWithWithinCellRedshiftContrast === 0, "nested design has no within-cell redshift contrast");
  check(full.designMatrixRank === full.maximumRank && partial.designMatrixRank === partial.maximumRank, "overlap designs identify geometry amplitude");
  check(nested.designMatrixRank === nested.surveyDirectionCalibrationCells, "nested geometry template is absorbed by cell offsets");
  check(nestedPairDifference === 0, "nested geometry and calibration-only worlds are exactly paired");
  check(full.expectedGeometryAmplitudeSeMag < partial.expectedGeometryAmplitudeSeMag, "broader within-cell contrast improves design precision");
  check(nested.expectedGeometryAmplitudeSeMag === null, "nested geometry precision is unidentified");
  check(nestedRows.length === expectedObservations, "nested observation count");

  return {
    schema: "asap-geometry-overlap-control/1",
    title: "Synthetic survey-overlap and directional-calibration identifiability control",
    status: "exploratory synthetic design study; no real data or physical cosmology forward model",
    model: "distance-modulus residual = geometry amplitude × fixed-axis dipole × redshift shape + one free calibration offset per survey-direction cell + independent Gaussian noise",
    config: CONFIG,
    designs: {
      full_overlap: full,
      two_bin_contrast: partial,
      nested_one_bin: nested
    },
    exactNestedGeometryVersusCalibrationOnlyMaxDifferenceMag: nestedPairDifference,
    interpretation: "Within-cell redshift contrast identifies the synthetic amplitude after survey-direction offsets are removed. In the one-bin-per-survey nested limit, the geometry column is exactly in the span of those offsets.",
    softwareAssertions: assertions,
    caveat: "The templates and calibration structure are chosen design probes, not predictions from a metric or observed survey. The reported standard errors assume the fixed Gaussian noise model."
  };
}

process.stdout.write(`${JSON.stringify(run(), null, 2)}\n`);
