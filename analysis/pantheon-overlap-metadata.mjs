// Metadata-only Pantheon+ survey/sky/redshift design audit.
// Only CID, IDSURVEY, zHD, RA, and DEC are parsed into variables.

import fs from "node:fs";
import path from "node:path";
import { createHash } from "node:crypto";
import { fileURLToPath } from "node:url";

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const INPUT = path.join(ROOT, ".git", "asap-session-inputs", "pantheon.dat");
const EXPECTED_SHA256 = "1CB0FC379EF066AFDC2FFD1857681CC478024570D8A3EBA284FB645775198CF8";
const ALLOWED_FIELDS = ["CID", "IDSURVEY", "zHD", "RA", "DEC"];
const REDSHIFT_EDGES = [0, 0.1, 0.2, 0.4, 0.8, 1.6, Infinity];
const REDSHIFT_LABELS = ["[0,.1)", "[.1,.2)", "[.2,.4)", "[.4,.8)", "[.8,1.6)", "[1.6,inf)"];
const REDSHIFT_SHAPE = [0.047619, 0.130435, 0.230769, 0.375, 0.545455, 0.666667];
const AXES = ["X", "Y", "Z"];
const SKY_SCHEMES = ["axis_hemispheres", "cartesian_octants"];

function redshiftBin(z) {
  for (let bin = 0; bin < REDSHIFT_EDGES.length - 1; bin += 1) {
    if (z >= REDSHIFT_EDGES[bin] && z < REDSHIFT_EDGES[bin + 1]) return bin;
  }
  return null;
}

function cartesian(raDegrees, decDegrees) {
  const ra = ((raDegrees % 360) + 360) % 360 * Math.PI / 180;
  const dec = decDegrees * Math.PI / 180;
  return [Math.cos(dec) * Math.cos(ra), Math.cos(dec) * Math.sin(ra), Math.sin(dec)];
}

function parseMetadata() {
  const buffer = fs.readFileSync(INPUT);
  const actualHash = createHash("sha256").update(buffer).digest("hex").toUpperCase();
  if (actualHash !== EXPECTED_SHA256) throw new Error(`Input SHA256 mismatch: ${actualHash}`);

  const lines = buffer.toString("utf8").split(/\r?\n/);
  const header = lines[0].trim().split(/\s+/);
  const indices = Object.fromEntries(ALLOWED_FIELDS.map((field) => [field, header.indexOf(field)]));
  if (ALLOWED_FIELDS.some((field) => indices[field] < 0)) throw new Error("Required metadata field missing from header");

  const rows = [];
  const invalidCounts = { missingCidOrSurvey: 0, invalidRedshift: 0, invalidCoordinates: 0 };
  for (let lineIndex = 1; lineIndex < lines.length; lineIndex += 1) {
    const line = lines[lineIndex].trim();
    if (!line) continue;
    const fields = line.split(/\s+/);
    // Whitelist extraction: all other table columns remain unused.
    const cid = fields[indices.CID];
    const survey = fields[indices.IDSURVEY];
    const z = Number(fields[indices.zHD]);
    const ra = Number(fields[indices.RA]);
    const dec = Number(fields[indices.DEC]);
    if (!cid || !survey) {
      invalidCounts.missingCidOrSurvey += 1;
      continue;
    }
    const zBin = Number.isFinite(z) ? redshiftBin(z) : null;
    if (zBin === null) {
      invalidCounts.invalidRedshift += 1;
      continue;
    }
    if (!Number.isFinite(ra) || !Number.isFinite(dec) || dec < -90 || dec > 90) {
      invalidCounts.invalidCoordinates += 1;
      continue;
    }
    rows.push({
      cid,
      survey,
      zBin,
      xyz: cartesian(ra, dec),
      sourceRow: lineIndex
    });
  }
  return { rows, actualHash, invalidCounts, sourceLineCount: lines.filter((line) => line.trim()).length - 1 };
}

function repeatSummary(rows) {
  const byCid = new Map();
  const byCidSurvey = new Map();
  for (const row of rows) {
    if (!byCid.has(row.cid)) byCid.set(row.cid, new Set());
    byCid.get(row.cid).add(row.survey);
    const key = `${row.cid}\u0000${row.survey}`;
    if (!byCidSurvey.has(key)) byCidSurvey.set(key, []);
    byCidSurvey.get(key).push(row);
  }
  const repeatedCidSurveyGroups = [...byCidSurvey.values()].filter((group) => group.length > 1);
  const repeatedGroupsWithZBinChanges = repeatedCidSurveyGroups.filter((group) => new Set(group.map((row) => row.zBin)).size > 1).length;
  const repeatedGroupsWithSkyCoordinateChanges = repeatedCidSurveyGroups.filter((group) => {
    const first = group[0].xyz;
    return group.some((row) => Math.hypot(...row.xyz.map((value, index) => value - first[index])) > 1e-12);
  }).length;
  return {
    uniqueCidCount: byCid.size,
    uniqueCidSurveyCount: byCidSurvey.size,
    repeatedCidRowsBeyondFirst: rows.length - byCidSurvey.size,
    repeatedCidSurveyGroupCount: repeatedCidSurveyGroups.length,
    cidsAppearingInMultipleSurveys: [...byCid.values()].filter((surveys) => surveys.size > 1).length,
    repeatedGroupsWithDifferentRedshiftBins: repeatedGroupsWithZBinChanges,
    repeatedGroupsWithDifferentSkyCoordinates: repeatedGroupsWithSkyCoordinateChanges,
    deduplication: "For the alternate repeat view, retain the first source row per CID × IDSURVEY; repeated CIDs across different surveys remain in their survey-specific cells."
  };
}

function deduplicateCidSurvey(rows) {
  const seen = new Set();
  return rows.filter((row) => {
    const key = `${row.cid}\u0000${row.survey}`;
    if (seen.has(key)) return false;
    seen.add(key);
    return true;
  });
}

function signs(xyz) { return xyz.map((value) => value >= 0 ? "+" : "-"); }

function cellFor(row, axisIndex, scheme) {
  const signBits = signs(row.xyz);
  return scheme === "axis_hemispheres" ? `${AXES[axisIndex]}${signBits[axisIndex]}` : signBits.join("");
}

function designAudit(rows, axisIndex, scheme, cidBalanced = false) {
  const cells = new Map();
  for (const row of rows) {
    const skyCell = cellFor(row, axisIndex, scheme);
    const key = `${row.survey}\u0000${skyCell}`;
    if (!cells.has(key)) cells.set(key, []);
    const angularSign = row.xyz[axisIndex] >= 0 ? 1 : -1;
    cells.get(key).push({
      survey: row.survey,
      zBin: row.zBin,
      x: angularSign * REDSHIFT_SHAPE[row.zBin],
      weight: cidBalanced ? row.cidWeight : 1
    });
  }

  let informationAfterCellOffsets = 0;
  let contrastedCells = 0;
  let cellsWithAtLeastThreeBins = 0;
  const cellSizes = [];
  const informationBySurvey = new Map();
  const supportHistogram = new Map();
  const rowsByRedshiftBin = new Array(REDSHIFT_SHAPE.length).fill(0);
  const surveyRowsByRedshiftBin = new Map();
  for (const row of rows) {
    rowsByRedshiftBin[row.zBin] += 1;
    if (!surveyRowsByRedshiftBin.has(row.survey)) surveyRowsByRedshiftBin.set(row.survey, new Array(REDSHIFT_SHAPE.length).fill(0));
    surveyRowsByRedshiftBin.get(row.survey)[row.zBin] += 1;
  }
  for (const observations of cells.values()) {
    const distinctBins = new Set(observations.map((observation) => observation.zBin));
    supportHistogram.set(distinctBins.size, (supportHistogram.get(distinctBins.size) ?? 0) + 1);
    if (distinctBins.size > 1) contrastedCells += 1;
    if (distinctBins.size > 2) cellsWithAtLeastThreeBins += 1;
    cellSizes.push(observations.length);
    const sumWeight = observations.reduce((sum, observation) => sum + observation.weight, 0);
    const meanX = observations.reduce((sum, observation) => sum + observation.weight * observation.x, 0) / sumWeight;
    for (const observation of observations) {
      const contribution = observation.weight * (observation.x - meanX) ** 2;
      informationAfterCellOffsets += contribution;
      informationBySurvey.set(observation.survey, (informationBySurvey.get(observation.survey) ?? 0) + contribution);
    }
  }
  const addsGeometryRank = informationAfterCellOffsets > 1e-12;
  const totalRows = [...cells.values()].reduce((sum, observations) => sum + observations.length, 0);
  const totalWeight = [...cells.values()].flat().reduce((sum, observation) => sum + observation.weight, 0);
  const surveyInfo = [...informationBySurvey.entries()].sort(([a], [b]) => a.localeCompare(b));
  const surveyInformationShares = informationAfterCellOffsets > 0
    ? Object.fromEntries(surveyInfo.map(([survey, value]) => [survey, Number((value / informationAfterCellOffsets).toFixed(8))]))
    : Object.fromEntries(surveyInfo.map(([survey]) => [survey, 0]));
  const concentration = informationAfterCellOffsets > 0
    ? surveyInfo.reduce((sum, [, value]) => sum + (value / informationAfterCellOffsets) ** 2, 0)
    : null;
  return {
    axis: AXES[axisIndex],
    skyCellScheme: scheme,
    weighting: cidBalanced ? "inverse global CID multiplicity" : "one per source row",
    observations: totalRows,
    totalDesignWeight: Number(totalWeight.toFixed(8)),
    surveySkyCells: cells.size,
    rowsByRedshiftBin: Object.fromEntries(REDSHIFT_LABELS.map((label, bin) => [label, rowsByRedshiftBin[bin]])),
    surveyRowsByRedshiftBin: Object.fromEntries([...surveyRowsByRedshiftBin.entries()].sort(([a], [b]) => a.localeCompare(b)).map(([survey, counts]) => [
      survey,
      Object.fromEntries(REDSHIFT_LABELS.map((label, bin) => [label, counts[bin]]))
    ])),
    surveySkyCellRedshiftSupportHistogram: Object.fromEntries([...supportHistogram.entries()].sort(([a], [b]) => a - b)),
    cellsWithWithinCellRedshiftContrast: contrastedCells,
    cellsWithAtLeastThreeRedshiftBins: cellsWithAtLeastThreeBins,
    minRowsPerSurveySkyCell: Math.min(...cellSizes),
    medianRowsPerSurveySkyCell: cellSizes.sort((a, b) => a - b)[Math.floor(cellSizes.length / 2)],
    maxRowsPerSurveySkyCell: Math.max(...cellSizes),
    designInformationAfterCellOffsets: Number(informationAfterCellOffsets.toFixed(8)),
    informationBySurvey: Object.fromEntries(surveyInfo.map(([survey, value]) => [survey, Number(value.toFixed(8))])),
    informationShareBySurvey: surveyInformationShares,
    informationConcentrationHhiAcrossSurveys: concentration === null ? null : Number(concentration.toFixed(8)),
    effectiveSurveyCountFromInformationShares: concentration === null ? null : Number((1 / concentration).toFixed(8)),
    nuisanceCellRank: cells.size,
    geometryColumnAddsRank: addsGeometryRank ? 1 : 0,
    designMatrixRank: cells.size + (addsGeometryRank ? 1 : 0)
  };
}

function allDesignAudits(rows, cidBalanced = false) {
  const result = [];
  for (let axis = 0; axis < AXES.length; axis += 1) {
    for (const scheme of SKY_SCHEMES) result.push(designAudit(rows, axis, scheme, cidBalanced));
  }
  return result;
}

function addCidBalanceWeights(rows) {
  const multiplicity = new Map();
  for (const row of rows) multiplicity.set(row.cid, (multiplicity.get(row.cid) ?? 0) + 1);
  return rows.map((row) => ({ ...row, cidWeight: 1 / multiplicity.get(row.cid) }));
}

function run() {
  const parsed = parseMetadata();
  const repeated = repeatSummary(parsed.rows);
  const deduplicated = deduplicateCidSurvey(parsed.rows);
  const cidBalanced = addCidBalanceWeights(parsed.rows);
  const rawAudits = allDesignAudits(parsed.rows);
  const deduplicatedAudits = allDesignAudits(deduplicated);
  const cidBalancedAudits = allDesignAudits(cidBalanced, true);
  const oneBinRows = cidBalanced.map((row) => ({ ...row, zBin: 0 }));
  const oneBinCounterfactual = allDesignAudits(oneBinRows, true);
  const checks = [
    parsed.actualHash === EXPECTED_SHA256,
    parsed.rows.length > 0,
    parsed.rows.length === rawAudits[0].observations,
    deduplicated.length === deduplicatedAudits[0].observations,
    rawAudits.length === 6 && deduplicatedAudits.length === 6,
    rawAudits.every((audit) => audit.designMatrixRank >= audit.nuisanceCellRank),
    deduplicatedAudits.every((audit) => audit.designMatrixRank >= audit.nuisanceCellRank),
    cidBalancedAudits.every((audit) => audit.designMatrixRank >= audit.nuisanceCellRank),
    oneBinCounterfactual.every((audit) => audit.designInformationAfterCellOffsets === 0 && audit.geometryColumnAddsRank === 0)
  ];
  if (checks.some((check) => !check)) throw new Error("Metadata design audit invariant failed");

  return {
    title: "Pantheon+ survey/sky/redshift overlap metadata audit",
    status: "metadata-only design audit; no magnitude, covariance, distance score, or empirical outcome read",
    input: {
      repositoryRelativePath: ".git/asap-session-inputs/pantheon.dat",
      sha256: parsed.actualHash,
      expectedSha256: EXPECTED_SHA256,
      parsedFieldsOnly: ALLOWED_FIELDS,
      nonemptySourceLines: parsed.sourceLineCount
    },
    metadataCounts: {
      validMetadataRows: parsed.rows.length,
      invalidOrOutOfRangeRows: parsed.invalidCounts,
      repeatSummary: repeated,
      repeatViews: ["all rows", "first row per CID × IDSURVEY"]
    },
    designDefinition: {
      redshiftBinEdges: REDSHIFT_EDGES.map((edge) => Number.isFinite(edge) ? edge : "infinity"),
      redshiftBinLabels: REDSHIFT_LABELS,
      preselectedAxes: { X: "cos(DEC) cos(RA)", Y: "cos(DEC) sin(RA)", Z: "sin(DEC)" },
      skyCellChoices: {
        axis_hemispheres: "two cells split by sign of the tested Cartesian component",
        cartesian_octants: "eight cells from the X/Y/Z coordinate signs"
      },
      designColumn: "tested-axis cell sign × fixed redshift-bin shape; nuisance columns are survey × sky-cell indicators",
      rankRule: "one additional rank iff the design column varies within at least one survey × sky cell"
    },
    designAudits: {
      allMetadataRows: rawAudits,
      firstRowPerCidSurvey: deduplicatedAudits,
      inverseGlobalCidMultiplicity: cidBalancedAudits,
      oneRedshiftBinZeroInformationCounterfactual: oneBinCounterfactual.map((audit) => ({
        axis: audit.axis,
        skyCellScheme: audit.skyCellScheme,
        designInformationAfterCellOffsets: audit.designInformationAfterCellOffsets,
        nuisanceCellRank: audit.nuisanceCellRank,
        geometryColumnAddsRank: audit.geometryColumnAddsRank,
        designMatrixRank: audit.designMatrixRank
      }))
    },
    cidBalanceDefinition: "Each source row receives weight 1 divided by the number of source rows for that CID across all survey IDs. This is a design sensitivity only, not a likelihood weight.",
    softwareChecksPassed: checks.length,
    reproducibility: "Run `node analysis/pantheon-overlap-metadata.mjs` from the repository root. The script verifies the pinned SHA256 before reading the allow-listed metadata fields."
  };
}

process.stdout.write(`${JSON.stringify(run(), null, 2)}\n`);
