import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';

const source = 'results/jades-spectrum-neighbors.json';
const contents = readFileSync(source, 'utf8').replace(/\r\n/g, '\n');
const sha256Lf = createHash('sha256').update(contents).digest('hex');
assert.equal(sha256Lf, 'e8beea439cc4a95cfbb55b1e043d27b09e287945711cd21e6ec7c758ef7f1d49');
const saved = JSON.parse(contents);
assert.equal(saved.protocol, 'P-0122');

const weightRules = {
  equalCell: () => 1,
  equalTarget: (cell) => cell.targets,
  equalFieldByTarget: (cell, cells) => cell.targets / cells
    .filter((other) => other.field === cell.field)
    .reduce((sum, other) => sum + other.targets, 0),
};

function estimate(cells, weight) {
  const weights = cells.map((cell) => weight(cell, cells));
  const total = weights.reduce((sum, value) => sum + value, 0);
  return cells.reduce((sum, cell, index) => sum + weights[index] / total * cell.gain, 0);
}

function summarize(cells) {
  return Object.fromEntries(Object.entries(weightRules).map(([name, weight]) => [
    name, estimate(cells, weight),
  ]));
}

function audit(record) {
  const cells = record.cells.map((cell) => ({
    id: `${cell.field}/${cell.redshift_bin}`,
    field: cell.field,
    targets: cell.targets,
    gain: cell.neighbor_mae - cell.physical_mae,
    savedPairedBootstrap95: cell.paired_bootstrap_95,
  }));
  assert.deepEqual(cells.map((cell) => cell.id), ['GN/low', 'GN/middle', 'GS/low', 'GS/middle']);
  assert.deepEqual(cells.map((cell) => cell.targets), [67, 31, 84, 37]);
  for (const [index, cell] of cells.entries()) {
    assert.ok(Math.abs(cell.gain - record.cells[index].physical_gain) < 1e-12);
  }
  const full = summarize(cells);
  assert.ok(Math.abs(full.equalCell - record.mean_physical_gain) < 1e-12);
  assert.equal(cells.filter((cell) => cell.gain > 0).length, record.physical_wins);
  const omitCells = Object.fromEntries(cells.map(({ id }) => [
    id, summarize(cells.filter((cell) => cell.id !== id)),
  ]));
  const omitFields = Object.fromEntries(['GN', 'GS'].map((field) => [
    field, summarize(cells.filter((cell) => cell.field !== field)),
  ]));
  const gains = cells.map((cell) => cell.gain);
  const mixtures = [full, ...Object.values(omitCells), ...Object.values(omitFields)];
  return {
    cells,
    full,
    omitCells,
    omitFields,
    signChangeAmongTestedSummaries: mixtures.some((summary) => Object.values(summary)
      .some((gain) => Math.sign(gain) !== Math.sign(full.equalCell))),
    allNonnegativeWeightRange: [Math.min(...gains), Math.max(...gains)],
  };
}

// Synthetic control: the small positive cell and large negative cell cancel by target.
const synthetic = [
  { field: 'a', targets: 1, gain: 3 },
  { field: 'b', targets: 3, gain: -1 },
];
assert.deepEqual(summarize(synthetic), { equalCell: 1, equalTarget: 0, equalFieldByTarget: 1 });
assert.deepEqual(summarize(synthetic.slice(1)), { equalCell: -1, equalTarget: -1, equalFieldByTarget: -1 });

const oxygen = audit(saved.results.oxygen);
const sulfur = audit(saved.results.sulfur);
// Oxygen has one positive cell. Concentrating the remaining weight on the least
// negative cell gives the lowest possible break-even share for the positive cell.
const oxygenGain = oxygen.cells[0].gain;
const leastNegative = Math.max(...oxygen.cells.slice(1).map((cell) => cell.gain));
assert.ok(oxygenGain > 0 && leastNegative < 0);

console.log(JSON.stringify({
  status: 'exploratory aggregate sensitivity audit',
  source,
  sha256Lf,
  gain: 'neighbor MAE minus calibrated physical MAE, in Hβ units',
  syntheticAssertions: 2,
  oxygen: { ...oxygen, minimumBreakEvenGnLowWeight: -leastNegative / (oxygenGain - leastNegative) },
  sulfur: { ...sulfur, gsMiddleShareOfEqualCellGain: sulfur.cells[3].gain / (4 * sulfur.full.equalCell) },
}, null, 2));
