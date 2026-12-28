import assert from 'node:assert/strict';

const decay = Math.LN2 / 4.5;
const bins = 16_384;
const horizons = [0, 1, 4.5, 9];
const scenarios = horizons.flatMap(elapsed =>
  [0, 0.1, 0.3].flatMap(source =>
    [0, 0.05, 0.2].map(loss => {
      const removal = decay + loss;
      const surviving = Math.exp(-removal * elapsed);
      const supplied = source * -Math.expm1(-removal * elapsed) / removal;
      const step = elapsed / bins;
      let midpointSupply = 0;
      for (let bin = 0; bin < bins; bin++) {
        midpointSupply += source * step * Math.exp(-removal * (bin + 0.5) * step);
      }
      assert.ok(Math.abs(midpointSupply - supplied) <= 1e-8);
      const closed = Math.exp(-decay * elapsed);
      const total = surviving + supplied;
      return {elapsed, source, loss, surviving, supplied, total, closed,
        absoluteError: Math.abs(closed - total)};
    })));

assert.ok(scenarios.filter(row => row.elapsed === 0).every(row => row.total === 1));
const halfLife = scenarios.find(row => row.elapsed === 4.5 && row.source === 0 && row.loss === 0);
assert.ok(Math.abs(halfLife.total - 0.5) <= 1e-12);
const summary = horizons.map(elapsed => {
  const rows = scenarios.filter(row => row.elapsed === elapsed);
  return {elapsed, count: rows.length, min: Math.min(...rows.map(row => row.total)),
    max: Math.max(...rows.map(row => row.total)),
    maxAbsoluteError: Math.max(...rows.map(row => row.absoluteError))};
});

console.log(JSON.stringify({scope: 'Synthetic grid', bins, summary,
  closedForecastFailure: summary.find(row => row.elapsed === 4.5).maxAbsoluteError > 0.1,
  scenarios}, null, 2));
