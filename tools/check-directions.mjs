// Reproduce the compact I-0128 research record from the six separate audit scripts.
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {readFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';

const root = fileURLToPath(new URL('../', import.meta.url));
const run = name => JSON.parse(execFileSync(process.execPath, ['analysis/directions/' + name + '.mjs'],
  {cwd: root, encoding: 'utf8'}));
const [clock, sky, chemistry, gravity, scales, lines, limit, replay] =
  ['d01', 'd02', 'd03', 'd04', 'd05', 'd06', 'curvature-bound', 'discovery-replay'].map(run);

assert.equal(limit.threshold_Gyr_per_Gly2, scales.curvature[0].threshold_Gyr_per_Gly2);
assert.equal(limit.magnitude_Gyr_per_Gly2, -scales.curvature[0].ideal_lambda_Gyr_per_Gly2);
assert.equal(limit.target_ruled_out, true);
assert.ok(Math.abs(limit.discovery_probability_upper - 0.19536108858075) < 1e-9);
assert.equal(replay.discovery, scales.saved_stages['I-0007'].R1.discovery.count);
assert.equal(sky.paired.length, 24);
assert.ok(sky.paired.every(r => r.hemisphereStressMinimum === 0));
for (const tracer of [lines.oxygen, lines.sulfur]) {
  assert.equal(tracer.signChangeAmongTestedSummaries, false);
}
const range = rows => [rows.worst.value, rows.best.value];
const gain = row => row.equal_volume.gain_nats_per_label;
const record = {
  iteration: 'I-0128', status: 'retrospective diagnostics and synthetic controls',
  clock_slopes_synthetic: Object.fromEntries(clock.controls.map(c => [c.name,
    Object.fromEntries(Object.entries(c.fitted).map(([k, v]) => [k, Number(v.toFixed(12))]))])),
  hemisphere_residual_fraction_by_depth_model: Object.fromEntries(
    Object.entries(sky.scenarioSummary).map(([key, row]) => [key, range(row.minimumRetention)])),
  tng_simulation: {
    all_volumes: chemistry.all_volumes,
    equal_volume_gain_nats_per_label_by_omitted_cv: Object.fromEntries(
      chemistry.omitted_volume.map(row => [row.omitted_cv, gain(row)])),
  },
  weak_patch: {grid: gravity.grid, largest_span_years: gravity.strongest_pair.proper_time_span_years},
  curvature_bound: limit,
  discovery_replay: replay,
  masked_line_gain_in_Hbeta_units: {
    oxygen: lines.oxygen.full, sulfur: lines.sulfur.full,
    sulfur_omit_GS_middle: lines.sulfur.omitCells['GS/middle'],
    sulfur_GS_middle_contribution_fraction: lines.sulfur.gsMiddleShareOfEqualCellGain,
  },
};
// Round reported numbers only. Calculations and scientific checks above use full precision.
const json = JSON.stringify(record, (_, x) => {
  if (typeof x !== 'number') return x;
  assert.ok(Number.isFinite(x));
  return Number(x.toPrecision(10));
}, 2);
if (process.argv.includes('--json')) {
  console.log(json);
} else {
  const saved = new URL('../results/directions-0128.json', import.meta.url);
  assert.deepEqual(JSON.parse(json), JSON.parse(readFileSync(saved, 'utf8')));
  console.log('Six direction audits, curvature bound and discovery replay match I-0128.');
}
