import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';

const input = 'results/camels-tng-midpoint-density-transport.json';
const source = readFileSync(input, 'utf8').replace(/\r\n/g, '\n');
const sha256Lf = createHash('sha256').update(source).digest('hex');
assert.equal(sha256Lf, '317f56fce5da311051670005a951c74034768d54f1f5a1074ac852323171c84e');

const saved = JSON.parse(source);
const families = ['single_zone', 'mixture'];
const arms = ['direct', 'fixed_blend'];
const metrics = ['log_loss_nats_per_label', 'coverage_80', 'width_80_dex'];

function near(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-12, `${actual} differs from ${expected}`);
}

function weightedMean(values, weights) {
  const total = weights.reduce((sum, weight) => sum + weight, 0);
  return values.reduce((sum, value, index) => sum + value * weights[index], 0) / total;
}

// Synthetic arithmetic control: opposite gains cancel only with equal weights.
near(weightedMean([0.125, -0.125], [1, 1]), 0);
near(weightedMean([0.125, -0.125], [3, 1]), 0.0625);

assert.equal(saved.protocol, 'P-0117');
assert.equal(saved.status, 'scored');
assert.equal(saved.fixed_nine_line_mixture_weight, 0.4);
assert.deepEqual(saved.per_box_by_family.map(box => box.cv), [9, 10, 11]);
const boxes = saved.per_box_by_family.map((box, index) => {
  const retained = saved.common_retention.evaluation[index];
  assert.equal(box.cv, retained.cv);
  assert.equal(box.lineages, retained.retained_common_lineages);
  assert.equal(retained.draws_per_retained_lineage, 4);
  assert.equal(retained.all_case_families_and_fit_arms_share_retained_rows, true);
  return { ...box, labels: box.lineages * families.length * retained.draws_per_retained_lineage };
});

function summarize(subset, weights, caseFamilies = families) {
  const average = (arm, metric) => weightedMean(subset.map(box =>
    weightedMean(caseFamilies.map(family => box.metrics[arm][family][metric]),
      caseFamilies.map(() => 1))), weights);
  const directCoverage = average('direct', 'coverage_80');
  const blendCoverage = average('fixed_blend', 'coverage_80');
  return {
    gain_nats_per_label: average('direct', 'log_loss_nats_per_label') -
      average('fixed_blend', 'log_loss_nats_per_label'),
    direct_coverage_pct: 100 * directCoverage,
    blend_coverage_pct: 100 * blendCoverage,
    coverage_change_pp: 100 * (blendCoverage - directCoverage),
    direct_width_dex: average('direct', 'width_80_dex'),
    blend_width_dex: average('fixed_blend', 'width_80_dex'),
    width_change_dex: average('fixed_blend', 'width_80_dex') -
      average('direct', 'width_80_dex'),
  };
}

function byWeight(subset) {
  return {
    equal_volume: summarize(subset, subset.map(() => 1)),
    observed_label: summarize(subset, subset.map(box => box.labels)),
  };
}

for (const arm of arms) {
  for (const family of families) {
    for (const metric of metrics) {
      near(weightedMean(boxes.map(box => box.metrics[arm][family][metric]), [1, 1, 1]),
        saved.results.equal_box_mean_by_family[arm][family][metric]);
    }
  }
}

const perVolume = boxes.map(box => ({
  cv: box.cv,
  lineages: box.lineages,
  scored_label_instances: box.labels,
  ...summarize([box], [1]),
}));
for (const [index, box] of perVolume.entries()) {
  assert.equal(box.cv, saved.results.by_box[index].cv);
  near(box.gain_nats_per_label, saved.results.by_box[index].gain_vs_direct);
}
assert.equal(perVolume.filter(box => box.gain_nats_per_label > 0).length,
  saved.results.wins_across_boxes.direct);

const allVolumes = byWeight(boxes);
near(allVolumes.equal_volume.gain_nats_per_label, saved.results.pooled_gain_nats_per_label.direct);

console.log(JSON.stringify({
  status: 'exploratory reaggregation of simulated observations',
  input,
  sha256_lf: sha256Lf,
  per_volume: perVolume,
  all_volumes: allVolumes,
  omitted_volume: boxes.map(box => ({
    omitted_cv: box.cv,
    ...byWeight(boxes.filter(other => other.cv !== box.cv)),
  })),
  equal_volume_by_synthetic_case_family: Object.fromEntries(families.map(family =>
    [family, summarize(boxes, boxes.map(() => 1), [family])])),
}, null, 2));
