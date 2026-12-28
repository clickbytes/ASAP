import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';

const paths = [
  'protocols/P-0004.md', 'protocols/P-0005.md',
  'analysis/fractal/b4f1.mjs', 'analysis/fractal/b4f2.mjs',
  'results/fractal/b4f1.json', 'results/fractal/b4f2.json',
  'iterations/I-0007.md', 'iterations/I-0008.md',
];
const inputs = Object.fromEntries(paths.map(path => [
  path, readFileSync(new URL(`../../${path}`, import.meta.url), 'utf8').replaceAll('\r\n', '\n'),
]));
const hashes = Object.fromEntries(paths.map(path => [
  path, createHash('sha256').update(inputs[path]).digest('hex'),
]));
const local = JSON.parse(inputs['results/fractal/b4f1.json']);
const pooled = JSON.parse(inputs['results/fractal/b4f2.json']);
const { scales, b, base, minSNR, noise, minPerScale } = local.config;
assert.deepEqual({ scales, b, minSNR, noise, minPerScale }, {
  scales: [0.7, 1.4], b: [0.012, 0.018], minSNR: 5, noise: 0.001, minPerScale: 3,
});

const center = [3, 0, 4]; // Existing noiseless P-0004 implementation control.
const rows = ['discovery', 'holdout'].flatMap((part, fieldIndex) => {
  const patches = local.patches.filter(patch => patch.part === part);
  assert.equal(patches.length, 4);
  const lambda = -2 * b[fieldIndex];
  const scalar = x => base[fieldIndex] - b[fieldIndex] *
    x.reduce((sum, coordinate, axis) => sum + (coordinate - center[axis]) ** 2, 0);

  return scales.map(h => {
    // Independent diagonal finite-difference check on the original R1 scalar;
    // its Hessian is isotropic, so each diagonal equals transverse curvature.
    for (const { x } of patches) {
      for (let axis = 0; axis < x.length; axis++) {
        const offset = step => x.map((coordinate, i) => coordinate + (i === axis ? step : 0));
        const curvature = (scalar(offset(h)) - 2 * scalar(x) + scalar(offset(-h))) / h ** 2;
        assert.ok(Math.abs(curvature - lambda) < 1e-12);
      }
    }

    const threshold = minSNR * Math.sqrt(6) * noise / h ** 2;
    const magnitude = Math.abs(lambda);
    return {
      part, field: ['A', 'B'][fieldIndex], spacing_Gly: h,
      ideal_lambda_Gyr_per_Gly2: lambda,
      threshold_Gyr_per_Gly2: threshold,
      margin_Gyr_per_Gly2: magnitude - threshold,
      ideal_magnitude_over_threshold: magnitude / threshold,
      ideal_curvature_passes: magnitude >= threshold,
    };
  });
});
assert.deepEqual(rows.map(row => row.ideal_curvature_passes), [false, true, true, true]);
assert.equal(rows[0].threshold_Gyr_per_Gly2 / rows[1].threshold_Gyr_per_Gly2, 4);

const stageCounts = (result, stages, expected) => {
  const paired = Object.fromEntries(['R1', 'F-shared'].map(scenario => {
    const saved = result.scenarios[scenario];
    assert.equal(saved.n, 400);
    assert.deepEqual(stages.map(stage => saved[stage].count), expected);
    return [scenario, { n: saved.n, ...Object.fromEntries(stages.map(stage => [stage, saved[stage]])) }];
  }));
  assert.deepEqual(paired.R1, paired['F-shared']);
  return paired;
};

assert.equal(local.performance_gates.R1_at_least_80pct, false);
assert.equal(pooled.performance_gates.R1_at_least_80pct, true);

console.log(JSON.stringify({
  scope: 'Exploratory calculation on frozen synthetic inputs and saved counts',
  input_sha256_crlf_to_lf: hashes,
  curvature: rows,
  saved_stages: {
    'I-0007': stageCounts(local, ['naive', 'discovery', 'guarded'], [400, 77, 76]),
    'I-0008': stageCounts(pooled, ['discovery', 'guarded'], [400, 400]),
  },
}, null, 2));
