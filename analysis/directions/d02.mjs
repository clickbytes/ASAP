import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';

const input = 'results/act-offset-distance-identifiability.json';
const normalized = readFileSync(input, 'utf8').replaceAll('\r\n', '\n');
const sha256 = createHash('sha256').update(normalized, 'utf8').digest('hex');
assert.equal(sha256, '95d17c6ddf56da29a7f5f8d31b90490877dfdf4056574b0d0f53402b0c2b54a0');
const source = JSON.parse(normalized);

function close(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-10, `${actual} != ${expected}`);
}

function shapeFraction(dot) {
  assert.ok(dot >= -1 && dot <= 1);
  return Math.sqrt((1 - dot) * (1 + dot));
}

function verifyProjection(space) {
  const { projected_template_norms: norms, normalized_signed_dot: dot } = space;
  const fraction = shapeFraction(dot);
  assert.ok(dot > 0);
  assert.equal(space.reciprocal_fits.length, 2);
  for (const [index, fit] of space.reciprocal_fits.entries()) {
    const other = 1 - index;
    assert.equal(fit.signal_displacement_c_over_H0, source.displacements_c_over_H0[index]);
    assert.equal(fit.alternative_displacement_c_over_H0, source.displacements_c_over_H0[other]);
    close(fit.alternative_fitted_amplitude, dot * norms[index] / norms[other]);
    close(fit.free_amplitude_residual_norm, norms[index] * fraction);
    close(fit.nonnegative_amplitude_residual_norm, fit.free_amplitude_residual_norm);
  }
  close(space.minimum_reciprocal_residual, Math.min(...norms) * fraction);
  close(space.minimum_reciprocal_residual, space.reciprocal_fits[0].free_amplitude_residual_norm);
  return fraction;
}

// Collinear templates lose all shape separation. Orthogonal templates keep it.
assert.equal(shapeFraction(1), 0);
assert.equal(shapeFraction(-1), 0);
assert.equal(shapeFraction(0), 1);
assert.equal(source.protocol, 'P-0086');
assert.equal(source.status, 'scored');
assert.deepEqual(source.displacements_c_over_H0, [0.1, 0.5]);
assert.equal(source.axis_results.length, 6);

const scenarios = ['fixed', 'mass_scaled'];
const seeds = [0.01, 0.02];
const paired = source.axis_results.flatMap(({ outward_icrs_axis: axis, comparisons }) => {
  assert.equal(comparisons.length, seeds.length * scenarios.length);
  return seeds.flatMap(seed => scenarios.map(scenario => {
    const matches = comparisons.filter(row =>
      row.seed_scale_factor === seed && row.optical_depth_scenario === scenario);
    assert.equal(matches.length, 1);
    const { cluster_space: cluster, hemisphere_pair_space: hemisphere } = matches[0];
    const clusterShape = verifyProjection(cluster);
    const hemisphereShape = verifyProjection(hemisphere);
    const clusterMinimum = cluster.minimum_reciprocal_residual;
    const hemisphereMinimum = hemisphere.minimum_reciprocal_residual;
    const directionalRetention = hemisphere.reciprocal_fits.map((fit, index) => {
      const full = cluster.reciprocal_fits[index].free_amplitude_residual_norm;
      assert.ok(full > 0 && fit.free_amplitude_residual_norm <= full);
      return fit.free_amplitude_residual_norm / full;
    });
    const minimumRetention = hemisphereMinimum / clusterMinimum;
    const normRetention = Math.min(...hemisphere.projected_template_norms)
      / Math.min(...cluster.projected_template_norms);
    const shapeRetention = hemisphereShape / clusterShape;
    close(minimumRetention, normRetention * shapeRetention);
    return {
      axis, seed, scenario, clusterMinimum, hemisphereMinimum, minimumRetention,
      directionalRetention, normRetention, shapeRetention, clusterShape, hemisphereShape,
      clusterStressMinimum: Math.min(...cluster.reciprocal_fits.map(fit => fit.hypothetical_error_lower_bound)),
      hemisphereStressMinimum: Math.min(...hemisphere.reciprocal_fits.map(fit => fit.hypothetical_error_lower_bound)),
    };
  }));
});
assert.deepEqual(source.axis_results.map(row => row.outward_icrs_axis.join(',')).sort(),
  ['1,0,0', '-1,0,0', '0,1,0', '0,-1,0', '0,0,1', '0,0,-1'].sort());

function extrema(rows, value) {
  const sorted = rows.map(row => ({ axis: row.axis, seed: row.seed, value: value(row) }))
    .sort((left, right) => left.value - right.value);
  return { worst: sorted[0], best: sorted.at(-1) };
}

const scenarioSummary = Object.fromEntries(scenarios.map(scenario => {
  const rows = paired.filter(row => row.scenario === scenario);
  return [scenario, {
    clusterMinimum: extrema(rows, row => row.clusterMinimum),
    hemisphereMinimum: extrema(rows, row => row.hemisphereMinimum),
    minimumRetention: extrema(rows, row => row.minimumRetention),
    directionalRetention: source.displacements_c_over_H0.map((displacement, index) => ({
      displacement,
      ...extrema(rows, row => row.directionalRetention[index]),
    })),
    normRetention: extrema(rows, row => row.normRetention),
    shapeRetention: extrema(rows, row => row.shapeRetention),
  }];
}));

const opticalDepthComparison = paired.filter(row => row.scenario === 'fixed').map(fixed => {
  const scaled = paired.find(row => row.axis === fixed.axis && row.seed === fixed.seed
    && row.scenario === 'mass_scaled');
  return {
    axis: fixed.axis,
    seed: fixed.seed,
    clusterRatio: scaled.clusterMinimum / fixed.clusterMinimum,
    hemisphereRatio: scaled.hemisphereMinimum / fixed.hemisphereMinimum,
    retentionRatio: scaled.minimumRetention / fixed.minimumRetention,
    normRetentionRatio: scaled.normRetention / fixed.normRetention,
    shapeRetentionRatio: scaled.shapeRetention / fixed.shapeRetention,
  };
});

console.log(JSON.stringify({
  input, sha256, inputLineEndings: 'CRLF normalized to LF',
  protocol: source.protocol, noiseMicrokelvin: source.assumed_independent_noise_uk,
  fitDisplacements: source.displacements_c_over_H0, scenarioSummary, paired,
  opticalDepthComparison,
}, null, 2));
