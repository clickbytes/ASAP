// P-0124. Analytic diagnostic for the frozen stencil under the stated Gaussian model.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';

function pinned(file, digest) {
  const text = readFileSync(new URL('../../' + file, import.meta.url), 'utf8').replaceAll('\r\n', '\n');
  assert.equal(createHash('sha256').update(text).digest('hex'), digest);
  return text;
}
pinned('analysis/fractal/b4f1.mjs', '117977fd148bdd9593f5becea74538a38336345194b58c3ecb9969069bf7f9f2');
const saved = JSON.parse(pinned('results/fractal/b4f1.json',
  '916624ef5f763dfaed4501ecefd6929307a44d704d5d7a13cc423d19dfa26172'));
const {scales: [h], noise, b: [b], minSNR, minPerScale} = saved.config;
assert.equal(h, 0.7);
assert.equal(minPerScale, 3);
assert.equal(saved.patches.filter(p => p.part === 'discovery').length, 4);

const sum = a => a.reduce((s, v) => s + v, 0);
const near = (x, y) => assert.ok(Math.abs(x - y) < 1e-12, [x, y].join(' vs '));

// Exact stencil response to a single unit perturbation, in units of h = sigma = 1.
function response(u, index) {
  let k = 0;
  const read = () => Number(k++ === index);
  const center = read();
  const g = [], K = Array.from({length: 3}, () => [0, 0, 0]);
  for (let i = 0; i < 3; i++) {
    const plus = read(), minus = read();
    g.push((plus - minus) / 2);
    K[i][i] = plus + minus - 2 * center;
    for (let j = 0; j < i; j++) {
      K[i][j] = K[j][i] = (read() - read() - read() + read()) / 4;
    }
  }
  assert.equal(k, 19);
  const trace = sum(K.map((row, i) => row[i]));
  const along = sum(K.map((row, i) => u[i] * sum(row.map((v, j) => v * u[j]))));
  return {lambda: (trace - along) / 2, g};
}

for (const vector of [[1, 0, 0], [1, 1, 1], [1, -2, 3]]) {
  const u = vector.map(x => x / Math.hypot(...vector));
  const terms = Array.from({length: 19}, (_, i) => response(u, i));
  near(sum(terms.map(t => t.lambda ** 2)), (37 + 3 * sum(u.map(x => x ** 4))) / 8);
  for (let j = 0; j < 3; j++) {
    near(sum(terms.map(t => t.lambda * t.g[j])), 0);
  }
}

// Numerical evaluation only. The exact normal-tail expression defines the bound.
function normalTail(x) {
  assert.ok(x >= 0 && x < 12);
  const n = 32768, step = (20 - x) / n;
  const density = z => Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI);
  let integral = density(x) + density(20);
  for (let i = 1; i < n; i++) integral += (i % 2 ? 4 : 2) * density(x + i * step);
  return integral * step / 3;
}
near(normalTail(0), .5);
const threshold = minSNR * Math.sqrt(6) * noise / h ** 2;
const magnitude = 2 * b;
assert.ok(threshold > magnitude); // both tails increase with standard deviation
const sdMax = Math.sqrt(5) * noise / h ** 2;
const nearTail = normalTail((threshold - magnitude) / sdMax);
const farTail = normalTail((threshold + magnitude) / sdMax);
const p = nearTail + farTail;
const bound = 4 * p ** 3 * (1 - p) + p ** 4;
console.log(JSON.stringify({
  protocol: 'P-0124', scope: 'population probability under P-0004 independent Gaussian errors',
  h_Gly: h, magnitude_Gyr_per_Gly2: magnitude, threshold_Gyr_per_Gly2: threshold,
  max_sd_Gyr_per_Gly2: sdMax, near_tail: nearTail, opposite_tail: farTail,
  patch_probability_upper: p, discovery_probability_upper: bound,
  original_target: .8, target_ruled_out: bound < .8
}, null, 2));
