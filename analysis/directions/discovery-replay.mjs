// Retrospective R1 discovery diagnostic only. Keep the original file and draws fixed.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {runInNewContext} from 'node:vm';

const source = readFileSync(new URL('../fractal/b4f1.mjs', import.meta.url), 'utf8')
  .replaceAll('\r\n', '\n');
assert.equal(createHash('sha256').update(source).digest('hex'),
  '117977fd148bdd9593f5becea74538a38336345194b58c3ecb9969069bf7f9f2');
// The historical standalone script exports no API. Load only its pinned function
// definitions before simulate(), without invoking the scorer or its validation set.
const stop = source.indexOf('function simulate(');
assert.ok(stop > 0);
const original = {};
runInNewContext(source.slice(0, stop), original);
const c = original.config(), lc = original.cone(c), patches = original.anchors();
const checks = ['curvature', 'gradient', 'radius', 'tangential', 'mixed'];
const failurePatterns = {};
const hist = [0, 0, 0, 0, 0];
let discovered = 0, enoughFine = 0;
for (let i = 0; i < c.trials; i++) {
  const p = original.trialParams(c.seed + i, c);
  const rows = [];
  for (const patch of patches) {
    for (const h of c.scales) {
      if (patch.part !== 'discovery') {
        // Consume the same 19 Gaussian draws, without generating any field B values.
        for (let k = 0; k < 19; k++) original.gauss(p.noise);
        continue;
      }
      const {g, K} = original.stencil(x => {
        const l = lc.lookup(Math.hypot(...x)).lookback;
        return original.scalar('R1', x, 0, p, c) - l + c.noise * original.gauss(p.noise) + l;
      }, patch.x, h);
      const fit = original.inverse(patch.x, g, K, h, c);
      assert.ok(fit.center && Number.isFinite(fit.lambda));
      const passes = {
        curvature: Math.abs(fit.lambda) >= c.minSNR * Math.sqrt(6) * c.noise / (h * h),
        gradient: Math.hypot(...g) >= c.minSNR * c.noise / (Math.SQRT2 * h),
        radius: fit.D <= c.maxD,
        tangential: fit.tang <= c.maxSymmetry,
        mixed: fit.mix <= c.maxSymmetry,
      };
      const failed = checks.filter(key => !passes[key]);
      assert.equal(fit.eligible, failed.length === 0);
      if (h === c.scales[0]) {
        const key = failed.join('+') || 'pass';
        failurePatterns[key] = (failurePatterns[key] || 0) + 1;
      }
      rows.push({...fit, h, part: patch.part, passes});
    }
  }
  const fine = rows.filter(r => r.h === c.scales[0]);
  const n = fine.filter(r => r.passes.curvature).length;
  hist[n]++;
  if (fine.filter(r => r.eligible).length >= c.minPerScale) enoughFine++;
  if (original.gates(rows, c).discovery) {
    assert.ok(n >= c.minPerScale);
    discovered++;
  }
}
assert.equal(discovered, 77);
assert.equal(hist.reduce((s, n) => s + n), c.trials);
assert.equal(Object.values(failurePatterns).reduce((s, n) => s + n), 4 * c.trials);
console.log(JSON.stringify({
  scope: 'P-0004 R1 discovery only, retrospective replay of original seeds',
  trials: c.trials, fine_anchor_outcomes: failurePatterns,
  trials_by_number_passing_fine_curvature: hist,
  enough_fine_curvature: hist.slice(c.minPerScale).reduce((s, n) => s + n),
  enough_fine_eligible: enoughFine, discovery: discovered,
}, null, 2));
