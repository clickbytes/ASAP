import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';

const pinnedSources = {
  'analysis/des-observer-time-width.py': 'a21141db90eb10d9237d1078c3bc0ed0b528322e1864080eb27601bfc9cffd50',
  'analysis/des-rise-decline.py': '42cd0804d529e43998fd222575a05a9a96721f65a7ffabf34fd2f1659325916d',
  'analysis/des-deterministic-shape-control.py': 'c6f60386967fd53e5046ef8d9c7073b175bcdc0468b042b6e1513dcc08502555',
  'protocols/P-0116.md': 'ce69ca58f11980c7802af89d6b8f2508b7e6898b027164e590e03d590896ea61',
  'iterations/I-0118.md': 'ffa5db60d058114c08070537d1b3f68ca8fd15f6fff1f288dc8dd256b464f056',
};
for (const [path, expected] of Object.entries(pinnedSources)) {
  const contents = readFileSync(new URL(`../../${path}`, import.meta.url), 'utf8').replace(/\r\n/g, '\n');
  assert.equal(createHash('sha256').update(contents).digest('hex'), expected, path);
}

const arms = [
  { name: 'no_stretch', common: 0, differential: 0 },
  { name: 'pure_common', common: 1, differential: 0 },
  { name: 'common_plus_differential', common: 1, differential: 0.4 },
];
const fields = [0, 1, 2, 3, 4, 5];
const mean = values => values.reduce((sum, value) => sum + value, 0) / values.length;

function makeEvents({ common, differential }) {
  return fields.flatMap(field => Array.from({ length: 12 }, (_, sample) => {
    const z = (100 + 35 * sample + 4 * field) / 1000;
    const x = Math.log1p(z);
    const wavelengths = [4250, 5550].map(wavelength => wavelength / (1 + 0.1 * z));
    const widths = wavelengths.map(wavelength => {
      const wave = Math.log(wavelength / 5000);
      const stretch = common * x + 0.7 * wave + 0.006 * field;
      return [wave,
        Math.log(10) + stretch - differential * x / 2,
        Math.log(18) + stretch + differential * x / 2];
    });
    return { field, z, widths };
  }));
}

function centeredSums(points) {
  const averageX = mean(points.map(([x]) => x));
  const averageY = mean(points.map(([, y]) => y));
  return points.reduce(([xy, xx], [x, y]) => [
    xy + (x - averageX) * (y - averageY),
    xx + (x - averageX) ** 2,
  ], [0, 0]);
}

function fitSlope(events, widthValue) {
  let totalXY = 0;
  let totalXX = 0;
  for (const field of fields) {
    let trainXY = 0;
    let trainXX = 0;
    for (const event of events.filter(event => event.field !== field)) {
      const points = event.widths.map(([wave, rise, fall]) => [wave, widthValue(rise, fall)]);
      const [xy, xx] = centeredSums(points);
      trainXY += xy / points.length;
      trainXX += xx / points.length;
    }
    assert.ok(trainXX > 0);
    const wavelengthSlope = trainXY / trainXX;
    const held = events.filter(event => event.field === field).map(event => [
      Math.log1p(event.z),
      mean(event.widths.map(([wave, rise, fall]) => widthValue(rise, fall) - wavelengthSlope * wave)),
    ]);
    const [xy, xx] = centeredSums(held);
    totalXY += xy;
    totalXX += xx;
  }
  assert.ok(totalXX > 0);
  return totalXY / totalXX;
}

const widthValues = {
  rise: (rise) => rise,
  fall: (_, fall) => fall,
  geometric: (rise, fall) => (rise + fall) / 2,
  shape: (rise, fall) => fall - rise,
};
const tolerance = 1e-12;
function checkSlopes(expected, actual, bound) {
  for (const key of Object.keys(widthValues)) {
    assert.ok(Math.abs(actual[key] - expected[key]) < bound, `${key}: ${actual[key]} vs ${expected[key]}`);
  }
  assert.ok(Math.abs(actual.geometric - (actual.rise + actual.fall) / 2) < bound);
  assert.ok(Math.abs(actual.shape - (actual.fall - actual.rise)) < bound);
}

const inputs = arms.map(arm => ({ ...arm, events: makeEvents(arm) }));
const controls = inputs.map(({ name, common, differential, events }) => {
  const expected = { rise: common - differential / 2, fall: common + differential / 2,
    geometric: common, shape: differential };
  const fitted = Object.fromEntries(Object.entries(widthValues).map(([key, value]) => [key, fitSlope(events, value)]));
  checkSlopes(expected, fitted, tolerance);
  return { name, expected, fitted };
});

const output = {
  synthetic_only: true,
  fixture_sha256_utf8_json: createHash('sha256').update(JSON.stringify(inputs)).digest('hex'),
  reference_sha256_utf8_lf: pinnedSources,
  events_per_arm: inputs[0].events.length,
  bands_per_arm: inputs[0].events.reduce((sum, event) => sum + event.widths.length, 0),
  fields: fields.length,
  redshift_range: [inputs[0].events[0].z, inputs[0].events.at(-1).z],
  tolerance,
  controls,
};

process.stdout.write(`${JSON.stringify(output, null, 2)}\n`);
