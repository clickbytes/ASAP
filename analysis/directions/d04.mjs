import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';

const sourcePath = 'results/source-proper-time-budget.json';
const source = readFileSync(sourcePath, 'utf8').replace(/\r\n/g, '\n');
const input = JSON.parse(source);
const digest = createHash('sha256').update(source).digest('hex');
assert.equal(digest, '2ce13488aeafe0aaac986cedcdda8fd204679475d35fb013a34b9fa14418c6ce');
assert.equal(input.protocol, 'P-0090');
const {
  weak_patch_scenarios: rows,
  differential_slope_dex_per_gyr: slope,
} = input;

const endpointFields = [
  'observed_z',
  'escape_speed_km_s',
  'emission_speed_km_s',
  'line_of_sight_fraction',
];
const groups = new Map();
for (const row of rows) {
  const endpoint = Object.fromEntries(endpointFields.map(field => [field, row[field]]));
  const key = JSON.stringify(endpoint);
  if (!groups.has(key)) groups.set(key, { endpoint, histories: [] });
  groups.get(key).histories.push(row);

  const assignment = row.emission_assignment_difference_years;
  const accumulation = row.clock_accumulation_difference_years;
  const combined = row.combined_clock_difference_years;
  assert.ok(Math.abs(combined - (assignment + accumulation)) < 1e-8);
  assert.ok(Math.abs(row.clock_accumulation_difference_dex - slope * accumulation / 1e9) < 1e-15);
  assert.ok(accumulation <= 0);
}
assert.equal(rows.length, 448);
assert.equal(groups.size, 112);

const spans = [];
for (const { endpoint, histories } of groups.values()) {
  histories.sort((a, b) => a.dilated_clock_time_fraction - b.dilated_clock_time_fraction);
  assert.deepEqual(histories.map(row => row.dilated_clock_time_fraction), [0, 0.1, 0.5, 1]);
  const [unexposed, , , fullyExposed] = histories;
  assert.ok(unexposed.clock_accumulation_difference_years === 0);
  for (const row of histories) {
    assert.equal(row.inferred_cosmological_z, unexposed.inferred_cosmological_z);
    assert.equal(row.assigned_lookback_gyr, unexposed.assigned_lookback_gyr);
    assert.equal(row.emission_assignment_difference_years, unexposed.emission_assignment_difference_years);
    assert.ok(Math.abs(row.clock_accumulation_difference_years -
      fullyExposed.clock_accumulation_difference_years * row.dilated_clock_time_fraction) < 1e-8);
  }
  const spanYears = unexposed.clock_accumulation_difference_years -
    fullyExposed.clock_accumulation_difference_years;
  const spanDex = fullyExposed.clock_accumulation_difference_dex -
    unexposed.clock_accumulation_difference_dex;
  if (endpoint.escape_speed_km_s === 0 && endpoint.emission_speed_km_s === 0) {
    assert.equal(spanYears, 0);
    assert.ok(histories.every(row => row.combined_clock_difference_years === 0));
  }
  spans.push({ endpoint, spanYears, spanDex, unexposed, fullyExposed });
}

function isReversal(row) {
  const assignment = row.emission_assignment_difference_years;
  const combined = row.combined_clock_difference_years;
  return Math.sign(assignment) * Math.sign(combined) < 0;
}

function isSmaller(row) {
  return Math.abs(row.combined_clock_difference_years) < Math.abs(row.emission_assignment_difference_years);
}

function describe(rows) {
  return {
    rows: rows.length,
    rows_with_nonzero_accumulation: rows.filter(row => row.clock_accumulation_difference_years !== 0).length,
    rows_with_strict_sign_reversal: rows.filter(isReversal).length,
    rows_with_strictly_smaller_magnitude: rows.filter(isSmaller).length,
    rows_with_both: rows.filter(row => isReversal(row) && isSmaller(row)).length,
  };
}

const strongest = spans.reduce((best, group) => group.spanYears > best.spanYears ? group : best);
const byObservedZ = [...new Set(rows.map(row => row.observed_z))].map(observedZ => {
  const atZ = spans.filter(group => group.endpoint.observed_z === observedZ);
  return {
    observed_z: observedZ,
    endpoint_groups: atZ.length,
    nonzero_span_groups: atZ.filter(group => group.spanYears > 0).length,
    maximum_span_years: Math.max(...atZ.map(group => group.spanYears)),
    maximum_span_dex: Math.max(...atZ.map(group => group.spanDex)),
    ...describe(rows.filter(row => row.observed_z === observedZ)),
  };
});

console.log(JSON.stringify({
  status: 'exploratory audit of saved synthetic scenarios',
  input: {
    path: sourcePath,
    sha256_after_crlf_to_lf: digest,
    differential_slope_dex_per_gyr: slope,
  },
  grid: {
    endpoint_groups: groups.size,
    nonzero_span_groups: spans.filter(group => group.spanYears > 0).length,
    groups_with_a_strict_sign_reversal: [...groups.values()].filter(group => group.histories.some(isReversal)).length,
    groups_with_a_strictly_smaller_magnitude: [...groups.values()].filter(group => group.histories.some(isSmaller)).length,
    ...describe(rows),
  },
  by_observed_z: byObservedZ,
  strongest_pair: {
    endpoint: strongest.endpoint,
    proper_time_span_years: strongest.spanYears,
    fixed_rate_ratio_span_dex: strongest.spanDex,
    worst_case_endpoint_only_error_lower_bound_years: strongest.spanYears / 2,
    worst_case_endpoint_only_error_lower_bound_dex: strongest.spanDex / 2,
    histories: [strongest.unexposed, strongest.fullyExposed],
  },
}, null, 2));
