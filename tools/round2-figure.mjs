// Plot the published contrasts only. No raw galaxy rows or refits.
import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const read = name => JSON.parse(readFileSync(new URL('../analysis/round2/' + name + '.json', import.meta.url)));
const a = read('03/multiplicity-result'), b = read('03/residual-result'), c = read('02/plate-result');
const roles = read('02/roles-result');
const rows = [
  ['All clean matches', '98,517 rows', a.raw_dex],
  ['Common support', '79,572 rows', a.common_support_unweighted_dex],
  ['Standardized classes', '377 strata', a.primary_dex, a.interval95_dex],
  ['Continuous adjustment', 'Within classes', b.designs.True.proxy_coefficient_dex, b.designs.True.interval95_dex],
  ['Plate adjustment', '1,886 plate intercepts', c.coefficients[3], c.interval95[3]],
];
const x = v => 300 + 50000 * v;
const parts = [
  '<svg xmlns="http://www.w3.org/2000/svg" width="1030" height="865" viewBox="0 0 1030 865" role="img" aria-labelledby="title desc">',
  '<title id="title">SDSS oxygen proxy by catalogue multiplicity</title>',
  '<desc id="desc">The raw difference falls from 0.01096 dex to 0.00194 dex with common support and adjustments. The registered comparison misses its 0.005 dex benchmark.</desc>',
  '<rect width="1030" height="865" fill="#ffffff"/>',
  '<g font-family="Arial, Helvetica, sans-serif" fill="#18384b" font-size="16">',
  '<text x="32" y="40" font-weight="bold" font-size="26">Oxygen proxy difference by catalogue multiplicity</text>',
  '<text x="32" y="70">Multirow minus singleton in dex, using the same SDSS source catalogue</text>',
];
for (let i=0; i<=12; i+=2) {
  const pos=x(i/1000);
  parts.push(`<path d="M${pos} 115v292" stroke="${i===0?'#687c88':'#dce4e8'}"/>`,
    `<text x="${pos}" y="429" text-anchor="middle">${(i/1000).toFixed(3)}</text>`);
}
parts.push('<path d="M550 113v294" stroke="#984514" stroke-width="2" stroke-dasharray="6 4"/>',
  '<text x="550" y="105" text-anchor="middle" fill="#984514">P-0128 benchmark · 0.005</text>');
rows.forEach(([label, sub, value, interval], i)=>{
  const y=142+i*59, color=i===2?'#116857':'#275982';
  assert.ok(value>=0 && value<.012);
  parts.push(`<text x="32" y="${y-1}" font-weight="bold">${label}</text>`,
    `<text x="32" y="${y+19}" fill="#506471" font-size="14">${sub}</text>`);
  if(interval) {
    const [l,h]=interval.map(x);
    assert.ok(l<x(value) && x(value)<h);
    parts.push(`<path d="M${l} ${y}H${h} M${l} ${y-7}v14 M${h} ${y-7}v14" fill="none" stroke="${color}" stroke-width="3"/>`);
  }
  parts.push(`<circle cx="${x(value)}" cy="${y}" r="6" fill="${interval?color:'white'}" stroke="${color}" stroke-width="3"/>`,
    `<text x="998" y="${y+5}" text-anchor="end" font-weight="bold">+${value.toFixed(5)}</text>`);
});
parts.push('<text x="32" y="467">Bars show 95% spatial jackknife intervals. Open points are descriptive means without intervals.</text>',
  '<text x="32" y="492">Only the standardized comparison tests the benchmark. The other rows reuse the same data.</text>',
  '<path d="M32 517H998" stroke="#adbdc8"/>',
  '<text x="32" y="554" font-weight="bold" font-size="24">Do both catalogue roles show the same difference?</text>',
  '<text x="32" y="580">Exploratory plate-adjusted contrasts in dex with paired 95% intervals. The scale changes below.</text>');
const rx = v => 500 + 40000 * v;
for (let i=-4; i<=10; i+=2) {
  const pos=rx(i/1000);
  parts.push(`<path d="M${pos} 606v166" stroke="${i===0?'#344d5c':'#dce4e8'}" stroke-width="${i===0?2:1}"/>`,
    `<text x="${pos}" y="795" text-anchor="middle">${(i/1000).toFixed(3)}</text>`);
}
['Reference minus singleton','Other minus singleton','Other minus reference'].forEach((label,i)=>{
  const y=630+i*57, [l,h]=roles.interval95[3*i].map(rx), value=roles.coefficients[3*i];
  assert.ok(l < rx(value) && rx(value) < h);
  parts.push(`<text x="32" y="${y+5}" font-weight="bold">${label}</text>`,
    `<path d="M${l} ${y}H${h} M${l} ${y-7}v14 M${h} ${y-7}v14" fill="none" stroke="#275982" stroke-width="3"/>`,
    `<circle cx="${rx(value)}" cy="${y}" r="7" fill="#275982"/>`,
    `<text x="998" y="${y+5}" text-anchor="end" font-weight="bold">${value>0?'+':''}${value.toFixed(5)}</text>`);
});
parts.push('<text x="32" y="837">A reference is the row named by the group catalogue. Its physical location within the group is uncertain.</text>',
  '</g></svg>');
const svg=parts.join('\n')+'\n';
if (process.argv.includes('--check')) {
  assert.equal(svg, readFileSync(new URL('../docs/round2/oxygen.svg', import.meta.url),'utf8').replaceAll('\r\n','\n'));
} else process.stdout.write(svg);
