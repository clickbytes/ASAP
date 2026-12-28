// Conditional model only. Plot saved P-0135 intervals against the D04 envelope.
import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const load = name => JSON.parse(readFileSync(new URL('../analysis/round2/'+name+'.json',import.meta.url)));
const d=load('04/production-inverse'), inv=load('inventory');
assert.equal(d.synthetic_ratio,inv.final_ratio);
assert.equal(d.maximum_injected_slow_parent,1);
const [slow,fast]=d.half_lives_gyr, r=d.initial_ratio;
const bounds=t=>[r*2**(-t*(1/fast-1/slow)),r*(1+2**(-t/fast))/(1+2**(-t/slow))];
const x=t=>+(207+55*t).toFixed(2), y=v=>+(365-2450*v).toFixed(2);
bounds(5).forEach((v,i)=>assert(Math.abs(v-d.five_gyr_envelope[i])<1e-12));
const s=['<svg xmlns="http://www.w3.org/2000/svg" width="1030" height="742" viewBox="0 0 1030 742" role="img" aria-labelledby="title desc">',
'<title id="title">Two possible durations for the same synthetic isotope ratio</title>',
'<desc id="desc">The ratio 0.08 is attainable for 0.269 to 0.660 Gyr or after 8.931 Gyr. Calibrated inventory can rule out one branch.</desc>',
'<rect width="1030" height="742" fill="#ffffff"/>',
'<g font-family="system-ui, sans-serif" fill="#153447" font-size="16">',
'<text x="32" y="40" font-weight="700" font-size="25">One isotope ratio can fit two histories</text>',
'<text x="32" y="72">Synthetic population · fixed initial and injected ²³⁵U/²³⁸U = 0.10 · no transport or removal</text>'];
for(let t=0;t<=14;t+=2){
  s.push(`<path d="M${x(t)} 110V365 M${x(t)} 442V646" stroke="#d4dfe2"/>`,
         `<text x="${x(t)}" y="389" text-anchor="middle">${t}</text>`);
}
for(const v of [0,.025,.05,.075,.1]){
  s.push(`<path d="M207 ${y(v)}H977" stroke="#d4dfe2"/><text x="191" y="${y(v)+5}" text-anchor="end">${v.toFixed(3)}</text>`);
}
const paths=[0,1].map(i=>Array.from({length:281},(_,j)=>x(j/20)+','+y(bounds(j/20)[i])));
s.push(`<polygon points="${paths[1].join(' ')} ${paths[0].slice().reverse().join(' ')}" fill="#b9e6d9"/>`);
for(const i of [0,1])s.push(`<polyline points="${paths[i].join(' ')}" stroke="${i?'#10735e':'#254a71'}" stroke-width="3" fill="none"/>`);
s.push('<path d="M207 169H977" stroke="#aa450c" stroke-dasharray="7 4" stroke-width="2"/>',
'<text x="32" y="175" fill="#aa450c" font-weight="bold">0.080</text>',
'<text x="32" y="215">²³⁵U/²³⁸U</text>',
'<text x="480" y="260" font-weight="bold">Allowed with bounded additions</text>',
'<text x="540" y="338" fill="#254a71">Closed cohort at the lower edge</text>',
'<text x="32" y="425" font-size="18" font-weight="bold">Feasible proper durations at 0.080, in Gyr</text>');
const rows=[['Ratio only',d.allowed_duration_intervals_gyr],...inv.cases.map(c=>['S = '+c.slow_inventory.toFixed(2),c.allowed_proper_gyr])];
rows.forEach(([label,spans],j)=>{
 const yy=467+j*52;
 s.push(`<text x="32" y="${yy+5}" font-weight="bold">${label}</text>`);
 for(const [a,b] of spans){
   const color=j?'#10735e':'#a5440d';
   const old=a>5;
   const caption=b===null?'≥ '+a.toFixed(3):a.toFixed(3)+'–'+b.toFixed(3);
   const end=b===null?14:b;
   s.push(`<path d="M${x(a)} ${yy}H${x(end)}" stroke="${color}" stroke-width="10"/>`,
          `<text x="${old?x(a)-10:x(end)+10}" y="${yy+5}" text-anchor="${old?'end':'start'}" fill="${color}">${caption}</text>`);
   if(b===null)s.push(`<path d="M977 ${yy-9}l15 9 -15 9Z" fill="${color}"/>`);
 }
});
s.push('<text x="32" y="685">S is the final ²³⁸U inventory relative to its initial value, assuming an independently conserved reference.</text>',
'<text x="32" y="713">At most one initial ²³⁸U inventory is added. Arrows mean no upper limit from this model alone.</text>','</g></svg>');
const svg=s.join('\n')+'\n';
if(process.argv.includes('--check')){
  assert.equal(svg,readFileSync(new URL('../docs/round2/inventory.svg',import.meta.url),'utf8').replaceAll('\r\n','\n'));
}else process.stdout.write(svg);
