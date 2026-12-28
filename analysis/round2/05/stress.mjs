// P-0126. Historical controls by default; fresh campaign only with --score.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {runInNewContext} from 'node:vm';
const pilotURL=new URL('./pilot.mjs',import.meta.url),bytes=readFileSync(pilotURL,'utf8').replaceAll('\r\n','\n');
assert.equal(createHash('sha256').update(bytes).digest('hex'),'d5c6769ff5a140f90caf2396e44495a654b15f7ab7b6f6932553163860612baa');
let text=bytes.toString().replace(/^import .*;\r?\n/gm,'').replaceAll('import.meta.url',JSON.stringify(pilotURL.href));
text=text.slice(0,text.indexOf('assert.ok(process.argv.slice(2)'));
const context={assert,readFileSync,createHash,runInNewContext,URL};
runInNewContext(text+'\nglobalThis.api={original,c,lc,patches,polynomial,newInverse,paired,scenarios};',context);
const {original:o,c,lc,patches,polynomial,newInverse,paired,scenarios}=context.api;
const conditions=['reference','correlated','missing'];
function trial(s,seed){
  const p=o.trialParams(seed,c),aux=o.rng(seed+10000000),mask=o.rng(seed+20000000);
  const rows=Object.fromEntries(conditions.map(k=>[k,{control:[],polynomial:[]} ]));
  let supported=0,reusedCoordinates=0;const masks=[];
  for(const patch of patches){
    const patchError=o.gauss(aux),coordinates=new Map();
    for(const h of c.scales){
      const drop=mask()<.25;masks.push(drop);if(!drop)supported++;
      const samples={reference:[],correlated:[]},j=patch.part==='discovery'?0:1;
      const old={};
      old.reference=o.stencil(x=>{
        const key=x.map(v=>Math.round(v*10)).join(',');
        if(!coordinates.has(key))coordinates.set(key,o.gauss(aux));else reusedCoordinates++;
        const e=o.gauss(p.noise),l=lc.lookup(Math.hypot(...x)).lookback;
        const scalar=o.scalar(s,x,j,p,c),correct=s==='N0-uncorrected'?0:l;
        const independent=scalar-l+c.noise*e+correct;
        const correlated=scalar-l+c.noise*(.6*e+.48*patchError+.64*coordinates.get(key))+correct;
        const dx=x.map((v,i)=>v-patch.x[i]);
        samples.reference.push({dx,y:independent});samples.correlated.push({dx,y:correlated});return independent;
      },patch.x,h);
      let n=0;old.correlated=o.stencil(()=>samples.correlated[n++].y,patch.x,h);
      for(const condition of conditions){
        const kind=condition==='correlated'?'correlated':'reference',fitted=polynomial(samples[kind],h);
        const oldFit=o.inverse(patch.x,old[kind].g,old[kind].K,h,c),newFit=newInverse(patch.x,fitted.g,fitted.K,h);
        rows[condition].control.push({...oldFit,eligible:oldFit.eligible&&!(condition==='missing'&&drop),part:patch.part,h});
        rows[condition].polynomial.push({...newFit,eligible:newFit.eligible&&!(condition==='missing'&&drop),part:patch.part,h});
      }
    }
  }
  // Support depends only on masks, independently of any eligibility predicate.
  const supportPart=part=>c.scales.every((h,k)=>patches.reduce((n,p,i)=>n+ +(p.part===part&&!masks[i*2+k]),0)>=3);
  return {conditions:Object.fromEntries(conditions.map(k=>[k,Object.fromEntries(['control','polynomial'].map(a=>[a,o.gates(rows[k][a],c)]))])),truth:p.C,
    support:{rows:supported,discovery:supportPart('discovery'),both:supportPart('discovery')&&supportPart('holdout')},masks,reusedCoordinates};
}
function software(){
  assert.ok(Math.abs(.6**2+.48**2+.64**2-1)<1e-14);
  for(const s of scenarios){const a=trial(s,c.seed).conditions.reference,b=paired(s,c.seed);for(const arm of ['control','polynomial'])assert.equal(JSON.stringify(a[arm]),JSON.stringify(b[arm]));}
  const a=trial('R1',c.seed),b=trial('F-shared',c.seed);assert.equal(JSON.stringify(a),JSON.stringify(b));
  assert.equal(a.reusedCoordinates,8,'central coordinate reused once per patch across scales');
  assert.equal(JSON.stringify(a.masks),JSON.stringify(trial('N0',c.seed).masks));
  const rows=[];for(const p of patches)for(const h of c.scales)rows.push({part:p.part,h,eligible:false,center:null});
  assert.equal(o.gates(rows,c).guarded,false);
  return {mode:'historical-software-controls',reference_replays:10,marginal_variance:1,reused_central_coordinates:a.reusedCoordinates,mask_alignment:true,formation_twin:true,fresh_seeds_scored:false};
}
function score(){
  const all=Object.fromEntries(scenarios.map(s=>[s,Array.from({length:400},(_,i)=>trial(s,2026123200+i))]));
  assert.equal(JSON.stringify(all.R1),JSON.stringify(all['F-shared']));
  const results={};
  for(const s of scenarios){results[s]={};for(const condition of conditions){const supported=condition==='missing'?all[s].filter(t=>t.support.both).length:400;
    results[s][condition]={supported_trials:supported,supported_discovery_trials:condition==='missing'?all[s].filter(t=>t.support.discovery).length:400,supported_rows:condition==='missing'?all[s].reduce((n,t)=>n+t.support.rows,0):6400,arms:{}};
    for(const arm of ['control','polynomial']){
      const stages=Object.fromEntries(['discovery','guarded'].map(stage=>{const n=all[s].filter(t=>t.conditions[condition][arm][stage]).length;const denominator=stage==='discovery'?results[s][condition].supported_discovery_trials:supported;return [stage,{count:n,rate:n/400,wilson95:o.wilson(n,400),conditional_supported_rate:denominator?n/denominator:null}];}));
      const errors=all[s].filter(t=>t.conditions[condition][arm].guarded).map(t=>o.dist(t.conditions[condition][arm].center,t.truth));
      results[s][condition].arms[arm]={...stages,accepted_position_error_Gly:s==='R1'?{n:errors.length,median:o.quantile(errors,.5)}:null,
        R1_discordances_against_reference:s==='R1'?Object.fromEntries(['discovery','guarded'].map(stage=>[stage,{reference_only:all[s].filter(t=>t.conditions.reference[arm][stage]&&!t.conditions[condition][arm][stage]).length,condition_only:all[s].filter(t=>!t.conditions.reference[arm][stage]&&t.conditions[condition][arm][stage]).length}])):null};
    }
  }}
  const decisions=Object.fromEntries(['reference','correlated'].map(k=>[k,{R1_at_least_320:results.R1[k].arms.polynomial.guarded.count>=320,nulls_at_most_20:['N0','N1','N2','N3','F-independent'].every(s=>results[s][k].arms.polynomial.guarded.count<=20)}]));
  return {protocol:'P-0126',seed_first:2026123200,seed_last:2026123599,results,decisions,missing_R1_below_320:results.R1.missing.arms.polynomial.guarded.count<320,formation_twin_identical:true};
}
assert.ok(process.argv.slice(2).every(a=>['--score','--software-checks'].includes(a)));
console.log(JSON.stringify(process.argv.includes('--score')?score():software(),null,2));
