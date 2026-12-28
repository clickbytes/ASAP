// P-0127. Default historical controls; fresh seeds require explicit --score.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {runInNewContext} from 'node:vm';
const url=new URL('./stress.mjs',import.meta.url),source=readFileSync(url,'utf8').replaceAll('\r\n','\n');
assert.equal(createHash('sha256').update(source).digest('hex'),'948ebee24a959b00ae5444a6b152d568905539a8c8af3759ebf29a11f03089e4');
const ctx={assert,readFileSync,createHash,runInNewContext,URL};
const definitions=source.replace(/^import .*;\n/gm,'').replace("new URL('./pilot.mjs',import.meta.url)","new URL('./pilot.mjs',"+JSON.stringify(url.href)+" )" );
runInNewContext(definitions.slice(0,definitions.lastIndexOf('assert.ok(process.argv.slice(2)'))+'\nglobalThis.exported={o,c,lc,patches,polynomial,newInverse,trial,scenarios};',ctx);
const {o,c,lc,patches,polynomial,newInverse,trial:stressTrial,scenarios}=ctx.exported;
const basis=([x,y,z])=>[1,x,y,z,x*x/2,y*y/2,z*z/2,x*y,x*z,y*z];
function fit(samples){
  const X=samples.map(r=>basis(r.dx)),n=10;
  const A=Array.from({length:n},(_,i)=>[...Array.from({length:n},(_,j)=>X.reduce((s,r)=>s+r[i]*r[j],0)),X.reduce((s,r,k)=>s+r[i]*samples[k].y,0)]);
  for(let k=0;k<n;k++){
    let p=k;for(let i=k+1;i<n;i++)if(Math.abs(A[i][k])>Math.abs(A[p][k]))p=i;
    if(Math.abs(A[p][k])<1e-12)return null;
    [A[k],A[p]]=[A[p],A[k]];const d=A[k][k];A[k]=A[k].map(v=>v/d);
    for(let i=0;i<n;i++)if(i!==k){const f=A[i][k];A[i]=A[i].map((v,j)=>v-f*A[k][j]);}
  }
  const a=A.map(r=>r[n]);return {g:a.slice(1,4),K:[[a[4],a[7],a[8]],[a[7],a[5],a[9]],[a[8],a[9],a[6]]]};
}
function trial(s,seed){
  const p=o.trialParams(seed,c),aux=o.rng(seed+10000000),mask=o.rng(seed+20000000),rows={complete:[],available:[]};let completeRows=0,rankFailures=0;const supportFlags=[];
  for(const patch of patches){o.gauss(aux);const coords=new Map();for(const h of c.scales){
    const drop=mask()<.25,samples=[],j=patch.part==='discovery'?0:1;
    o.stencil(x=>{
      const key=x.map(v=>Math.round(v*10)).join(',');if(!coords.has(key))coords.set(key,o.gauss(aux));
      const e=o.gauss(p.noise),l=lc.lookup(Math.hypot(...x)).lookback;
      const y=o.scalar(s,x,j,p,c)-l+c.noise*e+(s==='N0-uncorrected'?0:l);
      samples.push({dx:x.map((v,i)=>v-patch.x[i]),y});return y;
    },patch.x,h);
    supportFlags.push(!drop);if(!drop)completeRows++;
    const old=polynomial(samples,h),oldFit=newInverse(patch.x,old.g,old.K,h);
    rows.complete.push({...oldFit,eligible:oldFit.eligible&&!drop,part:patch.part,h});
    const observed=drop?samples.filter((_,i)=>i!==1):samples; // historical stencil's first +x neighbor
    assert.equal(observed.length,drop?18:19);
    const fitted=fit(observed);if(!fitted)rankFailures++;
    rows.available.push({...fitted?newInverse(patch.x,fitted.g,fitted.K,h):{eligible:false,center:null},part:patch.part,h});
  }}
  const support=part=>c.scales.every((h,k)=>patches.reduce((n,p,i)=>n+ +(p.part===part&&supportFlags[2*i+k]),0)>=3);
  return {complete_supported_discovery:support('discovery'),complete_supported_guarded:support('discovery')&&support('holdout'),complete:o.gates(rows.complete,c),available:o.gates(rows.available,c),truth:p.C,complete_rows:completeRows,available_rows:16-rankFailures,rank_failures:rankFailures};
}
function software(){
  let checks=0;
  for(const h of c.scales)for(const omit of [false,true]){
    const samples=[],g=[.3,-.4,.7],K=[[.2,.1,-.2],[.1,-.3,.4],[-.2,.4,.5]];
    o.stencil(x=>{const y=12+x.reduce((s,v,i)=>s+g[i]*v,0)+x.reduce((s,v,i)=>s+v*K[i].reduce((t,w,j)=>t+w*x[j],0)/2,0);samples.push({dx:x,y});return y;},[0,0,0],h);
    const f=fit(omit?samples.filter((_,i)=>i!==1):samples);assert.ok(f);
    for(let i=0;i<3;i++){assert.ok(Math.abs(f.g[i]-g[i])<1e-9);checks++;for(let j=0;j<3;j++){assert.ok(Math.abs(f.K[i][j]-K[i][j])<1e-9);checks++;}}
  }
  assert.equal(fit(Array.from({length:18},()=>({dx:[0,0,0],y:12}))),null);checks++;
  for(const s of scenarios){assert.equal(JSON.stringify(trial(s,c.seed).complete),JSON.stringify(stressTrial(s,c.seed).conditions.missing.polynomial));checks++;}
  return {mode:'historical-software-controls',checks,fresh_seeds_scored:false};
}
function score(){
  const all=Object.fromEntries(scenarios.map(s=>[s,Array.from({length:400},(_,i)=>trial(s,2026123600+i))]));
  assert.equal(JSON.stringify(all.R1),JSON.stringify(all['F-shared']));const results={};
  for(const s of scenarios){const data=all[s],arms={};for(const arm of ['complete','available']){
    const stages=Object.fromEntries(['discovery','guarded'].map(k=>{const n=data.filter(t=>t[arm][k]).length;return [k,{count:n,rate:n/400,wilson95:o.wilson(n,400)}];}));
    const errors=data.filter(t=>t[arm].guarded).map(t=>o.dist(t[arm].center,t.truth));
    arms[arm]={...stages,R1_position_error_Gly:s==='R1'?{n:errors.length,median:o.quantile(errors,.5),p90:o.quantile(errors,.9)}:null};
  }
  results[s]={arms,complete_supported_discovery_trials:data.filter(t=>t.complete_supported_discovery).length,complete_supported_guarded_trials:data.filter(t=>t.complete_supported_guarded).length,full_rank_available_trials:data.filter(t=>t.rank_failures===0).length,rank_failures:data.reduce((n,t)=>n+t.rank_failures,0),complete_stencil_rows:data.reduce((n,t)=>n+t.complete_rows,0),full_rank_available_rows:data.reduce((n,t)=>n+t.available_rows,0),paired_discordances:Object.fromEntries(['discovery','guarded'].map(k=>[k,{complete_only:data.filter(t=>t.complete[k]&&!t.available[k]).length,available_only:data.filter(t=>!t.complete[k]&&t.available[k]).length}]))};}
  const gates={R1_at_least_320:results.R1.arms.available.guarded.count>=320,strictly_more_than_complete:results.R1.arms.available.guarded.count>results.R1.arms.complete.guarded.count,nulls_at_most_20:['N0','N1','N2','N3','F-independent'].every(s=>results[s].arms.available.guarded.count<=20),formation_twin_identical:true};
  return {protocol:'P-0127',seed_first:2026123600,seed_last:2026123999,results,gates,advancement_allowed:Object.values(gates).every(Boolean)};
}
assert.ok(process.argv.slice(2).every(a=>['--score','--software-checks'].includes(a)));
console.log(JSON.stringify(process.argv.includes('--score')?score():software(),null,2));
