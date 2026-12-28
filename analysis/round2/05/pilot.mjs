// P-0125. Default mode checks software only; --score explicitly runs the frozen campaign.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {runInNewContext} from 'node:vm';
const source=readFileSync(new URL('../../fractal/b4f1.mjs',import.meta.url),'utf8').replaceAll('\r\n','\n');
const digest=createHash('sha256').update(source).digest('hex');
assert.equal(digest,'117977fd148bdd9593f5becea74538a38336345194b58c3ecb9969069bf7f9f2');
const original={};
runInNewContext(source.slice(0,source.indexOf('console.log(JSON.stringify(evaluate()')),original);
const c=original.config(),lc=original.cone(c),patches=original.anchors();
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
function invert(M){
  const n=M.length,A=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>+(i===j))]);
  for(let k=0;k<n;k++){
    let p=k;for(let i=k+1;i<n;i++)if(Math.abs(A[i][k])>Math.abs(A[p][k]))p=i;
    assert.ok(Math.abs(A[p][k])>1e-12,'rank');[A[p],A[k]]=[A[k],A[p]];
    const d=A[k][k];A[k]=A[k].map(v=>v/d);
    for(let i=0;i<n;i++)if(i!==k){const f=A[i][k];A[i]=A[i].map((v,j)=>v-f*A[k][j]);}
  }return A.map(r=>r.slice(n));
}
const basis=([x,y,z])=>[1,x,y,z,x*x/2,y*y/2,z*z/2,x*y,x*z,y*z];
const operators=new Map();
function polynomial(samples,h){
  if(!operators.has(h)){
    const X=samples.map(r=>basis(r.dx));
    const G=Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>X.reduce((s,r)=>s+r[i]*r[j],0)));
    const inv=invert(G);operators.set(h,inv.map(r=>X.map(x=>dot(r,x))));
  }
  const y=samples.map(r=>r.y),coef=operators.get(h).map(w=>dot(w,y));
  return {g:coef.slice(1,4),K:[[coef[4],coef[7],coef[8]],[coef[7],coef[5],coef[9]],[coef[8],coef[9],coef[6]]]};
}
function newInverse(x,g,K,h){
  // Evaluate the original predicates with its curvature guard disabled, then
  // apply exactly the P-0125 replacement; no other threshold changes.
  const v=original.inverse(x,g,K,h,{...c,minSNR:0});
  const gradient=Math.hypot(...g)>=c.minSNR*c.noise/(Math.SQRT2*h);
  const curvature=v.lambda!==null&&Math.abs(v.lambda)>=c.minSNR*Math.sqrt(120/168)*c.noise/h**2;
  return {...v,eligible:v.eligible&&gradient&&curvature};
}
function paired(s,seed){
  const p=original.trialParams(seed,c),oldRows=[],newRows=[];
  for(const patch of patches)for(const h of c.scales){
    const samples=[],j=patch.part==='discovery'?0:1;
    const derivatives=original.stencil(x=>{
      const l=lc.lookup(Math.hypot(...x)).lookback;
      const obs=original.scalar(s,x,j,p,c)-l+c.noise*original.gauss(p.noise);
      const y=s==='N0-uncorrected'?obs:obs+l;
      samples.push({dx:x.map((v,i)=>v-patch.x[i]),y});return y;
    },patch.x,h);
    oldRows.push({...original.inverse(patch.x,derivatives.g,derivatives.K,h,c),part:patch.part,h});
    const fitted=polynomial(samples,h);
    newRows.push({...newInverse(patch.x,fitted.g,fitted.K,h),part:patch.part,h});
  }
  return {control:original.gates(oldRows,c),polynomial:original.gates(newRows,c),truth:p.C};
}
function software(){
  let checks=0;
  const near=(a,b)=>{assert.ok(Math.abs(a-b)<1e-9,`${a} vs ${b}`);checks++;};
  for(const h of c.scales)for(const x of [[0,0,0],[2,-2,2]]){
    const samples=[],g=[.3,-.4,.7],K=[[.2,.1,-.2],[.1,-.3,.4],[-.2,.4,.5]];
    original.stencil(y=>{const dx=y.map((v,i)=>v-x[i]);const value=12+dot(g,dx)+dot(dx,K.map(r=>dot(r,dx)))/2;samples.push({dx,y:value});return value;},x,h);
    const fit=polynomial(samples,h);g.forEach((v,i)=>near(fit.g[i],v));K.forEach((r,i)=>r.forEach((v,j)=>near(fit.K[i][j],v)));
  }
  assert.equal(newInverse([0,0,0],[0,0,0],[[1,0,0],[0,1,0],[0,0,1]],.7).eligible,false);checks++;
  // Historical seed only: exact replay of all trial outputs for each original scenario.
  for(const s of scenarios){
    const actual=paired(s,c.seed).control,expected=original.simulate(s,c.seed,c,lc,patches);
    for(const key of ['naive','discovery','guarded','center'])assert.equal(JSON.stringify(actual[key]),JSON.stringify(expected[key]),`${s}/${key}`);
    checks+=4;
  }
  return {mode:'software-checks-only',software_assertions:checks,fresh_seeds_scored:false,source_sha256:digest};
}
const scenarios=['N0','N1','N2','N3','F-shared','F-independent','R1','R2','Rweak','N0-uncorrected'];
function score(){
  const result={},all={};
  for(const s of scenarios){
    const trials=Array.from({length:400},(_,i)=>paired(s,2026122800+i));all[s]=trials;
    const arms={};
    for(const arm of ['control','polynomial']){
      const counts=Object.fromEntries(['discovery','guarded'].map(stage=>{const n=trials.filter(t=>t[arm][stage]).length;return [stage,{count:n,rate:n/400,wilson95:original.wilson(n,400)}];}));
      const errors=s==='R1'?trials.filter(t=>t[arm].guarded).map(t=>original.dist(t[arm].center,t.truth)):[];
      arms[arm]={...counts,accepted_R1_position_error_Gly:s==='R1'?{n:errors.length,median:original.quantile(errors,.5),p90:original.quantile(errors,.9)}:null};
    }
    const discordances=Object.fromEntries(['discovery','guarded'].map(stage=>[stage,{control_only:trials.filter(t=>t.control[stage]&&!t.polynomial[stage]).length,polynomial_only:trials.filter(t=>!t.control[stage]&&t.polynomial[stage]).length}]));
    result[s]={n:400,arms,paired_discordances:discordances};
  }
  assert.equal(JSON.stringify(all.R1),JSON.stringify(all['F-shared']),'exact paired formation twin');
  const gates={R1_at_least_320:result.R1.arms.polynomial.guarded.count>=320,R1_strictly_more_than_control:result.R1.arms.polynomial.guarded.count>result.R1.arms.control.guarded.count,
    corrected_nulls_at_most_20:['N0','N1','N2','N3','F-independent'].every(s=>result[s].arms.polynomial.guarded.count<=20),shared_formation_identical:true};
  return {protocol:'P-0125',scope:'synthetic recovery pilot; no geometry identification',seed_first:2026122800,seed_last:2026123199,source_sha256:digest,config:{...c,seed:2026122800},results:result,gates,advancement_allowed:Object.values(gates).every(Boolean)};
}
assert.ok(process.argv.slice(2).every(a=>['--software-checks','--score'].includes(a)),'unknown argument');
assert.ok(!(process.argv.includes('--score')&&process.argv.includes('--software-checks')),'choose one mode');
console.log(JSON.stringify(process.argv.includes('--score')?score():software(),null,2));
