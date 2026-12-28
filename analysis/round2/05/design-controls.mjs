// Exploratory deterministic software controls. No campaign, seeds or new acceptance rule.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';

const sum = a => a.reduce((s, v) => s + v, 0);
const dot = (a, b) => sum(a.map((v, i) => v * b[i]));
let checks = 0;
function close(a, b, label, tol = 1e-10) {
  assert.ok(Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b)), `${label}: ${a} vs ${b}`);
  checks++;
}
function inverse(M) {
  const n = M.length, A = M.map((r, i) => [...r, ...Array.from({length: n}, (_, j) => +(i === j))]);
  for (let k = 0; k < n; k++) {
    let p = k;
    for (let i = k + 1; i < n; i++) if (Math.abs(A[i][k]) > Math.abs(A[p][k])) p = i;
    assert.ok(Math.abs(A[p][k]) > 1e-12, 'design rank');
    [A[k], A[p]] = [A[p], A[k]];
    const d = A[k][k]; A[k] = A[k].map(v => v / d);
    for (let i = 0; i < n; i++) if (i !== k) {
      const f = A[i][k]; A[i] = A[i].map((v, j) => v - f * A[k][j]);
    }
  }
  return A.map(r => r.slice(n));
}
function points(h) {
  const a = [[0, 0, 0]];
  const offset = (i, si, j = -1, sj = 0) => [0, 1, 2].map(k => h * ((k === i ? si : 0) + (k === j ? sj : 0)));
  for (let i = 0; i < 3; i++) {
    a.push(offset(i, 1), offset(i, -1));
    for (let j = 0; j < i; j++) a.push(offset(i, 1, j, 1), offset(i, 1, j, -1), offset(i, -1, j, 1), offset(i, -1, j, -1));
  }
  assert.equal(a.length, 19);
  return a;
}
function historicalWeights(u, h) {
  return points(h).map((_, index) => {
    let k = 0;
    const read = () => +(k++ === index), center = read();
    const K = Array.from({length: 3}, () => [0, 0, 0]);
    for (let i = 0; i < 3; i++) {
      K[i][i] = (read() + read() - 2 * center) / h ** 2;
      for (let j = 0; j < i; j++) K[i][j] = K[j][i] = (read() - read() - read() + read()) / (4 * h ** 2);
    }
    return (sum(K.map((r, i) => r[i])) - dot(u, K.map(r => dot(r, u)))) / 2;
  });
}
const fullBasis = ([x, y, z]) => [1, x, y, z, x*x/2, y*y/2, z*z/2, x*y, x*z, y*z];
const isoBasis = x => [1, ...x, dot(x, x)/2];
// On this stencil every point has at most two nonzero coordinates. Quartics
// involving all three coordinates vanish; x^3*y and x*y^3 coincide on each plane.
const quarticBasis = ([x,y,z]) => [1,x*x/2,y*y/2,z*z/2,x*y,x*z,y*z,
  x**4,y**4,z**4,x*x*y*y,x*x*z*z,y*y*z*z,x*y*(x*x+y*y),x*z*(x*x+z*z),y*z*(y*y+z*z)];
const fullTarget = u => [0, 0, 0, 0, ...u.map(v => (1-v*v)/2), -u[0]*u[1], -u[0]*u[2], -u[1]*u[2]];
function fitWeights(samples, basis, target) {
  const X = samples.map(basis), p = target.length;
  const G = Array.from({length: p}, (_, i) => Array.from({length: p}, (_, j) => sum(X.map(r => r[i]*r[j]))));
  const t = inverse(G).map(r => dot(r, target));
  return X.map(r => dot(r, t));
}
function variance(weights, samples, correlation = 'independent', ell = 1) {
  return sum(weights.map((w, i) => sum(weights.map((v, j) => {
    const d2 = sum(samples[i].map((x, k) => (x-samples[j][k])**2));
    const rho = correlation === 'independent' ? +(i === j) : correlation === 'common' ? 1 : Math.exp(-d2/(2*ell*ell));
    return w * v * rho;
  }))));
}
const u = [1, 2, 3].map(v => v/Math.sqrt(14)), h = .7, sigma = .001;
function makeDesigns(u,h) {
const designs = [];
for (const spacing of [h, 2*h]) {
  const samples = points(spacing);
  designs.push(
    {name: `historical-${spacing}`, samples, weights: historicalWeights(u, spacing), assumption: 'fixed measured direction; full quadratic response'},
    {name: `full-quadratic-${spacing}`, samples, weights: fitWeights(samples, fullBasis, fullTarget(u)), assumption: 'general quadratic over one local stencil'},
    {name: `isotropic-quadratic-${spacing}`, samples, weights: fitWeights(samples, isoBasis, [0,0,0,0,1]), assumption: 'isotropic Hessian over one local stencil'}
  );
}
const both = [...points(h), ...points(2*h)]; // Two center readings: independent if separately acquired.
designs.push({name: 'full-quadratic-two-scales', samples: both, weights: fitWeights(both, fullBasis, fullTarget(u)), assumption: 'one general quadratic over both spacings; independent repeated center readings'});
const fine = historicalWeights(u,h), coarse = historicalWeights(u,2*h);
designs.push({name: 'historical-Richardson', samples: both, weights: [...fine.map(w=>4*w/3), ...coarse.map(w=>-w/3)], assumption: 'fixed direction, cancels centered quartic response; independent center readings'});
const fullFine = fitWeights(points(h),fullBasis,fullTarget(u)), fullCoarse = fitWeights(points(2*h),fullBasis,fullTarget(u));
designs.push({name:'full-quadratic-Richardson',samples:both,weights:[...fullFine.map(w=>4*w/3),...fullCoarse.map(w=>-w/3)],assumption:'general quadratic at each spacing; quartic bias cancellation; independent repeated center readings'});
designs.push({name:'quartic-unbiased-two-scales',samples:both,weights:fitWeights(both,quarticBasis,[0,...fullTarget(u).slice(4),...Array(9).fill(0)]),assumption:'general even polynomial through degree four on this stencil; independent repeated center readings'});
return designs;
}
const designs=makeDesigns(u,h);
// Cubic symmetry permits only A + B sum(u_i^4) in the iid variance.
// Establish the coefficients at the two attainable extrema and verify other
// fixed directions. These are covariance identities, not simulated trials.
const axisDesigns=makeDesigns([1,0,0],h),diagonalDesigns=makeDesigns([1,1,1].map(v=>v/Math.sqrt(3)),h);
const directionEnvelopes=designs.map((d,i)=>{
  const axis=dot(axisDesigns[i].weights,axisDesigns[i].weights)*h**4;
  const diagonal=dot(diagonalDesigns[i].weights,diagonalDesigns[i].weights)*h**4;
  const B=(axis-diagonal)*1.5,A=axis-B;
  for(const vector of [[1,2,3],[1,-1,0],[2,-3,7],[0,2,9]]) {
    const direction=vector.map(v=>v/Math.hypot(...vector));
    const candidate=makeDesigns(direction,h)[i];
    close(dot(candidate.weights,candidate.weights)*h**4,A+B*sum(direction.map(v=>v**4)),`${d.name}/direction variance identity`);
  }
  const gradientWeights=[0,1,2].map(j=>fitWeights(d.samples,fullBasis,[0,...[0,1,2].map(i=>+(i===j)),0,0,0,0,0,0]));
  const maxCov=Math.max(...gradientWeights.map(w=>Math.abs(dot(w,d.weights))));
  close(maxCov,0,`${d.name}/gradient-curvature iid covariance`);
  return {design:d.name,variance_coefficient_A:A,variance_coefficient_B:B,
    minimum_sd_Gyr_per_Gly2:sigma*Math.sqrt(Math.min(axis,diagonal))/h**2,
    maximum_sd_Gyr_per_Gly2:sigma*Math.sqrt(Math.max(axis,diagonal))/h**2,
    gradient_curvature_iid_covariance_zero:true};
});

const controls = [
  {name: 'constant', f: () => 1, target: 0},
  {name: 'linear', f: x => dot(x,[.2,-.3,.4]), target: 0},
  {name: 'isotropic-quadratic', f: x => -.012*dot(x,x), target: -.024},
  {name: 'anisotropic-quadratic', f: ([x,y,z]) => -(x*x+2*y*y+4*z*z)/2, target: dot(fullTarget(u),[0,0,0,0,-1,-2,-4,0,0,0])},
  {name: 'centered-cubic', f: ([x,y,z]) => x*x*x+x*y*z, target: 0},
  {name: 'centered-radial-quartic', f: x => dot(x,x)**2, target: 0},
  {name: 'centered-radial-sextic', f: x => dot(x,x)**3, target: 0}
];
const response = (d, f) => dot(d.weights, d.samples.map(f));
const rows = designs.map(d => {
  const responses = Object.fromEntries(controls.map(c => [c.name, response(d,c.f)]));
  for (const c of controls.filter(c => !['anisotropic-quadratic','centered-radial-quartic','centered-radial-sextic'].includes(c.name))) close(responses[c.name],c.target,`${d.name}/${c.name}`);
  if (!d.name.startsWith('isotropic')) close(responses['anisotropic-quadratic'],controls[3].target,`${d.name}/anisotropy`);
  const independent = variance(d.weights,d.samples);
  close(variance(d.weights,d.samples,'common'),0,`${d.name}/common calibration mode`);
  // Distinct causal constructions yield identical observed vectors, including errors.
  const noise = d.samples.map((_,i)=>sigma*Math.sin(i+1));
  const geometry = d.samples.map((x,i)=>12-.012*dot(x,x)+noise[i]);
  const formation = d.samples.map((x,i)=>12+sum(x.map(v=>-.012*v*v))+noise[i]);
  const calibration = d.samples.map((x,i)=>12+noise[i]-.012*dot(x,x));
  geometry.forEach((v,i)=>{close(v,formation[i],`${d.name}/formation twin vector`);close(v,calibration[i],`${d.name}/quadratic calibration vector`);});
  close(dot(d.weights,geometry),dot(d.weights,formation),`${d.name}/formation twin estimate`);
  // Algebraic control over every monomial, not just a radial example.
  for(let degree=0;degree<=5;degree++) for(let a=0;a<=degree;a++) for(let b=0;b<=degree-a;b++) {
    const c=degree-a-b, exponents=[a,b,c], monomial=x=>x[0]**a*x[1]**b*x[2]**c;
    let target=0;
    if(degree===2) {
      const K=Array.from({length:3},()=>[0,0,0]);
      for(let i=0;i<3;i++) for(let j=0;j<3;j++) {
        const remaining=[...exponents]; remaining[i]--; remaining[j]--;
        if(remaining.every(v=>v===0)) K[i][j]=i===j?2:1;
      }
      target=(sum(K.map((r,i)=>r[i]))-dot(u,K.map(r=>dot(r,u))))/2;
    }
    const corrected=d.name.includes('Richardson')||d.name.startsWith('quartic-');
    if((degree<=3&&!d.name.startsWith('isotropic'))||(degree%2===1)||(corrected&&degree<=5))
      close(response(d,monomial),target,`${d.name}/monomial ${a},${b},${c}`);
  }
  return {name:d.name,measurements:d.samples.length,assumption:d.assumption,
    sd_Gyr_per_Gly2:sigma*Math.sqrt(independent),nominal_curvature_to_sd:.024/(sigma*Math.sqrt(independent)),
    variance_coefficient_at_reference_h:independent*h**4,
    responses,spatial_kernel_sd_Gyr_per_Gly2:[.35,.7,1.4,2.8].map(ell=>({ell_Gly:ell,sd:sigma*Math.sqrt(Math.max(0,variance(d.weights,d.samples,'kernel',ell)))}))};
});
close(rows[0].variance_coefficient_at_reference_h,(37+3*sum(u.map(v=>v**4)))/8,'historical variance oracle');
for(const row of rows.filter(r=>r.name.includes('Richardson')||r.name.startsWith('quartic-'))) close(row.responses['centered-radial-quartic'],0,`${row.name}/quartic cancellation`);
// Reusing one observed center at both spacings changes the cross-scale covariance.
const fine=historicalWeights(u,h),coarse=historicalWeights(u,2*h);
const duplicatedCenterCovariance = sigma**2*fine[0]*coarse[0];
const richardsonWeights=designs.find(d=>d.name==='historical-Richardson').weights;
const independentRichardsonVariance = sigma**2*dot(richardsonWeights,richardsonWeights);
const sharedCenterRichardsonVariance = independentRichardsonVariance + 2*(4/3)*(-1/3)*duplicatedCenterCovariance;
assert.ok(sharedCenterRichardsonVariance>0); checks++;
// Previously used noiseless center and historical R2 functional form: a
// retrospective shape diagnostic, with the true gradient direction supplied.
const center=[3,0,4],shapeControls=[];
for(const x of [-2,2]) for(const y of [-2,2]) for(const z of [-2,2]) if(x*y*z>0) {
  const anchor=[x,y,z],r2=sum(anchor.map((v,i)=>(v-center[i])**2)),direction=anchor.map((v,i)=>(v-center[i])/Math.sqrt(r2));
  const truth=-.024/(1+r2/16);
  const s=1+r2/16,displacement=anchor.map((v,i)=>v-center[i]);
  const analyticHessian=displacement.map((a,i)=>displacement.map((b,j)=>-.024*+(i===j)/s+.003*a*b/s**2));
  close((sum(analyticHessian.map((r,i)=>r[i]))-dot(direction,analyticHessian.map(r=>dot(r,direction))))/2,truth,'R2 Hessian projection');
  const estimates=makeDesigns(direction,h).map(d=>{
    const values=d.samples.map(dx=>{const rr=sum(dx.map((v,i)=>(v+anchor[i]-center[i])**2));return -16*.012*Math.log1p(rr/16);});
    const estimate=dot(d.weights,values);
    return {design:d.name,estimate_Gyr_per_Gly2:estimate,bias_Gyr_per_Gly2:estimate-truth,relative_bias:(estimate-truth)/Math.abs(truth)};
  });
  shapeControls.push({anchor_Gly:anchor,truth_Gyr_per_Gly2:truth,estimates});
}
// Coverage diagnostic: missing values are removed, never silently replaced by zero.
const allSamples=points(h),coverageControls=[];
for(const [name,keep] of [
  ['complete',()=>true],
  ['without-center',x=>dot(x,x)>0],
  ['without-axis-samples',x=>x.filter(v=>v!==0).length!==1],
  ['without-mixed-samples',x=>x.filter(v=>v!==0).length<2],
  ['without-yz-plane-corners',x=>!(x[0]===0&&x[1]!==0&&x[2]!==0)],
  ['one-missing-mixed-corner',x=>!(x[0]===h&&x[1]===h&&x[2]===0)]
]) {
  const samples=allSamples.filter(keep);
  try {
    const weights=fitWeights(samples,fullBasis,fullTarget(u));
    let cubicLeakage=0;
    for(let a=0;a<=3;a++) for(let b=0;b<=3-a;b++) {
      const c=3-a-b;
      cubicLeakage=Math.max(cubicLeakage,Math.abs(dot(weights,samples.map(x=>x[0]**a*x[1]**b*x[2]**c))));
    }
    coverageControls.push({name,readings:samples.length,full_Hessian_identifiable:true,
      sd_Gyr_per_Gly2:sigma*Math.sqrt(dot(weights,weights)),largest_unit_cubic_leakage_Gly:cubicLeakage});
  } catch(error) {
    assert.match(error.message,/design rank/);checks++;
    coverageControls.push({name,readings:samples.length,full_Hessian_identifiable:false,sd_Gyr_per_Gly2:null,largest_unit_cubic_leakage_Gly:null});
  }
}
close(coverageControls[0].largest_unit_cubic_leakage_Gly,0,'complete coverage odd-mode cancellation');
assert.ok(coverageControls.at(-1).largest_unit_cubic_leakage_Gly>1e-4);checks++;
const inputFiles = ['analysis/fractal/b4f1.mjs','analysis/fractal/b4f2.mjs','analysis/directions/curvature-bound.mjs','docs/directions/05.md'];
const lineage = Object.fromEntries(inputFiles.map(file => [file,createHash('sha256').update(readFileSync(file,'utf8').replaceAll('\r\n','\n')).digest('hex')]));
console.log(JSON.stringify({schema:'asap-round2-05-design/1',scope:'deterministic synthetic design diagnostics; no fresh-seed scoring; no empirical geometry',
  fixed_direction:u,reference_h_Gly:h,measurement_sd_Gyr:sigma,rows,
  duplicate_center:{cross_scale_covariance_Gyr2_per_Gly4:duplicatedCenterCovariance,
    Richardson_sd_independent_center_Gyr_per_Gly2:Math.sqrt(independentRichardsonVariance),Richardson_sd_shared_center_Gyr_per_Gly2:Math.sqrt(sharedCenterRichardsonVariance)},
  retrospective_R2_shape:shapeControls,coverage_controls:coverageControls,direction_envelopes:directionEnvelopes,software_assertions:checks,lineage},null,2));
