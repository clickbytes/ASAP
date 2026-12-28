// Deterministic conditional-separability algebra; no physical fixture is combined.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const target=3;
const exactTwin=(a,b)=>a-b;
assert.equal(exactTwin(1,1),0);
function contrast(a,b,sa,sg,rho){
  assert.ok(Math.abs(rho)<1&&sa>0&&sg>0);
  const variance=sg*sg+b*b*sa*sa-2*b*rho*sg*sa;
  return {response:a-b,variance,unit_geometry_norm:Math.abs(a-b)/Math.sqrt(variance)};
}
const algebra=[0,.5,.9].map(rho=>({rho,...contrast(2,1,1,1,rho)}));
algebra.forEach(row=>assert.ok(Math.abs(row.variance-(2-2*row.rho))<1e-12));
for(const rho of [0,.5,.9])assert.equal(contrast(1,1,1,1,rho).unit_geometry_norm,0);
const jointDistance=[2.4968,1.7814,1.7123].map(norm=>({existing_norm:norm,
  independent_orthogonal_increment_required:Math.sqrt(target**2-norm**2)}));
const actResidual=[.770,1.173,1.495].map(norm=>({existing_norm:norm,
  fixed_template_uniform_noise_required_uK:30*norm/target}));
const formationGradients=[-.0979,-.0401,-.0588,.0320,-.0648,-.0031].map(value=>({
  cancelling_gradient_Gyr_per_redshift:value,ideal_one_sigma_gradient_error_for_three_units:Math.abs(value)/target}));
const lineage=Object.fromEntries(['iterations/I-0056.md','iterations/I-0041.md','iterations/I-0092.md'].map(path=>[path,createHash('sha256').update(readFileSync(path,'utf8').replaceAll('\r\n','\n')).digest('hex')]));
console.log(JSON.stringify({scope:'deterministic algebra and separately labeled aggregate-only requirements; no combined forecast',
  synthetic_contrast_examples:algebra,I0056_oracle_increment_requirements:jointDistance,
  I0092_fixed_template_noise_scalings:actResidual,I0041_ideal_gradient_precision:formationGradients,lineage},null,2));
