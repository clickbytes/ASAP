// Deterministic two-tracer identifiability control; not a B4-F physical response.
import assert from 'node:assert/strict';
const config={theta:1,formation_bound:.5,a:2,a_error:.1,b:1,b_error:.1,sigmaA:.04,sigmaB:.04,rho_min:-.5,rho_max:.5};
function bound(c){
 const margin=(Math.abs(c.a-c.b)-c.a_error-c.b_error)*Math.abs(c.theta)-2*c.b_error*c.formation_bound;
 const sd=Math.sqrt(Math.max(...[c.b-c.b_error,c.b+c.b_error].flatMap(b=>[c.rho_min,c.rho_max].map(rho=>c.sigmaB**2+b*b*c.sigmaA**2-2*b*rho*c.sigmaA*c.sigmaB))));
 return {minimum_signed_separation:margin,maximum_contrast_sd:sd,conservative_separation_units:Math.max(0,margin)/sd,three_unit_sd_requirement:Math.max(0,margin)/3};
}
const ordinary=bound(config);assert.ok(ordinary.conservative_separation_units>3);
// Calibration uncertainty plus unbounded formation admits an exact intersection.
const theta=1,phi=4,a=1.9,bGeometry=.9,bTwin=1.1,A=theta+phi,B=a*theta+bGeometry*phi;
assert.ok(Math.abs(B-bTwin*A)<1e-12);
assert.ok(Math.abs(bound({...config,formation_bound:4}).minimum_signed_separation)<1e-12);
// With completely unknown loading, any observed pair with A != 0 is a formation twin.
for(const [A,B] of [[1,2],[-2,7],[5,5.5]])assert.equal((B/A)*A,B);
// The interval margin is validated at every endpoint; convex linear extrema suffice.
for(const a of [1.9,2.1])for(const bg of [.9,1.1])for(const bn of [.9,1.1])for(const f of [-.5,.5]){
 const contrast=(a-bn)*config.theta+(bg-bn)*f;
 assert.ok(contrast>=ordinary.minimum_signed_separation-1e-12);
}
console.log(JSON.stringify({scope:'synthetic dimensionless calibrated-response algebra; no seeds, observations or physical B4-F loading',config,bound:ordinary,
 exact_degeneracy_example:{theta,phi,a,bGeometry,bTwin,A,B},checks:'interval extrema, contrast covariance, exact nuisance intersection and arbitrary-loading degeneracy'},null,2));
