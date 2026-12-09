function hubbleTime(H0){return 3.0856775814913673e19/H0/(365.25*86400*1e9)}

function E(a,Om,w){return Math.sqrt(Om/a**3+(1-Om)/a**(3*(1+w)))}

function ageNumerical(H0,Om,w,n=20000,a=1){let s=0;let top=Math.sqrt(a);for(let i=0;i<n;i++){let u=(i+.5)*top/n;s+=2/u/E(u*u,Om,w)}return hubbleTime(H0)*s*top/n}

function ageLambda(H0,Om,a=1){return Om===1?2*hubbleTime(H0)*a**1.5/3:2*hubbleTime(H0)/(3*Math.sqrt(1-Om))*Math.asinh(Math.sqrt((1-Om)/Om)*a**1.5)}

function survival(rate,age){return Math.exp(-rate*age)}

function inferredAge(S,rate){if(rate<=0||S<=0||S>1)throw Error("unidentifiable or invalid age");return -Math.log(S)/rate}

function steadyMean(rate){if(rate<=0)throw Error("no finite stationary mean");return 1/rate}

function finiteMean(rate,T){if(T===0)return 0;return 1/rate-T/Math.expm1(rate*T)}

function meanAge(cohorts){let n=cohorts.reduce((s,c)=>s+c.count,0);if(n<=0)throw Error("empty population");return cohorts.reduce((s,c)=>s+c.count*c.age,0)/n}

function clockBias(H,z,formationDerivative){return H/(1+(1+z)*H*formationDerivative)}

function reconstruct(){const H0=67.4,Om=.315,cohort=4.6,lambda=.1,models=[{name:"flat matter-only",Om:1,w:-1},{name:"flat matter+Lambda",Om,w:-1},{name:"flat matter+constant-w dark energy",Om,w:-.5}].map(m=>{let age=ageNumerical(H0,m.Om,m.w);return {...m,H0,cosmic_age_Gyr:age,identical_tracer_age_Gyr:cohort,formation_epoch_Gyr:age-cohort,analytic_age_Gyr:m.w===-1?ageLambda(H0,m.Om):null,coarse_age_Gyr:ageNumerical(H0,m.Om,m.w,10000)}});const S=survival(lambda,cohort),alt=cohort*2,ss=steadyMean(.5);return {schema:"asap-inverse/1",scope:"analytic and synthetic controls, not fit to cosmological data",H0,Hubble_time_Gyr:hubbleTime(H0),models,cohort:{S,age_Gyr:cohort,rate_per_Gyr:lambda,recovered_age_Gyr:inferredAge(S,lambda),alternative_age_Gyr:alt,alternative_rate_per_Gyr:lambda/2,alternative_survival:survival(lambda/2,alt)},stationary_population:{rate_per_Gyr:.5,stationary_mean_Gyr:ss,finite_start:[1,5,10,20,50].map(T=>({elapsed_Gyr:T,mean_age_Gyr:finiteMean(.5,T)}))},newborn_reset:{old:meanAge([{age:8,count:1}]),after:meanAge([{age:8,count:1},{age:0,count:9}])},chronometer_bias:{true_H_per_Gyr:.1,z:1,formation_derivative_Gyr_per_redshift:.5,inferred_H_per_Gyr:clockBias(.1,1,.5),coeval_H_per_Gyr:clockBias(.1,1,0)},ratio_age:{lambda_A:.2,lambda_B:.05,T:8,R0:2,R:2*Math.exp(-(.2-.05)*8),age_if_R0_doubled:8+Math.log(2)/(.2-.05)}}}

function tests(r){let n=0;function ck(x,s){n++;if(!x)throw Error(s)}let close=(a,b,t=1e-8)=>Math.abs(a-b)<t*Math.max(1,Math.abs(a),Math.abs(b));ck(close(r.Hubble_time_Gyr,14.5073,1e-5),"Hubble time");for(const m of r.models){ck(m.cosmic_age_Gyr>m.identical_tracer_age_Gyr&&m.formation_epoch_Gyr>=0,"feasible tracer formation");ck(close(m.cosmic_age_Gyr,m.coarse_age_Gyr,1e-7),"quadrature refinement");if(m.analytic_age_Gyr!==null)ck(close(m.cosmic_age_Gyr,m.analytic_age_Gyr),"analytic FLRW")}ck(r.models[1].cosmic_age_Gyr>r.models[0].cosmic_age_Gyr,"cosmic age degeneracy");ck(r.models[1].cosmic_age_Gyr>r.models[2].cosmic_age_Gyr,"same matter density but different dark-energy history");ck(r.models.every(m=>m.identical_tracer_age_Gyr===4.6),"same tracer age");ck(close(r.cohort.recovered_age_Gyr,4.6),"calibrated age recovery");ck(close(r.cohort.S,r.cohort.alternative_survival),"rate-duration degeneracy");ck(close(r.stationary_population.stationary_mean_Gyr,2),"stationary mean");let f=r.stationary_population.finite_start;ck(f.every(x=>x.mean_age_Gyr<x.elapsed_Gyr&&x.mean_age_Gyr<2),"finite birth horizon");ck(f.every((x,i)=>i===0||x.mean_age_Gyr>f[i-1].mean_age_Gyr),"approach to steady state");ck(close(f[f.length-1].mean_age_Gyr,2),"clock saturation");ck(close(r.newborn_reset.after,.8)&&r.newborn_reset.after<r.newborn_reset.old,"age reset");ck(close(r.chronometer_bias.coeval_H_per_Gyr,.1),"coeval differential age");ck(close(r.chronometer_bias.inferred_H_per_Gyr,.1/1.1),"formation bias");let p=r.ratio_age;ck(close(Math.log(p.R0/p.R)/(p.lambda_A-p.lambda_B),p.T),"production ratio age");ck(close(Math.log(2*p.R0/p.R)/(p.lambda_A-p.lambda_B),p.age_if_R0_doubled),"production ratio ambiguity");let threw=false;try{inferredAge(1,0)}catch{threw=true}ck(threw,"reject no clock");return n}
const result=reconstruct(); console.log(JSON.stringify({tests_passed:tests(result),...result},null,2));
