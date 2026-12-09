function inputs(){return {aC:0.695,aA:22.497,dm:0.782347,anchors:[{id:"In115-excited-beta",A:115,Z:49,mode:"beta-",Q:147,sigma:10},{id:"Re187-beta",A:187,Z:75,mode:"beta-",Q:2470.9,sigma:1.3},{id:"Ho163-EC-total-Q",A:163,Z:67,mode:"EC",Q:2863.2,sigma:.6}],clock:{b:1e-18,sigma:1.1e-18},oklo:{bound:1.1e-8,lookback:1.9e9},lookback:8e9,Re:{neutral:42e9,bare:32.9}}}

function EC(A,Z,c){return c*Z*(Z-1)/Math.cbrt(A)*1e6}

function K(a,c){return (a.mode==="beta-"?-2*a.Z:2*(a.Z-1))*c/Math.cbrt(a.A)*1e6}

function integrated(l,T,g){if(l<0||T<0||g< -1)throw Error("negative hazard");return l*T*(1+g/2)}

function expIntegrated(l,T,g){return l*T*(g===0?1:Math.expm1(g)/g)}

function quad(f,T,n=10000){let s=0;for(let i=0;i<n;i++)s+=f((i+.5)*T/n);return s*T/n}

function twoClock(y1,y2,k1,k2){if(k1===k2)return null;const J=(y1-y2)/(k1-k2);return {T:y1-k1*J,J}}

function mix(a,w,l1,l2){let s1=w*Math.exp(-l1*a),s2=(1-w)*Math.exp(-l2*a),S=s1+s2,h=(s1*l1+s2*l2)/S;return {a,S,h,derivative:-(s1*(l1-h)**2+s2*(l2-h)**2)/S}}

function zStar(A,c,a,dm){const x=c/Math.cbrt(A);return (dm+4*a+x)/(2*x+8*a/A)}

function calculate(){const d=inputs(),lo=d.clock.b-1.96*d.clock.sigma,hi=d.clock.b+1.96*d.clock.sigma,ok=d.oklo.bound/d.oklo.lookback,xlo=-Math.min(hi,ok)*d.lookback,xhi=-Math.max(lo,-ok)*d.lookback,abs=Math.max(Math.abs(xlo),Math.abs(xhi));const channels=d.anchors.map(a=>{let k=K(a,d.aC);return {...a,K_eV:k,cross_ppm:-a.Q/k*1e6,shift_bound_eV:Math.abs(k)*abs,ratio:Math.abs(a.Q/k)/abs,Qmin:a.Q-1.96*a.sigma+Math.min(k*xlo,k*xhi),Qmax:a.Q+1.96*a.sigma+Math.max(k*xlo,k*xhi)}});let T=4.6,l=Math.LN2/42,g=.1,J=.046;let valley=Array.from({length:235},(_,i)=>i+16).map(A=>{let z=zStar(A,d.aC,d.aA,d.dm),z1=zStar(A,d.aC*(1+xlo),d.aA,d.dm),z2=zStar(A,d.aC*(1+xhi),d.aA,d.dm);return {A,shift:Math.max(Math.abs(z-z1),Math.abs(z-z2)),rounded_change:Math.round(z)!==Math.round(z1)||Math.round(z)!==Math.round(z2)}});const ratio=d.Re.neutral/d.Re.bare;return {schema:"asap-screen/1",inputs:d,clock:{interval:[lo,hi],oklo_slope:ok,delta_alpha:[xlo,xhi],abs},channels,synthetic_hazard:{T,lambda:l,g,integral:integrated(l,T,g),survival:Math.exp(-integrated(l,T,g)),null_survival:Math.exp(-l*T),apparent_age:integrated(l,T,g)/l,exp_integral:expIntegrated(l,T,g),quadrature:quad(u=>l*Math.exp(g*u/T),T)},two_clock:{T,J,y1:T+2*J,y2:T-3*J,inferred:twoClock(T+2*J,T-3*J,2,-3),equal_response:twoClock(T+2*J,T-3*J,2,2),mixture:[0,.5,1,2,5].map(a=>mix(a,.5,.2,2))},environment:{ratio,fraction_for_double:1/(ratio-1)},smooth_valley:{count:valley.length,max:valley.reduce((a,b)=>a.shift>b.shift?a:b),rounded_changes:valley.filter(x=>x.rounded_change).length}}}

function test(r){let n=0;function ck(x,s){n++;if(!x)throw Error(s)}let near=(a,b,t=1e-10)=>Math.abs(a-b)<=t*Math.max(1,Math.abs(a),Math.abs(b));ck(near(r.clock.abs/1e-8,2.5248),"clock");ck(r.clock.oklo_slope>r.clock.interval[1],"oklo");for(let a of r.channels){let z=a.Z+(a.mode==="beta-"?1:-1);ck(near(a.K_eV,EC(a.A,a.Z,r.inputs.aC)-EC(a.A,z,r.inputs.aC),1e-12),"derivative");ck(near(a.Q+a.K_eV*a.cross_ppm/1e6,0),"crossing");ck(a.Qmin>0&&a.ratio>1,"no crossing");ck(a.mode==="beta-"?a.K_eV<0:a.K_eV>0,"sign")}ck(near(integrated(.2,4,0),.8),"null");ck(near(integrated(.2,4,.1),quad(u=>.2*(1+.1*u/4),4)),"linear quadrature");ck(near(r.synthetic_hazard.exp_integral,r.synthetic_hazard.quadrature),"exponential quadrature");ck(r.synthetic_hazard.survival<r.synthetic_hazard.null_survival,"survival");ck(near(r.synthetic_hazard.apparent_age,4.83),"bias");let threw=false;try{integrated(1,1,-1.1)}catch{threw=true}ck(threw,"nonphysical");ck(near(r.two_clock.inferred.T,r.two_clock.T)&&near(r.two_clock.inferred.J,r.two_clock.J),"two clocks");ck(r.two_clock.equal_response===null,"rank deficiency");ck(near(twoClock(4,4,1,-1).J,0),"null clock");ck(r.two_clock.mixture.every(x=>x.derivative<=0),"mixture");ck(near(mix(1,.5,1,1).derivative,0),"single rate");let eps=1e-5;ck(near(mix(1,.5,.2,2).derivative,(mix(1+eps,.5,.2,2).h-mix(1-eps,.5,.2,2).h)/(2*eps),1e-8),"mixture derivative");ck(near(1+r.environment.fraction_for_double*(r.environment.ratio-1),2),"exposure");ck(r.smooth_valley.count===235&&r.smooth_valley.max.shift<1e-4,"valley");return n}
const result=calculate(); const passed=test(result); console.log(JSON.stringify({tests_passed:passed,...result},null,2));
