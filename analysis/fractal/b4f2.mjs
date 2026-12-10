// Generator functions preserved from B4-F1; new estimator and fresh seed per P-0005.
function config(){return {seed:20261210,trials:400,noise:.001,scales:[.7,1.4],centers:[3,5],b:[.012,.018],base:[12.5,12.1],maxD:10,minSNR:5,maxSymmetry:.20,coherence:1.5,minPerScale:3,H0:67.4,Om:.315,Or:.000092,dz:.0005,zmax:2}}

function rng(seed){let s=seed>>>0;return ()=>{s=(s+0x6D2B79F5)>>>0;let t=s;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}}

function gauss(r){return Math.sqrt(-2*Math.log(Math.max(Number.MIN_VALUE,r())))*Math.cos(2*Math.PI*r())}

function unit(r){const a=[gauss(r),gauss(r),gauss(r)],n=Math.hypot(...a);return a.map(x=>x/n)}

function dot(a,b){return a.reduce((s,x,i)=>s+x*b[i],0)}

function dist(a,b){return Math.hypot(...a.map((v,i)=>v-b[i]))}

function cone(c){const n=Math.round(c.zmax/c.dz),h=3.0856775814913673e19/c.H0/(365.25*86400*1e9),ol=1-c.Om-c.Or,d=[0],l=[0];for(let i=0;i<n;i++){let z=(i+.5)*c.dz,e=Math.sqrt(c.Or*(1+z)**4+c.Om*(1+z)**3+ol);d.push(d[i]+h*c.dz/e);l.push(l[i]+h*c.dz/((1+z)*e))}function lookup(r){if(r<0||r>d[n])throw Error("outside cone");let lo=0,hi=n;while(hi-lo>1){let m=(hi+lo)>>1;if(d[m]<=r)lo=m;else hi=m}let f=(r-d[lo])/(d[hi]-d[lo]);return {z:(lo+f)*c.dz,lookback:l[lo]+f*(l[hi]-l[lo])}}return {d,l,lookup}}

function anchors(){const a=[];for(let x of [-2,2])for(let y of [-2,2])for(let z of [-2,2])a.push({x:[x,y,z],part:x*y*z>0?"discovery":"holdout"});return a}

function stencil(f,x,h){let count=0;const ev=y=>{count++;return f(y)},offset=(i,si,j=-1,sj=0)=>x.map((v,k)=>v+(k===i?si*h:0)+(k===j?sj*h:0)),v=ev(x),g=[],K=Array.from({length:3},()=>[0,0,0]);for(let i=0;i<3;i++){let a=ev(offset(i,1)),b=ev(offset(i,-1));g[i]=(a-b)/(2*h);K[i][i]=(a-2*v+b)/(h*h);for(let j=0;j<i;j++)K[i][j]=K[j][i]=(ev(offset(i,1,j,1))-ev(offset(i,1,j,-1))-ev(offset(i,-1,j,1))+ev(offset(i,-1,j,-1)))/(4*h*h)}if(count!==19)throw Error("stencil");return {g,K}}

function trialParams(seed,c){let r=rng(seed),direction=unit(r),D=c.centers[0]+(c.centers[1]-c.centers[0])*r(),C=direction.map(x=>x*D),modes=[.45,.8,1.2,.95,1.05].map((f,i)=>({f,dir:unit(r),phase:2*Math.PI*r(),a:[.15,.10,.06,.05,.05][i]}));return {C,D,modes,noise:r}}

function scalar(s,x,j,p,c){let d2=x.reduce((s,v,i)=>s+(v-p.C[i])**2,0),b=c.b[j],v=0;switch(s){case "N0":case "N0-uncorrected":break;case "N1":v=p.modes.slice(0,3).reduce((sum,m)=>sum+(j?1.5:1)*m.a*Math.sin(m.f*dot(x,m.dir)+m.phase),0);let m=p.modes[3+j];v+=m.a*Math.sin(m.f*dot(x,m.dir)+m.phase);break;case "N2":v=-b*x.reduce((s,v,i)=>s+[1,1.6,2.4][i]*(v-p.C[i])**2,0);break;case "N3":v=b/.012*(.55*Math.exp(-d2/8)+.43*Math.exp(-x.reduce((s,v,i)=>s+(v+p.C[i])**2,0)/12));break;case "F-independent":if(j===0)v=-b*d2;break;case "F-shared":case "R1":v=-b*d2;break;case "R2":v=-16*b*Math.log1p(d2/16);break;case "Rweak":v=-.1*b*d2;break;default:throw Error(s)}return c.base[j]+v}

function wilson(k,n){const z=1.959963984540054,p=k/n,d=1+z*z/n,m=(p+z*z/(2*n))/d,r=z*Math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d;return [Math.max(0,m-r),Math.min(1,m+r)]}

function quantile(a,p){if(!a.length)return null;let b=[...a].sort((a,b)=>a-b),k=(b.length-1)*p,i=Math.floor(k);return b[i]+(k-i)*(b[Math.min(i+1,b.length-1)]-b[i])}

function inverseMatrix(M){let n=M.length,A=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>+(i===j))]);for(let k=0;k<n;k++){let p=k;for(let i=k+1;i<n;i++)if(Math.abs(A[i][k])>Math.abs(A[p][k]))p=i;if(Math.abs(A[p][k])<1e-10)throw Error("rank deficient");[A[k],A[p]]=[A[p],A[k]];let d=A[k][k];A[k]=A[k].map(v=>v/d);for(let i=0;i<n;i++)if(i!==k){let f=A[i][k];A[i]=A[i].map((v,j)=>v-f*A[k][j])}}return A.map(r=>r.slice(n))}

function fit(X,y,sigma){let n=X.length,p=X[0].length,gram=Array.from({length:p},()=>Array(p).fill(0)),rhs=Array(p).fill(0);if(n<=p)throw Error("too few samples");for(let i=0;i<n;i++)for(let j=0;j<p;j++){rhs[j]+=X[i][j]*y[i];for(let k=0;k<p;k++)gram[j][k]+=X[i][j]*X[i][k]}let cov=inverseMatrix(gram),coef=cov.map(r=>dot(r,rhs)),rss=X.reduce((s,r,i)=>s+(y[i]-dot(r,coef))**2,0),se=cov.map((r,i)=>sigma*Math.sqrt(r[i]));return {coef,se,rchi:rss/(sigma*sigma*(n-p)),n,p}}

function collect(s,seed,c,lc,patches,noise=true){const p=trialParams(seed,c),rows=[[],[]];let minAge=Infinity;for(let patch of patches){const j=patch.part==="discovery"?0:1;for(let h of c.scales)stencil(x=>{let l=lc.lookup(Math.hypot(...x)).lookback;let obs=scalar(s,x,j,p,c)-l+(noise?c.noise*gauss(p.noise):0);minAge=Math.min(minAge,obs);let y=s==="N0-uncorrected"?obs:obs+l;rows[j].push({x,y});return y},patch.x,h)}return {rows,truth:p.C,D:p.D,minAge}}

function pooled(data,c){let a=fit(data.rows[0].map(r=>[1,...r.x,dot(r.x,r.x)]),data.rows[0].map(r=>r.y),c.noise);let b=a.coef[4],center=b===0?null:a.coef.slice(1,4).map(v=>-v/(2*b));let pass=!!center&&b<0&&Math.abs(b)/a.se[4]>=5&&Math.hypot(...center)<=10&&a.rchi<=1.5;if(!pass)return {discovery:false,accepted:false,center:null,chiA:a.rchi,chiB:null};let f=fit(data.rows[1].map(r=>[1,dist(r.x,center)**2]),data.rows[1].map(r=>r.y),c.noise),slope=f.coef[1];return {discovery:true,accepted:slope<0&&Math.abs(slope)/f.se[1]>=5&&f.rchi<=1.5,center,chiA:a.rchi,chiB:f.rchi}}

function run(){const c={...config(),seed:20271210},lc=cone(c),patches=anchors(),scenarios=["N0","N1","N2","N3","F-shared","F-independent","R1","R2","Rweak","N0-uncorrected"],result={},paired={};let checks=0;function ck(v,msg){if(!v)throw Error(msg);checks++}const close=(a,b,t=1e-9)=>Math.abs(a-b)<t;
let exact=collect("R1",c.seed,c,lc,patches,false),p=pooled(exact,c);ck(p.accepted&&dist(p.center,exact.truth)<1e-9,"exact");ck(exact.rows.every(r=>r.length===152),"sample count");let X=exact.rows[1].map(r=>[1,dist(r.x,exact.truth)**2]),y=exact.rows[1].map(r=>r.y),f=fit(X,y,c.noise),mx=X.reduce((s,r)=>s+r[1],0)/X.length,my=y.reduce((a,b)=>a+b,0)/y.length,sl=X.reduce((s,r,i)=>s+(r[1]-mx)*(y[i]-my),0)/X.reduce((s,r)=>s+(r[1]-mx)**2,0);ck(close(f.coef[1],sl)&&close(f.coef[0],my-sl*mx),"closed-form");ck(f.se.every(v=>Number.isFinite(v)&&v>0),"covariance");let threw=false;try{fit([[1,1],[1,1],[1,1]],[1,2,3],.1)}catch{threw=true}ck(threw,"rank deficiency");
for(let s of scenarios){let a=[];for(let i=0;i<c.trials;i++){let data=collect(s,c.seed+i,c,lc,patches),v=pooled(data,c);a.push({...v,truth:data.truth,D:data.D,minAge:data.minAge})}if(["R1","F-shared"].includes(s))paired[s]=a;
let yes=a.filter(v=>v.accepted),summ=k=>{let n=a.filter(v=>v[k]).length;return {count:n,rate:n/a.length,wilson95:wilson(n,a.length)}};let radial=["R1","R2","Rweak"].includes(s),err=radial?yes.map(v=>dist(v.center,v.truth)):[],rad=radial?yes.map(v=>Math.abs(Math.hypot(...v.center)-v.D)):[];result[s]={n:a.length,discovery:summ("discovery"),guarded:summ("accepted"),accepted_center_error_Gly:radial?{median:quantile(err,.5),p90:quantile(err,.9)}:null,accepted_distance_error_Gly:radial?{median:quantile(rad,.5),p90:quantile(rad,.9)}:null,accepted_candidate_distance_Gly:{median:quantile(yes.map(v=>Math.hypot(...v.center)),.5),p90:quantile(yes.map(v=>Math.hypot(...v.center)),.9)},median_chiA:quantile(a.map(v=>v.chiA),.5),median_chiB_if_discovered:quantile(a.filter(v=>v.chiB!==null).map(v=>v.chiB),.5)};
ck(result[s].guarded.count<=result[s].discovery.count&&result[s].discovery.count<=c.trials,"accounting "+s);ck(a.every(v=>Number.isFinite(v.chiA)&&v.minAge>0&&(!v.center||v.center.every(Number.isFinite))),"finite "+s)}
ck(JSON.stringify(paired.R1)===JSON.stringify(paired["F-shared"]),"pair equality");let gates={R1_at_least_80pct:result.R1.guarded.rate>=.8,null_each_at_most_5pct:["N0","N1","N2","N3"].every(s=>result[s].guarded.rate<=.05),F_independent_at_most_5pct:result["F-independent"].guarded.rate<=.05,shared_formation_identical:true};return {schema:"asap-b4f2/1",scope:"synthetic pooled quadratic fit, not a cosmological fit",protocol:"protocols/P-0005.md",config:c,measurements_per_field:152,scenarios:result,software_assertions:checks,performance_gates:gates,all_targeted_gates_pass:Object.values(gates).every(Boolean),notes:"Fresh seeds relative to B4-F1; paired classes share observations; quadratic family is deliberately restricted. Held-out B fits intercept and curvature but cannot move C. Independent measurement noise and ideal lookback are optimistic. No empirical geometry or calibrated center intervals."}}
console.log(JSON.stringify(run(),null,2));
