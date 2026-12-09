// The same pure functions used in docs/index.html.
function makeModels(){
  const q=(anchor,ppm)=>anchor.Q+anchor.K_eV*ppm/1e6;
  const meanAge=(rate,T)=>T===0?0:rate===0?T/2:1/rate-T/Math.expm1(rate*T);
  const inverse=(y1,y2,k1,k2)=>Math.abs(k1-k2)<1e-10?null:{J:(y1-y2)/(k1-k2),T:y1-k1*(y1-y2)/(k1-k2)};
  const ageField=(A0,beta,D,r,cos)=>A0-beta*r*r+2*beta*D*r*cos;
  const sameDipoleAlternative=(beta,D)=>({beta:beta/2,D:D*2});
  const hz=(H0,Om,Or=.000092,n=20000)=>{const Ol=1-Om-Or;let a=0,d=0;for(let j=0;j<n;j++){let x=(j+.5)/n,e=Math.sqrt(Or+Om*x+Ol*x**4);a+=x/e;d+=1/e}const th=3.0856775814913673e19/H0/(365.25*86400*1e9);return {age:th*a/n,hubble:th,horizon:th*d/n,diameter:2*th*d/n}};
  return {q,meanAge,inverse,ageField,sameDipoleAlternative,hz};
}
export const models=makeModels();
