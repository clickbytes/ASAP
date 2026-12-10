import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
function makeFigures(s,i,t){
  const W=1200,bg="#0b1425",panel="#15243a",border="#33475f",txt="#eef4fd",muted="#b7c8df",teal="#64e0c3",gold="#ffd285",red="#ff9a9a",blue="#8dbcf9",white="#ffffff";
  const esc=x=>String(x).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;");
  const tx=(x,y,v,size=20,color=txt,weight=400,anchor="start")=>`<text x="${x}" y="${y}" fill="${color}" font-family="system-ui,Arial,sans-serif" font-size="${size}" font-weight="${weight}" text-anchor="${anchor}">${esc(v)}</text>`;
  const lines=(x,y,arr,size=19,color=muted,gap=28)=>arr.map((v,k)=>tx(x,y+k*gap,v,size,color)).join("");
  const rect=(x,y,w,h,fill=panel,stroke=border,r=14)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${r}" fill="${fill}" stroke="${stroke}" stroke-width="1.5"/>`;
  const ln=(x1,y1,x2,y2,c=border,w=2,dash="")=>`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${c}" stroke-width="${w}" ${dash?'stroke-dasharray="'+dash+'"':""}/>`;
  const circle=(x,y,r,fill,stroke="none",op=1)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="${stroke}" opacity="${op}"/>`;
  const arrow=(x1,y1,x2,y2,c=blue,dash="")=>ln(x1,y1,x2,y2,c,2.4,dash)+`<path d="M${x2-8*Math.cos(Math.atan2(y2-y1,x2-x1)-.5)} ${y2-8*Math.sin(Math.atan2(y2-y1,x2-x1)-.5)} L${x2} ${y2} L${x2-8*Math.cos(Math.atan2(y2-y1,x2-x1)+.5)} ${y2-8*Math.sin(Math.atan2(y2-y1,x2-x1)+.5)}" stroke="${c}" fill="none" stroke-width="2.4"/>`;
  const path=(d,c,w=3,fill="none",dash="")=>`<path d="${d}" fill="${fill}" stroke="${c}" stroke-width="${w}" ${dash?'stroke-dasharray="'+dash+'"':""}/>`;
  const make=(n,title,sub,body,H=620)=>`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(sub)}</desc><rect width="${W}" height="${H}" fill="${bg}"/><rect x="0" y="0" width="8" height="${H}" fill="${teal}"/>${tx(48,39,"ASAP  /  RESEARCH COMPENDIUM  /  "+n,15,teal,700)}${tx(48,88,title,35,txt,700)}${tx(48,120,sub,18,muted)}${body}${ln(48,H-45,1152,H-45,border)}${tx(48,H-20,"CLICKBYTES  •  EXPLORATORY PROGRAMME  •  2026-12-09",14,muted,600)}${tx(1152,H-20,"NO NEW EMPIRICAL DISCOVERY",14,gold,600,"end")}</svg>\n`;
  const card=(x,y,w,h,label,headline,arr,color=teal)=>rect(x,y,w,h)+tx(x+22,y+29,label,15,color,700)+tx(x+22,y+64,headline,25,txt,700)+lines(x+22,y+96,arr,17,muted,25);
  const a={};
  let body="";
  const coverNodes=[["01  /  NUCLEAR PHYSICS","Can stability evolve?",["Same nuclear state","Different cosmic epoch"],teal],["02  /  CHRONOMETRY","Can matter tell time?",["Calibrate internal clocks","Separate age from formation"],blue],["03  /  COSMOLOGY","Can clocks map space?",["Test radial age residuals","Separate horizon from size"],gold]];
  for(let k=0;k<3;k++){let x=48+k*376;body+=card(x,178,352,180,...coverNodes[k]);if(k<2)body+=arrow(x+353,268,x+375,268)}
  body+=rect(48,391,1104,113,"#102d34","#397d78")+tx(70,424,"THE RESEARCH LOOP",15,teal,700)+tx(70,460,"Matter  ↔  clocks  ↔  cosmic history  ↔  geometry",30,txt,700)+tx(70,485,"Dashed or conditional links require independent evidence; no preferred center or varying constant detected.",17,muted);
  a["01-overview.svg"]=make("01","From nuclear stability to cosmic geometry","Age-dependent Stability of Atomic Populations  |  One programme, three directions",body,570);
  body="";
  const stages=[["H0 / H1","Fixed laws + environment","Known null / positive control",teal],["H2","Cosmic coupling drift","Open; restricted screen negative",gold],["H3","Age of an individual state","Open; mixture is a confounder",gold],["H4a","Matter as calibrated clock","Known with assumptions",teal],["H4b / H4c","Matter, geometry, relational time","GR known; extra coupling open",gold],["H5a / H5b / H5c","Age map → geometry / extent","Conditional inverse; open",gold]];
  for(let k=0;k<6;k++){let x=48+(k%2)*560,y=155+Math.floor(k/2)*126;let [tag,head,status,c]=stages[k];body+=rect(x,y,544,108)+tx(x+20,y+26,tag,16,c,700)+tx(x+20,y+57,head,23,txt,700)+tx(x+20,y+84,status,17,muted);if(k%2===0)body+=arrow(x+544,y+54,x+560,y+54,blue)}
  body+=rect(48,546,1104,77,"#30232c","#6b464f")+tx(70,577,"NEGATIVE RESULTS ARE PART OF THE MAP",16,red,700)+tx(70,605,"0/3 crossings  •  mean age is not universal time  •  center and extent are not identifiable from ages alone",17,txt);
  a["02-hypothesis-map.svg"]=make("02","The full hypothesis tree","Known physics, testable candidates, and rejected unconditional inferences",body,695);
  body="";
  const clocks=[["t_U","Cosmic epoch",["Comoving FLRW time","Model and origin dependent"],blue],["τ","Proper time",["Worldline elapsed time","Local decay law uses τ"],teal],["a","Preparation age",["τ − τ_preparation","Resets after relevant events"],gold]];
  for(let k=0;k<3;k++){let x=48+k*376;body+=rect(x,160,352,153)+tx(x+20,202,clocks[k][0],33,clocks[k][3],700)+tx(x+20,238,clocks[k][1],22,txt,700)+lines(x+20,264,clocks[k][2],17,muted,23)}
  body+=rect(48,340,1104,184)+tx(70,374,"A NUCLEAR STATE HAS SEVERAL DIFFERENT NOTIONS OF STABILITY",16,teal,700);
  const ss=[["Q > 0","Energetic permission"],["Sₙ, Sₚ","Particle binding"],["Γ / ℏ","Decay rate"],["exp(−∫λ dτ)","Survival"],["Yᵢ","Abundance"]];
  for(let k=0;k<5;k++){let x=70+k*216;body+=rect(x,397,204,93,"#0f1c30",border,9)+tx(x+102,431,ss[k][0],25,txt,700,"middle")+tx(x+102,462,ss[k][1],15,muted,400,"middle")}
  a["03-three-clocks.svg"]=make("03","Three clocks, five meanings of stability","A nuclide is not an element; an abundance is not a decay rate.",body,590);
  body="";
  const x0=380,x1=1110,L=x=>x0+(Math.log10(x)+2)/(Math.log10(300)+2)*(x1-x0);
  [0.01,.1,1,10,100].forEach(v=>{let x=L(v);body+=ln(x,170,x,419,border,1)+tx(x,442,String(v),16,muted,400,"middle")});
  const envelope=s.clock.abs*1e6;
  body+=ln(L(envelope),170,L(envelope),419,teal,3,"6 4")+tx(L(envelope)+10,160,"Clock-only envelope: "+envelope.toFixed(5)+" ppm",16,teal,700);
  const labels=["¹¹⁵In → ¹¹⁵Sn*","¹⁸⁷Re → ¹⁸⁷Os","¹⁶³Ho → ¹⁶³Dy (EC)"];
  s.channels.forEach((v,k)=>{let y=210+k*83;let end=L(Math.abs(v.cross_ppm));body+=tx(48,y+6,labels[k],21,txt,600)+tx(48,y+29,"|ΔQ|max = "+v.shift_bound_eV.toFixed(3)+" eV",16,muted)+rect(x0,y-11,end-x0,22,"#33415b","none",5)+circle(end,y,6,gold)+tx(Math.min(end+12,1108),y+5,Math.abs(v.cross_ppm).toFixed(2)+" ppm",17,gold,600,end>1000?"end":"start")});
  body+=tx(745,470,"|fractional α change|  [ppm, logarithmic]",16,muted,400,"middle")+rect(48,492,1104,76,"#102d34","#397d78")+tx(70,523,"0 / 3 selected thresholds crossed",23,teal,700)+tx(70,547,"8 Gyr linear extrapolation; frozen Coulomb derivative. Not a full nuclear-response calculation.",17,muted);
  a["04-stability-screen.svg"]=make("04","Nuclear thresholds versus a restricted drift bound","Measured Q anchors + simplified sensitivities; the plotted values are model-dependent.",body,635);
  body="";
  body+=rect(48,160,525,320)+tx(70,194,"ENVIRONMENTAL CONTROL",16,teal,700)+tx(70,231,"¹⁸⁷Re: same nucleus, different charge",22,txt,700);
  const maxY=Math.log10(s.inputs.Re.neutral), lx=v=>70+465*Math.log10(v)/maxY;
  [["Neutral atom",s.inputs.Re.neutral,blue],["Fully stripped ion",s.inputs.Re.bare,teal]].forEach((v,k)=>{let y=270+k*78;body+=tx(70,y,v[0],17,muted)+rect(70,y+13,lx(v[1])-70,19,v[2],"none",4)+tx(70,y+52,k===0?"42 Gyr":"32.9 ± 2.0 yr",22,txt,700)});
  body+=tx(70,451,"~1.28 × 10⁹ faster decay (quoted values)",19,teal,700);
  body+=rect(593,160,559,320)+tx(615,194,"SYNTHETIC TWO-CLOCK CONTROL",16,blue,700)+tx(615,235,"y₁ = T + K₁ J",24,txt,600)+tx(615,268,"y₂ = T + K₂ J",24,txt,600)+lines(615,309,["T = elapsed time; J = integrated perturbation.","Distinct responses identify two unknowns","in a calibrated two-parameter model.","Equal responses leave a rank deficiency."],18,muted,31)+tx(615,451,"Environment must be modeled before age.",19,gold,600);
  a["05-environment-and-clocks.svg"]=make("05","The same matter is not always the same clock","Re-187 experiment is empirical; the inverse-clock algebra is a synthetic control.",body,550);
  body="";
  body+=rect(48,158,552,374)+tx(70,190,"SAME 4.6 Gyr TRACER AGE",16,blue,700);
  const mods=["Matter only","Matter + Λ","Matter + w = −0.5"];
  i.models.forEach((m,k)=>{let y=231+k*85,w=460*m.cosmic_age_Gyr/14,tw=460*4.6/14;body+=tx(70,y,mods[k],18,txt,600)+tx(568,y,m.cosmic_age_Gyr.toFixed(2)+" Gyr",17,muted,600,"end")+rect(70,y+15,w-tw,25,"#43536e","none",4)+rect(70+w-tw,y+15,tw,25,teal,"none",4)});
  body+=rect(70,487,15,15,teal,"none",2)+tx(92,500,"Tracer history",15,muted)+rect(240,487,15,15,"#43536e","none",2)+tx(262,500,"Before tracer formation",15,muted);
  body+=rect(620,158,532,374)+tx(642,190,"RENEWAL DESTROYS A GLOBAL MEAN-AGE CLOCK",15,gold,700);
  const px=v=>675+445*v/20,py=v=>465-210*v/2.5;
  [0,1,2].forEach(v=>{body+=ln(675,py(v),1120,py(v),border,1)+tx(665,py(v)+5,v,15,muted,400,"end")});[0,5,10,15,20].forEach(v=>{body+=ln(px(v),255,px(v),465,border,1)+tx(px(v),487,v,15,muted,400,"middle")});
  // Round display coordinates so last-bit differences in Math.expm1 render identically across engines.
  let curve=[];for(let k=0;k<=100;k++){let v=k*.2;let age=v===0?0:2-v/Math.expm1(.5*v);curve.push(`${k?"L":"M"}${px(v)} ${Number(py(age).toFixed(8))}`)}body+=path(curve.join(" "),teal,4)+ln(675,py(2),1120,py(2),gold,2,"6 4")+tx(675,237,"Mean age [Gyr]",16,muted)+tx(1120,513,"System duration [Gyr]",15,muted,400,"end");
  a["06-inverse-time.svg"]=make("06","Why matter age alone cannot identify cosmic time","I-0003  |  controlled model counterexamples, not competing observational cosmology fits.",body,600);
  body="";
  body+=rect(48,158,536,346)+tx(70,190,"FLRW: NO PREFERRED SPATIAL CENTER",16,teal,700);
  for(let x=0;x<8;x++)for(let y=0;y<5;y++)body+=circle(96+x*61,233+y*49,4,"#83a0be","none",.75);
  body+=`<circle cx="218" cy="331" r="89" fill="#64e0c3" fill-opacity=".08" stroke="${teal}" stroke-width="2" stroke-dasharray="6 4"/><circle cx="401" cy="331" r="89" fill="#8dbcf9" fill-opacity=".08" stroke="${blue}" stroke-width="2" stroke-dasharray="6 4"/>`+circle(218,331,7,teal)+circle(401,331,7,blue)+tx(218,448,"Observer A",17,teal,600,"middle")+tx(401,448,"Observer B",17,blue,600,"middle")+tx(70,482,"Each observer has its own observable region.",17,muted);
  body+=rect(604,158,548,346)+tx(626,190,"RADIAL RESIDUAL: CONDITIONAL CANDIDATE",16,gold,700);
  let cx=839,cy=332;for(let r=125;r>=25;r-=25)body+=`<circle cx="${cx}" cy="${cy}" r="${r}" fill="#64e0c3" fill-opacity=".035" stroke="${teal}" stroke-opacity=".55" stroke-dasharray="5 5"/>`;body+=circle(cx,cy,7,gold)+circle(cx+97,cy,6,blue)+arrow(cx+91,cy,cx+10,cy,gold)+tx(cx,cy-15,"C",20,gold,700,"middle")+tx(cx+97,cy+24,"Observer",16,blue,600,"middle")+tx(cx+48,cy-10,"D",17,txt,700,"middle")+tx(626,482,"Requires a physical radial field; not a Big Bang map.",17,muted);
  body+=rect(48,528,1104,70,"#30232c","#6b464f")+tx(70,557,"LIGHT-CONE WARNING",16,red,700)+tx(70,582,"Equal observed redshift is not equal preparation age; correct jointly for lookback, geometry and formation.",17,txt);
  a["07-geometry.svg"]=make("07","The Big Bang is not a spatial explosion in FLRW","An LTB symmetry center or a material-cloud origin is a separate hypothesis.",body,663);
  body="";
  body+=rect(48,155,536,350)+tx(70,188,"INJECTED QUADRATIC PROFILE",16,blue,700)+tx(70,224,"A(x) = A₀ − β|x|² + g·x",26,txt,600)+tx(70,259,"C = g / (2β)  •  D = |C|",24,teal,700);
  const centerX=290,centerY=378,scale=20;
  for(let rr of t.config.radii){body+=`<circle cx="${centerX}" cy="${centerY}" r="${rr*scale}" fill="none" stroke="${border}" stroke-width="1.8"/>`;for(let k=0;k<4;k++){let th=k*Math.PI/2;body+=circle(centerX+rr*scale*Math.cos(th),centerY+rr*scale*Math.sin(th),4,blue)}}
  body+=circle(centerX,centerY,6,txt)+circle(centerX+3*scale,centerY-4*scale,7,gold)+arrow(centerX,centerY,centerX+3*scale,centerY-4*scale,gold)+tx(centerX+3*scale+12,centerY-4*scale-7,"C = (3, 4, 0) Gly",15,gold,600)+tx(70,486,"18 samples in 3D; 2D cross-section illustrated.",15,muted);
  body+=rect(604,155,548,350)+tx(626,188,"CONDITIONAL INVERSION",16,teal,700)+tx(626,228,"5.00 Gly",39,txt,700)+tx(626,254,"Noiseless recovered distance (injected 5 Gly)",16,muted);
  let q=t.noise.D,X=v=>652+(v-3)*460/5;
  body+=ln(X(3),316,X(8),316,border,2);[3,4,5,6,7,8].forEach(v=>{body+=ln(X(v),310,X(v),324,border,2)+tx(X(v),345,v,15,muted,400,"middle")});
  body+=ln(X(q[0]),316,X(q[2]),316,teal,8)+circle(X(q[1]),316,8,white)+ln(X(5),294,X(5),332,gold,2,"4 3");
  body+=tx(626,376,`2,000 noisy trials: ${q[0].toFixed(2)}–${q[2].toFixed(2)} Gly (central 95%)`,19,txt,600)+lines(626,413,["Known profile and independent Gaussian noise.","Formation nuisance permits an identical 10 Gly fit.","No empirical center estimate."],17,muted,26);
  body+=rect(48,529,1104,74,"#30232c","#6b464f")+tx(70,559,"DEGENERACY: THE SAME AGE FIELD CAN HIDE DIFFERENT CENTERS",17,red,700)+tx(70,584,"Without an independently known curvature β, the dipole only identifies the product βC.",18,txt);
  a["08-tomography.svg"]=make("08","Can a radial age residual recover a center?","I-0004  |  synthetic profile, known formation history and flat reference geometry.",body,669);
  body="";
  const sizes=[["Age × c",t.geometry.age_Gyr],["Hubble radius",t.geometry.hubble_radius_Gly],["Particle horizon radius",t.geometry.horizon_Gly],["Observable diameter",t.geometry.horizon_Gly*2]];
  sizes.forEach((v,k)=>{let y=174+k*71;body+=tx(48,y+8,v[0],21,txt,600)+rect(325,y-9,740,23,"#17253a","none",5)+rect(325,y-9,740*v[1]/sizes[3][1],23,k===2||k===3?teal:blue,"none",5)+tx(1152,y+9,v[1].toFixed(2)+" Gly",21,txt,700,"end")});
  body+=rect(48,467,1104,93,"#30232c","#6b464f")+tx(70,502,"TOTAL EXTENT: UNKNOWN",26,red,700)+tx(70,534,"Horizon ≠ global boundary. Curvature, topology or an independently established material front is required.",18,txt);
  a["09-size.svg"]=make("09","The observable universe is not the whole universe","Illustrative flat reference: H₀ = 67.4 km s⁻¹ Mpc⁻¹, Ωm = 0.315; distances today.",body,628);
  body="";
  const dep=[["SEED / OBJECTIVITY","Dimensionless couplings, O6"],["TIME-MATTERS / MASS CONFUSION","Clock definitions and scale tests"],["NICEIL / BABE","State atlas and reaction histories"],["GERG","Observation window / selection"],["MATTER","Provenance and independent evidence"],["HALF-LIFE-3 / FATE-OF-CARBON","Chronometry and material provenance"]];
  dep.forEach((v,k)=>{let x=48+(k%2)*700,y=161+Math.floor(k/2)*111;body+=rect(x,y,404,88)+tx(x+16,y+29,v[0],16,teal,700)+tx(x+16,y+58,v[1],17,txt);let left=k%2===0;body+=arrow(left?x+404:x,left?y+44:y+44,left?490:710,left?330:330,blue)});
  body+=rect(490,258,220,146,"#102d34","#397d78")+tx(600,294,"ASAP",32,teal,700,"middle")+tx(600,326,"Response + inference",17,txt,600,"middle")+tx(600,350,"CMAT",19,gold,700,"middle")+tx(600,375,"Falsification gates",16,muted,400,"middle");
  body+=rect(48,502,1104,72)+tx(70,532,"NO DUPLICATE ENGINES",17,teal,700)+tx(70,556,"16 pinned submodules; versioned interfaces and independent evidence checks still required.",17,muted);
  a["10-architecture.svg"]=make("10","ASAP within the clickbytes research ecosystem","Pinned sibling references; proposed responsibilities, not an implemented integration graph.",body,640);
  return a;
}
const load=name=>JSON.parse(fs.readFileSync(path.join(root,'results',name+'.json'),'utf8'));
const files=makeFigures(load('screen'),load('inverse'),load('tomography'));
fs.mkdirSync(path.join(root,'docs','figures'),{recursive:true});
for(const [name,svg] of Object.entries(files)){const p=path.join(root,'docs','figures',name);if(process.argv.includes('--check')){if(fs.readFileSync(p,'utf8').replace(/\r\n/g,'\n')!==svg)throw new Error('stale figure: '+name)}else fs.writeFileSync(p,svg);}
console.log('Figures '+(process.argv.includes('--check')?'verified':'generated')+': '+Object.keys(files).length);
