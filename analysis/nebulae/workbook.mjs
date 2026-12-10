// Usage: node workbook.mjs <results/nebulae> <output.xlsx> <preview-directory>
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {Workbook, SpreadsheetFile} from '@oai/artifact-tool';

const [data, output, previewDir] = process.argv.slice(2);
const read = async f => JSON.parse(await fs.readFile(path.join(data,f),'utf8'));
const [ph, ma, ca, h, r, feedback, freshImaging] = await Promise.all(['mixing.json','manga-transfer.json',
  'califa-transfer.json','holdout/holdout.json','holdout/legacy.json','feedback/feedback.json','feedback/legacy.json'].map(read));
const book = Workbook.create();
const [summary, oxy, narrow, broad, fresh] = ['Summary','Oxygen','H alpha selection','Broadband selection','Fresh galaxies']
  .map(name => book.worksheets.add(name));
const cell = (s,ref,v) => { s.getRange(ref).values = [[v]]; };
const formula = (s,ref,v) => { s.getRange(ref).formulas = [[v]]; };
const ink='#193447', teal='#146761', pale='#E7F2EF';
const num='0.00000;-0.00000;0.00000';
function heading(s, address){
  s.getRange(address).format={fill:teal,font:{name:'Arial',color:'#FFFFFF',size:10,bold:true},
    rowHeight:32,wrapText:true,verticalAlignment:'center'};
}
function base(s,range,title){
  s.showGridLines=false;
  s.getRange(range).format.font={name:'Arial',size:10,color:ink};
  cell(s,'A1',title);
  s.getRange('A1').format.font={name:'Arial',size:16,bold:true,color:ink};
  s.getRange('A1').format.rowHeight=30;
}
function widths(s, values) {
  for (const [k,v] of Object.entries(values)) s.getRange(k+'1:'+k+'1').format.columnWidth=v;
}
const groups = [['PHANGS–MUSE',ph.primary.hosts,.0001],['MaNGA',ma.primary.hosts,.1],['eCALIFA',ca.hosts,1]];
const oxyRows=groups.flatMap(([label,hosts,scale])=>Object.entries(hosts).map(([id,v])=>
  [label,id,v.n,...v.summed_flux.map(x=>x*scale),v.mean_resolved_q]));
base(oxy,'A1:L'+(5+oxyRows.length),'Oxygen proxy from four emission lines');
cell(oxy,'A2','Flux sums in 10⁻¹⁶ erg s⁻¹ cm⁻². eCALIFA uses catalogue intensities extracted with Hα weighting within regions.');
cell(oxy,'A3','Calibration intercept');cell(oxy,'B3',8.533);
cell(oxy,'C3','Slope magnitude');cell(oxy,'D3',.214);
cell(oxy,'F3','Marino et al. (2013)  •  https://doi.org/10.1051/0004-6361/201321956');
oxy.getRange('A5:L5').values=[['Survey','Host ID','Elements','Σ Hβ','Σ [O III]','Σ Hα','Σ [N II]',
  'Weighted mean O3N2','Pooled O3N2','Pooled Y (dex)','Resolved Y (dex)','D mix (dex)']];
heading(oxy,'A5:L5');
const last=5+oxyRows.length;
oxy.getRange('A6:H'+last).values=oxyRows;
const forms=oxyRows.map((_,i)=>{const j=i+6;return ['=LOG10((E'+j+'/D'+j+')/(G'+j+'/F'+j+'))',
  '=$B$3-$D$3*I'+j,'=$B$3-$D$3*H'+j,'=J'+j+'-K'+j];});
oxy.getRange('I6:L'+last).formulas=forms;
widths(oxy,{A:17,B:23,C:16,D:15,E:15,F:15,G:15,H:23,I:16,J:16,K:16,L:16});
oxy.getRange('D6:G'+last).setNumberFormat('0.00E+00');oxy.getRange('H6:L'+last).setNumberFormat(num);
oxy.getRange('B3').format.fill=pale;oxy.getRange('D3').format.fill=pale;oxy.freezePanes.freezeRows(5);

function policyTable(sheet, experiment, keys, labels, title, source) {
  const rows=Object.entries(experiment.hosts).map(([id,v])=>[id,v.fields??v.n_fields,
    v.budgets[1],...keys.map(k=>v.metrics[k].mae[1])]);
  base(sheet,'A1:H'+(rows.length+5),title);
  cell(sheet,'A2','Per-galaxy mean absolute error in dex over 100 orders at 50% coverage. Smaller values indicate better recovery.');
  cell(sheet,'A3',source);
  sheet.getRange('A5:H5').values=[['Host ID','Fields','Visits',...labels,'Paired gain (dex)']];
  heading(sheet,'A5:H5');
  sheet.getRange('A6:G'+(rows.length+5)).values=rows;
  sheet.getRange('H6:H'+(rows.length+5)).formulas=rows.map((_,i)=>['=F'+(i+6)+'-G'+(i+6)]);
  sheet.getRange('D6:H'+(rows.length+5)).setNumberFormat('0.000000;-0.000000;0.000000');
  widths(sheet,{A:20,B:13,C:13,D:19,E:19,F:19,G:19,H:21});sheet.freezePanes.freezeRows(5);
  return rows.length+5;
}
const l1=policyTable(narrow,h,['uniform','stratified','imaging_only','adaptive'],
  ['Uniform','Radial','Hα image only','Adaptive'],'Selecting fields with Hα information',
  'P-0009  •  Matched MaNGA galaxies and virtual fields. Gain = Hα image-only MAE minus adaptive MAE.');
const l2=policyTable(broad,r,['stratified','shuffled_r','area','r_light'],
  ['Radial','Shuffled r','Field area','Observed r band'],'Selecting fields with independent r-band imaging',
  'P-0010  •  Legacy Surveys DR9 and MaNGA. Gain = area-based MAE minus r-band MAE.');
for (const [id, host] of Object.entries(feedback.hosts)) {
  host.metrics.radial = freshImaging.hosts[id].metrics.stratified;
}
const l3=policyTable(fresh,feedback,['area','radial','r_light','learned'],
  ['Field area','Radial','Observed r band','Learned rule'],'Feedback on previously unseen galaxies',
  'P-0011  •  Feedback weight selected on development galaxies. Paired gain = observed r MAE minus learned-rule MAE.');

base(summary,'A1:F19','Nebular mixing and observing decisions');
widths(summary,{A:28,B:15,C:18,D:20,E:22,F:20});
cell(summary,'A2','A galaxy is the statistical unit. Spectral elements and repeated orders are nested within each galaxy.');
summary.getRange('A4:F4').values=[['Survey','Galaxies','Elements','Median D (dex)','95% lower (dex)','95% upper (dex)']];
heading(summary,'A4:F4');
let start=6;
const ci=[ph.primary.median_signed_ci95,ma.primary.summary.ci95,ca.summary.ci95];
groups.forEach(([label,hosts],i)=>{
  const row=5+i,end=start+Object.keys(hosts).length-1;
  cell(summary,'A'+row,label);formula(summary,'B'+row,'=COUNT(Oxygen!C'+start+':C'+end+')');
  formula(summary,'C'+row,'=SUM(Oxygen!C'+start+':C'+end+')');
  formula(summary,'D'+row,'=MEDIAN(Oxygen!L'+start+':L'+end+')');
  summary.getRange('E'+row+':F'+row).values=[ci[i]];start=end+1;
});
summary.getRange('D5:F7').setNumberFormat(num);
cell(summary,'A8','The 95% limits are fixed bootstrap results for the recorded calibration. The median recalculates from Oxygen.');
summary.getRange('A10:F10').values=[['Experiment','Galaxies','Control MAE','Compared MAE','Paired gain (dex)','Relative gain']];
heading(summary,'A10:F10');
for (const [row,label,s,l,control,compared] of [
  [11,'P-0009  •  adaptive',narrow,l1,'F','G'],[12,'P-0010  •  observed r',broad,l2,'F','G'],
  [13,'P-0011  •  feedback',fresh,l3,'F','G'],[14,'P-0011  •  observed r',fresh,l3,'D','F']]) {
  cell(summary,'A'+row,label);
  const link="'"+s.name+"'!";
  formula(summary,'B'+row,'=COUNT('+link+'B6:B'+l+')');
  formula(summary,'C'+row,'=AVERAGE('+link+control+'6:'+control+l+')');
  formula(summary,'D'+row,'=AVERAGE('+link+compared+'6:'+compared+l+')');
  formula(summary,'E'+row,'=C'+row+'-D'+row);formula(summary,'F'+row,'=E'+row+'/C'+row);
}
summary.getRange('C11:E14').setNumberFormat('0.000000;-0.000000;0.000000');
summary.getRange('F11:F14').setNumberFormat('0.0%;-0.0%;0.0%');
cell(summary,'A15','P-0011 tests both the learned feedback weight and the r-image advantage in a fresh block.');
cell(summary,'A16','Catalogue sources');
cell(summary,'A17','PHANGS–MUSE DR1.1  •  https://doi.org/10.18727/archive/47');
cell(summary,'A18','MaNGA DR17  •  https://www.sdss4.org/dr17/manga/     eCALIFA  •  https://ifs.astroscu.unam.mx/CALIFA/HII_regions/');
cell(summary,'A19','Legacy Surveys DR9  •  https://www.legacysurvey.org/dr9/description/');
summary.getRange('A16').format.font={name:'Arial',bold:true,color:teal,size:10};

const old=oxy.getRange('D3').values[0][0];cell(oxy,'D3',0);
book.recalculate();assert.ok(Math.abs(summary.getRange('D5').values[0][0])<1e-12);
cell(oxy,'D3',old);book.recalculate();
assert.ok(Math.abs(summary.getRange('D5').values[0][0]-ph.primary.median_signed)<1e-10);
assert.ok(Math.abs(summary.getRange('E11').values[0][0]-h.performance['0.5'].comparisons.imaging_only_minus_adaptive.difference)<1e-10);
assert.ok(Math.abs(summary.getRange('E12').values[0][0]-r.performance['0.5'].comparisons.area_minus_r.difference)<1e-10);
assert.ok(Math.abs(summary.getRange('E13').values[0][0]-feedback.performance['0.5'].comparisons.r_light_minus_learned.difference)<1e-10);
assert.ok(Math.abs(summary.getRange('E14').values[0][0]-feedback.performance['0.5'].comparisons.area_minus_r_light.difference)<1e-10);
const errors=await book.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!',
  options:{useRegex:true,maxResults:10},summary:'formula errors'});
console.log(errors.ndjson);
await fs.mkdir(previewDir,{recursive:true});
for(const [s,range] of [[summary,'A1:F19'],[oxy,'A1:L12'],[narrow,'A1:H12'],[broad,'A1:H12'],[fresh,'A1:H12']]){
  const view=await book.render({sheetName:s.name,range,scale:1.15,format:'png'});
  await fs.writeFile(path.join(previewDir,s.name+'.png'),new Uint8Array(await view.arrayBuffer()));
}
await fs.mkdir(path.dirname(output),{recursive:true});
await (await SpreadsheetFile.exportXlsx(book)).save(output);
