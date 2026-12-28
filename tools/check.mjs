import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
import {models} from '../analysis/demo-models.mjs';

const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const read=p=>fs.readFileSync(path.join(root,p),'utf8').replace(/\r\n/g,'\n');
const run=p=>execFileSync(process.execPath,[path.join(root,p)],{cwd:root,encoding:'utf8'});
execFileSync(process.execPath,[path.join(root,'tools/check-submodules.mjs')],{cwd:root,stdio:'inherit'});
execFileSync(process.execPath,[path.join(root,'tools/check-directions.mjs')],{cwd:root,stdio:'inherit'});
let total=0;
for(const name of ['screen','inverse','tomography','fractal/b4f1','fractal/b4f2']){
 const actual=JSON.parse(run('analysis/'+name+'.mjs')), expected=JSON.parse(read('results/'+name+'.json'));
 // Compare numeric results with relative tolerance across JS engines; preserve nulls and exact structure.
 const check=(a,b)=>{if(typeof a==='number'&&typeof b==='number'){assert.ok(Math.abs(a-b)<=1e-10*Math.max(1,Math.abs(a),Math.abs(b)),name+' numeric mismatch: '+a+' vs '+b);return}if(a!==null&&b!==null&&typeof a==='object'&&typeof b==='object'){assert.deepEqual(Object.keys(a),Object.keys(b));for(const k of Object.keys(a))check(a[k],b[k]);return}assert.deepEqual(a,b)};
 check(actual,expected);const count=actual.tests_passed??actual.software_assertions;total+=count;console.log(name+': '+count+' assertions, stored result matched');
}
execFileSync(process.execPath,[path.join(root,'tools/render-figures.mjs'),'--check'],{cwd:root,stdio:'inherit'});
execFileSync(process.execPath,[path.join(root,'tools/render-b4f.mjs'),'--check'],{cwd:root,stdio:'inherit'});
const html=read('docs/index.html'),snapshot=JSON.parse(html.match(/const data=(.*?);\n/)[1]);
const s=JSON.parse(read('results/screen.json')),i=JSON.parse(read('results/inverse.json')),t=JSON.parse(read('results/tomography.json'));
assert.deepEqual(snapshot.screen.channels,s.channels);assert.deepEqual(snapshot.screen.interval,s.clock.delta_alpha.map(v=>v*1e6));
assert.deepEqual(snapshot.inverse.models,i.models);assert.deepEqual(snapshot.geometry.config,t.config);assert.deepEqual(snapshot.geometry.noise,t.noise);
assert.ok(Math.abs(models.meanAge(.5,20)-i.stationary_population.finite_start[3].mean_age_Gyr)<1e-10);
assert.equal(models.inverse(1,1,1,1),null);
assert.ok(Math.abs(models.hz(67.4,.315,.000092,100000).horizon-t.geometry.horizon_Gly)<1e-8);
const ids=[...html.matchAll(/\bid="([^"]+)"/g)].map(x=>x[1]);assert.equal(ids.length,new Set(ids).size);
function files(dir){return fs.readdirSync(dir,{withFileTypes:true}).flatMap(d=>(d.name==='.git'||(dir===root&&d.name==='related'))?[]:d.isDirectory()?files(path.join(dir,d.name)):[path.join(dir,d.name)])}
let count=0;for(const p of files(root).filter(p=>p.endsWith('.md'))){for(const m of fs.readFileSync(p,'utf8').matchAll(/\]\(([^)\s]+)\)/g)){const link=m[1];if(/^(?:[a-z]+:|#)/i.test(link))continue;const local=link.split('#')[0];if(!local)continue;assert.ok(fs.existsSync(path.resolve(path.dirname(p),decodeURIComponent(local))),'missing link '+link+' in '+p);count++}}
console.log('Research assertions: '+total+'; embedded demo snapshot and model controls verified; '+count+' relative Markdown links resolved.');
