import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {execFileSync} from 'node:child_process';
import assert from 'node:assert/strict';
const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const git=(...args)=>execFileSync('git',args,{cwd:root,encoding:'utf8'}).trim();
const manifest=JSON.parse(fs.readFileSync(path.join(root,'research/submodules.json'),'utf8'));
const configured=git('config','-f','.gitmodules','--get-regexp','^submodule\\..*\\.path$').split('\n').filter(Boolean);
const staged=git('ls-files','--stage','--','related').split('\n').filter(Boolean).map(line=>line.match(/^(\d+) ([0-9a-f]{40}) 0\t(.+)$/)).filter(Boolean);
assert.equal(configured.length,manifest.modules.length);
assert.equal(staged.length,manifest.modules.length);
const seen=new Set();
for(const m of manifest.modules){
 assert.ok(!seen.has(m.path),'duplicate '+m.path);seen.add(m.path);
 assert.equal(git('config','-f','.gitmodules','--get','submodule.'+m.path+'.path'),m.path);
 assert.equal(git('config','-f','.gitmodules','--get','submodule.'+m.path+'.url'),m.url);
 assert.equal(git('config','-f','.gitmodules','--get','submodule.'+m.path+'.update'),'checkout');
 const entry=staged.find(e=>e[3]===m.path);assert.ok(entry,'missing gitlink '+m.path);
 assert.equal(entry[1],'160000');assert.equal(entry[2],m.commit);
}
console.log(manifest.modules.length+' gitlinks, URLs and pinned commit IDs verified against index. Initialization not required.');
