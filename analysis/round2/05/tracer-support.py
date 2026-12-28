"""Metadata-only descriptive angular counts; no physical dimension or survey null."""
import csv,gzip,io,json,math,hashlib,time
from pathlib import Path
from zipfile import ZipFile
ROOT=Path(__file__).resolve().parents[3]
archive=ROOT/'results/sdss-sky/sdss-replay.zip'
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='a098852dd385e22373918cd5448321e4e027b45cdd31d3b018281c8253068147'
start=time.perf_counter()
with ZipFile(archive) as z:
 with gzip.GzipFile(fileobj=z.open('galaktyki.csv.gz')) as f:
  reader=csv.reader(io.TextIOWrapper(f));header=next(reader);keys=('plate','ra','dec','z');idx=[header.index(k) for k in keys]
  rows=[tuple(float(r[i]) for i in idx) for r in reader]
n=len(rows);anchors=[i*n//128 for i in range(128)];radii=(.1,.25,.5,1.0);limits=[math.cos(math.radians(r)) for r in radii]
def vector(ra,dec):
 a,d=map(math.radians,(ra,dec));return math.cos(d)*math.cos(a),math.cos(d)*math.sin(a),math.sin(d)
assert sum(a*b for a,b in zip(vector(359.9,0),vector(.1,0))) > math.cos(math.radians(.25))
assert sum(a*b for a,b in zip(vector(0,89.9),vector(180,89.9))) > math.cos(math.radians(.25))
base=[vector(r[1],r[2]) for r in rows]
# A synthetic cell reflection, not a random catalogue or an inferred survey mask.
scrambled=[vector(10*math.floor(r[1]/10)+10-(r[1]%10),r[2]) for r in rows]
counts={k:{'angular':[],'redshift_window':[]} for k in ('observed_support','even_plate_mask','cell_reflection_control')}
for i in anchors:
 a=base[i];zz=rows[i][3]
 arrays={k:[[0]*4,[0]*4] for k in counts}
 for j,r in enumerate(rows):
  if j==i:continue
  near=abs(r[3]-zz)<=.005
  for name,vec in (('observed_support',base[j]),('cell_reflection_control',scrambled[j])):
   dot=sum(x*y for x,y in zip(a,vec))
   for k,lim in enumerate(limits):
    if dot>=lim:
     arrays[name][0][k]+=1;arrays[name][1][k]+=near
     if name=='observed_support' and int(r[0])%2==0:
      arrays['even_plate_mask'][0][k]+=1;arrays['even_plate_mask'][1][k]+=near
 for name in counts:
  for k,key in enumerate(('angular','redshift_window')):counts[name][key].append(arrays[name][k])
for name in counts:
 for key,data in counts[name].items():
  assert all(all(a<=b for a,b in zip(row,row[1:])) for row in data)
for i in range(128):
 for k in range(4):assert counts['even_plate_mask']['angular'][i][k]<=counts['observed_support']['angular'][i][k]
def summary(data):
 result=[]
 for k,radius in enumerate(radii):
  a=sorted(row[k] for row in data)
  result.append(dict(radius_deg=radius,mean=sum(a)/len(a),median=(a[63]+a[64])/2,zero_anchors=sum(v==0 for v in a),min=a[0],max=a[-1]))
 return result
report=dict(scope='metadata-only selected-tracer angular support diagnostics; no completeness or physical D_q',projected_columns=list(keys),rows=n,anchors=128,anchor_rule='floor(i*N/128), i=0..127; input row order',source_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),radii_deg=list(radii),redshift_half_window=.005,even_plate_sources=sum(int(r[0])%2==0 for r in rows),summaries={name:{key:summary(data) for key,data in d.items()} for name,d in counts.items()},counts=counts,elapsed_seconds=time.perf_counter()-start)
print(json.dumps(report,indent=2))
