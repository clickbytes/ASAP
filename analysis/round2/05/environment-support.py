"""Metadata-only descriptive angular support by provisional group multiplicity."""
import contextlib,io,json,runpy,sys,csv,gzip,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.spatial import cKDTree
start=time.perf_counter();root=Path(__file__).resolve().parents[3];stage=sys.argv[1]
sys.argv=['eligibility-ledger.py',stage]
with contextlib.redirect_stdout(io.StringIO()):L=runpy.run_path(str(root/'analysis/round2/03/eligibility-ledger.py'),run_name='__main__')
d=L['data'];idx=d['indices'];clean=L['keep'] & np.array([L['support'][int(L['group'][j])]['corrected']==0 and L['support'][int(L['group'][j])]['missing_key']==0 for j in idx])
with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as ar:
 with gzip.GzipFile(fileobj=ar.open('galaktyki.csv.gz')) as f:
  reader=csv.reader(io.TextIOWrapper(f));header=next(reader);keys=('plate','mjd','fiberid','ra','dec','z');pos=[header.index(k) for k in keys];raw=[tuple(r[i] for i in pos) for r in reader]
lookup={tuple(map(int,r[:3])):i for i,r in enumerate(raw)}
arr=np.array([[float(r[3]),float(r[4]),float(r[5]),int(r[0])] for r in raw]);ra,dec=np.deg2rad(arr[:,:2]).T;xyz=np.column_stack((np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)));tree=cKDTree(xyz)
labels={};roster=[]
for k in np.flatnonzero(clean):
 j=idx[k];key=tuple(int(d['selected'][name][j]) for name in ('PLATE','MJD','FIBERID'));i=lookup[key];group=int(L['group'][j]);label=int(L['rich'][group]>1);shell=int(d['m'][k,3]);labels[i]=group;roster.append((i,label,shell))
assert len(roster)==98517
radii=(.1,.25,.5,1.);results=[]
for shell in range(1,5):
 for label in (0,1):
  pool=sorted(i for i,l,s in roster if l==label and s==shell);anchors=[pool[k*len(pool)//128] for k in range(min(128,len(pool)))];records=[]
  for i in anchors:
   for radius in radii:
    neighbors=[j for j in tree.query_ball_point(xyz[i],2*np.sin(np.deg2rad(radius)/2)) if j!=i]
    window=[j for j in neighbors if abs(arr[j,2]-arr[i,2])<=.005]
    records.append(dict(radius_deg=radius,angular=len(neighbors),window=len(window),even_plate_window=sum(int(arr[j,3])%2==0 for j in window),clean_window=sum(j in labels for j in window),other_group_clean_window=sum(j in labels and labels[j]!=labels[i] for j in window)))
  summary=[]
  for radius in radii:
   sample=[r for r in records if r['radius_deg']==radius];summary.append(dict(radius_deg=radius,**{key:float(np.mean([r[key] for r in sample])) for key in ('angular','window','even_plate_window','clean_window','other_group_clean_window')}))
  results.append(dict(shell=shell,label='multirow' if label else 'singleton',eligible_rows=len(pool),anchors=len(anchors),anchor_mean_z=float(arr[anchors,2].mean()),summary=summary))
print(json.dumps(dict(scope='metadata-only descriptive signed angular-support contrasts; provisional labels; no target scores',clean_roster=len(roster),source_rows=len(raw),radii_deg=list(radii),redshift_half_window=.005,anchor_rule='first 128 evenly spaced indices per shell-label, sorted original replay index',results=results,elapsed_seconds=time.perf_counter()-start),indent=2))
