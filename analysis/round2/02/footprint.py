"""Geometry-only SDSS projection audit; parse only plate, ra, dec columns."""
from pathlib import Path
from zipfile import ZipFile
import hashlib,json,time
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[3]
p=root/'results/sdss-sky/sdss-replay.zip'
t=time.perf_counter()
with ZipFile(p) as z:
    data=pd.read_csv(z.open('galaktyki.csv.gz'),compression='gzip',usecols=['plate','ra','dec'])
a,d=np.radians(data.ra.to_numpy()),np.radians(data.dec.to_numpy())
x,y,z=np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)
S=np.column_stack((x,y,z,x*x-y*y,2*z*z-x*x-y*y,x*y,x*z,y*z))
G=S-S.mean(axis=0)
frame=pd.DataFrame(S)
R=S-frame.groupby(data.plate.to_numpy()).transform('mean').to_numpy()
scale=np.linalg.norm(G,axis=0)
sv=np.linalg.svd(G/scale,compute_uv=False)
sr=np.linalg.svd(R/scale,compute_uv=False)
out={'scope':'previously selected SDSS catalogue geometry only; no target columns parsed','archive_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'columns_read':['plate','ra','dec'],'rows':len(data),'plates':int(data.plate.nunique()),'modes':['x','y','z','x2-y2','2z2-x2-y2','xy','xz','yz'],'global_centered_singular_values_column_normalized':sv.tolist(),'plate_residual_singular_values_same_normalization':sr.tolist(),'plate_residual_per_mode_norm_retention':(np.linalg.norm(R,axis=0)/scale).tolist(),'plate_residual_rank':int(np.linalg.matrix_rank(R)),'runtime_seconds':time.perf_counter()-t}
print(json.dumps(out,indent=2))
