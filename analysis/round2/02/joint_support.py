"""In-memory exact-spectrum support geometry; no IDs exported or target fields read."""
import argparse,contextlib,io,runpy,json,time
from pathlib import Path
import numpy as np,pandas as pd
from astropy.io import fits
from zipfile import ZipFile
from scipy.linalg import eigh
start=time.perf_counter();here=Path(__file__).parent
with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(here/'footprint.py'))
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('stage',type=Path,help='directory containing the historical NYU metadata')
root=m['root'];S=m['S'];stage=parser.parse_args().stage
master=np.loadtxt(stage/'id.dat',usecols=[0],dtype=int)
with fits.open(stage/'object_sdss_spectro.fits',memmap=True) as f:
    keys=np.column_stack([f[1].data[k][master] for k in ['PLATE','MJD','FIBERID']])
lookup=set(map(tuple,keys[(keys>0).all(axis=1)]))
with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as f:
    d=pd.read_csv(f.open('galaktyki.csv.gz'),compression='gzip',usecols=['plate','mjd','fiberid'])
keep=np.array([tuple(k) in lookup for k in d[['plate','mjd','fiberid']].to_numpy()])
def grams(k):
    s=S[k];g=s-s.mean(axis=0);p=d.plate.to_numpy()[k]
    r=s-pd.DataFrame(s).groupby(p).transform('mean').to_numpy()
    return g.T@g,r.T@r
full,fullp=grams(np.ones(len(S),dtype=bool));sub,subp=grams(keep)
assert keep.sum()==107462
out={'scope':'exact key support only, not conservative consistency subset or scientific selection','columns_read_B0':['plate','mjd','fiberid','ra','dec'],'rows_full':len(S),'rows_matched':int(keep.sum()),'plates_matched':int(d.plate[keep].nunique()),'global_information_retention_relative_full':eigh(sub,full,eigvals_only=True).tolist(),'plate_residual_information_retention_relative_full_plate_residual':eigh(subp,fullp,eigvals_only=True).tolist(),'local_ids_exported':False,'runtime_seconds':time.perf_counter()-start}
print(json.dumps(out,indent=2))
