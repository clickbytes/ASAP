"""Exploratory one-arcsec candidate identities; no physical isolation labels."""
import argparse,csv,gzip,io,json
from collections import Counter
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits

p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args()
nyu=np.loadtxt(a.stage/'lss.dat',usecols=(3,4,5))
root=Path(__file__).resolve().parents[3]
with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as archive:
    with gzip.GzipFile(fileobj=archive.open('galaktyki.csv.gz')) as f:
        reader=csv.reader(io.TextIOWrapper(f));h=next(reader)
        ix=[h.index(k) for k in ('ra','dec','z','shell')]
        b0=np.array([[float(r[i]) for i in ix] for r in reader])
def xyz(ra,dec):
    ra,dec=np.deg2rad(ra),np.deg2rad(dec)
    return np.column_stack((np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)))
tree=cKDTree(xyz(nyu[:,0],nyu[:,1]))
radius=2*np.sin(np.deg2rad(1/3600)/2)
# Synthetic software checks: RA wraps continuously, close doubles stay ambiguous.
assert np.linalg.norm(xyz(np.array([359.99999]),np.array([0]))-
                      xyz(np.array([.00001]),np.array([0])))<radius
double=cKDTree(xyz(np.array([0,.0001]),np.array([0,0])))
assert double.query(xyz(np.array([.00005]),np.array([0])),k=2)[0][0,1]<radius
dist,index=tree.query(xyz(b0[:,0],b0[:,1]),k=2)
within=dist[:,0]<=radius
unique=within&(dist[:,1]>radius)
reverse=cKDTree(xyz(b0[:,0],b0[:,1])).query(xyz(nyu[:,0],nyu[:,1]),k=1)[1]
reciprocal=unique&(reverse[index[:,0]]==np.arange(len(b0)))
null_dist=tree.query(xyz((b0[:,0]+1)%360,b0[:,1]),k=1)[0]
shells={}
master=np.loadtxt(a.stage/'id.dat',usecols=[0],dtype=int)
with fits.open(a.stage/'collisions.nearest.fits',memmap=True) as hdus:
    fixed=np.asarray(hdus[1].data['FIXED'][master])
    got=np.asarray(hdus[1].data['GOT'][master])
    ztype=np.asarray(hdus[1].data['ZTYPE'][master])
    collision_ra=np.asarray(hdus[1].data['RA'][master])
    collision_dec=np.asarray(hdus[1].data['DEC'][master])
for shell in range(1,5):
    take=b0[:,3]==shell
    shells[str(shell)]={'b0_rows':int(take.sum()),'within_one_arcsec':int((take&within).sum()),
        'single_candidate':int((take&unique).sum()),'reciprocal_single_candidate':int((take&reciprocal).sum()),
        'shifted_RA_one_degree_null_within_one_arcsec':int((take&(null_dist<=radius)).sum()),
        'reciprocal_candidate_FIXED_nonzero':int(((take&reciprocal)&(fixed[index[:,0]]!=0)).sum())}
print(json.dumps({'kind':'exploratory position candidate audit','radius_arcsec':1,
    'radius_basis':'documented SDSS DR7/DR8 crossmatch radius; no outcome tuning',
    'shells':shells,'candidate_identity_is_not_validated':True,
    'reciprocal_candidate_abs_z_difference_quantiles':np.quantile(
        np.abs(b0[reciprocal,2]-nyu[index[reciprocal,0],2]/299792.458),[0,.5,.95,1]).tolist(),
    'nyu_cz_conversion_assumption_km_s':299792.458,
    'nyu_FIXED_counts':dict(Counter(map(int,fixed))),
    'nyu_GOT_counts':dict(Counter(map(int,got))),
    'nyu_ZTYPE_counts':dict(Counter(map(int,ztype))),
    'collision_to_lss_max_coordinate_component_difference_deg':float(max(
        np.max(np.abs(collision_ra-nyu[:,0])),np.max(np.abs(collision_dec-nyu[:,1])))),
    'collision_flag_semantics_require_primary_documentation':True,
    'local_ids_uploaded':False,'isolation_labels_created':False},indent=2))
