"""Historical NYU spectrum-key join; no line/abundance arrays accessed."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

parser=argparse.ArgumentParser()
parser.add_argument('stage',type=Path)
args=parser.parse_args()
stage=args.stage
paths=[stage/name for name in ('object_sdss_spectro.fits','object_sdss_spectro.resume.fits')]
path=next((p for p in paths if p.exists() and p.stat().st_size==2597016960),None)
if path is None:
    raise ValueError('Historical spectrum table is incomplete; wait for its full byte count')
master=np.loadtxt(stage/'id.dat',usecols=[0],dtype=int)
lookup=defaultdict(list)
with fits.open(path,memmap=True) as hdus:
    table=hdus[1].data
    assert len(table)>int(master.max())
    selected={k:np.asarray(table[k][master]) for k in
              ('PLATE','MJD','FIBERID','SPECPRIMARY','PLUG_RA','PLUG_DEC','Z')}
    for row,key in enumerate(zip(selected['PLATE'],selected['MJD'],selected['FIBERID'])):
        if all(int(v)>0 for v in key):
            lookup[tuple(map(int,key))].append(row)
root=Path(__file__).resolve().parents[3]
shells=defaultdict(Counter)
separations=[]
matched=[]
null_hits=0
with ZipFile(root/'results/sdss-sky/sdss-replay.zip') as archive:
    with gzip.GzipFile(fileobj=archive.open('galaktyki.csv.gz')) as f:
        reader=csv.reader(io.TextIOWrapper(f)); header=next(reader)
        idx={k:header.index(k) for k in ('plate','mjd','fiberid','shell','ra','dec')}
        for r in reader:
            c=shells[r[idx['shell']]];c['b0_rows']+=1
            key=tuple(int(r[idx[k]]) for k in ('plate','mjd','fiberid'))
            found=lookup.get(key,[])
            null_hits+=bool(lookup.get((key[0]+100000,key[1],key[2])))
            c['no_key_match']+=not found
            c['ambiguous_master_rows']+=len(found)>1
            if len(found)==1:
                c['unique_key_match']+=1
                j=found[0]
                c['spectro_primary_nonzero']+=int(selected['SPECPRIMARY'][j])!=0
                ra,dec=float(r[idx['ra']]),float(r[idx['dec']])
                matched.append((j,ra,dec,int(r[idx['shell']])))
                dra=(float(selected['PLUG_RA'][j])-ra+180)%360-180
                ddec=float(selected['PLUG_DEC'][j])-dec
                separations.append(3600*np.hypot(dra*np.cos(np.deg2rad(dec)),ddec))
assert null_hits==0
nyu=np.loadtxt(stage/'lss.dat',usecols=[3,4])
def xyz(ra,dec):
    ra,dec=np.deg2rad(ra),np.deg2rad(dec)
    return np.column_stack((np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)))
m=np.asarray(matched); indices=m[:,0].astype(int)
nearest=cKDTree(xyz(nyu[:,0],nyu[:,1])).query(xyz(m[:,1],m[:,2]),k=2)
radius=2*np.sin(np.deg2rad(1/3600)/2)
position_single=(nearest[0][:,0]<=radius)&(nearest[0][:,1]>radius)
same=nearest[1][:,0]==indices
with fits.open(stage/'collisions.nearest.fits',memmap=True) as hdus:
    fixed=np.asarray(hdus[1].data['FIXED'][master[indices]])
groups=[r.split() for r in (stage/'group.dat').read_text().splitlines()]
nonself_mask=np.array([int(groups[int(groups[j][10])][10])!=int(groups[j][10]) for j in indices])
nonself=int(nonself_mask.sum())
digest=hashlib.sha256()
with path.open('rb') as f:
    while chunk:=f.read(8*1024*1024):digest.update(chunk)
print(json.dumps({'kind':'exploratory exact historical spectrum linkage',
    'file_bytes':path.stat().st_size,'file_sha256':digest.hexdigest(),
    'selected_fields':list(selected),'nyu_rows':len(master),
    'distinct_positive_spectrum_keys':len(lookup),
    'duplicate_spectrum_keys':sum(len(v)>1 for v in lookup.values()),
    'key_matched_with_single_one_arcsec_position_candidate':int(position_single.sum()),
    'key_and_single_position_candidate_agree':int((position_single&same).sum()),
    'key_and_single_position_candidate_disagree':int((position_single&~same).sum()),
    'key_matched_FIXED_nonzero':int((fixed!=0).sum()),
    'key_matched_nonself_group_root_reference':nonself,
    'key_position_agreement_with_FIXED_zero_and_self_group_root':int(
        (position_single&same&(fixed==0)&~nonself_mask).sum()),
    'shells':dict(sorted(shells.items())),
    'unique_key_plug_position_residual_arcsec_max':float(max(separations)) if separations else None,
    'synthetic_impossible_plate_null_matches':null_hits,
    'local_ids_uploaded':False,'isolation_labels_created':False},indent=2))
