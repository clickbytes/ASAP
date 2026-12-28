"""Support-only native membership audit. No merger-tree or abundance fields."""
import argparse,hashlib,json
from pathlib import Path
import h5py
import numpy as np
from scipy.stats import hypergeom
ROOT=Path(__file__).resolve().parents[3]

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        while chunk:=f.read(8*1024*1024):h.update(chunk)
    return h.hexdigest()

def offsets(group_len,sub_len,parent,first,nsubs):
    prefix=np.r_[0,np.cumsum(group_len,dtype=np.int64)]
    result=np.full(len(sub_len),-1,dtype=np.int64)
    for group in range(len(group_len)):
        start=int(first[group]);count=int(nsubs[group])
        if not count:continue
        rows=np.arange(start,start+count)
        assert np.all(parent[rows]==group)
        lengths=sub_len[rows]
        assert lengths.sum()<=group_len[group]
        result[rows]=prefix[group]+np.r_[0,np.cumsum(lengths[:-1],dtype=np.int64)]
    assert np.all(result>=0)
    return result

def synthetic():
    o=offsets(np.array([100,50]),np.array([60,20,30]),np.array([0,0,1]),np.array([0,2]),np.array([2,1]))
    assert o.tolist()==[0,60,100] # unbound group tail must not shift later groups
    assert hypergeom.sf(31,64,64,64)==1
    return {'unbound_tail_offset':True,'identical_64_population':True}

def run(stage):
    manifest=json.loads((ROOT/'research/camels-butterfly-particle-input-hashes.json').read_text())
    reports=[]
    for realization in range(6):
        gn=f'camels-tng-be{realization}-groups-072.hdf5';pn=f'camels-tng-be{realization}-dm-072.npy'
        assert sha(stage/gn)==manifest['files'][gn] and sha(stage/pn)==manifest['files'][pn]
        with h5py.File(stage/gn,'r') as f:
            gl=f['Group/GroupLenType'][:,1].astype(np.int64)
            sl=f['Subhalo/SubhaloLenType'][:,1].astype(np.int64)
            parent=f['Subhalo/SubhaloGrNr'][:];first=f['Group/GroupFirstSub'][:];ns=f['Group/GroupNsubs'][:]
            mb=f['Subhalo/SubhaloIDMostbound'][:]
            mass=f['Subhalo/SubhaloMassType'][:,1]
            offset_names=[]
            f.visit(lambda name:offset_names.append(name) if 'offset' in name.lower() else None)
            ids_group_fields=list(f['IDs'].keys())
        off=offsets(gl,sl,parent,first,ns)
        prior_sub=np.r_[0,np.cumsum(ns,dtype=np.int64)]
        assert np.all(first[ns>0]==prior_sub[:-1][ns>0])
        ids=np.load(stage/pn,mmap_mode='r',allow_pickle=False)
        assert np.unique(ids).size==len(ids)
        assert np.all(off+sl<=len(ids))
        isdm=np.isin(mb,ids,kind='table')
        first_member=isdm&(sl>0)&(ids[off]==mb)
        inside=np.zeros(len(sl),dtype=bool);early=inside.copy()
        for row in np.flatnonzero(isdm):
            segment=ids[off[row]:off[row]+sl[row]]
            inside[row]=np.any(segment==mb[row]);early[row]=np.any(segment[:64]==mb[row])
        bins=[]
        for lo,hi in ((64,128),(128,512),(512,2048),(2048,8192),(8192,2**63-1)):
            take=(sl>=lo)&(sl<hi);dm=take&isdm
            bins.append({'DM_particle_count_lower':lo,'upper_exclusive':hi,'subhalos':int(take.sum()),
                'median_DM_mass_1e10_Msun_per_h':float(np.median(mass[take])) if np.any(take) else None,
                'median_selected_fraction_64_over_N':float(np.median(64/sl[take])) if np.any(take) else None,
                'mostbound_is_DM':int(dm.sum()),'mostbound_DM_in_full_slice':int((dm&inside).sum()),
                'mostbound_DM_in_first64':int((dm&early).sum())})
        reports.append({'realization':realization,'native_group_sha256':manifest['files'][gn],
            'native_DM_ids_sha256':manifest['files'][pn],'subhalos':len(sl),'group_DM_particles':int(gl.sum()),
            'subhalo_DM_particles':int(sl.sum()),'DM_mostbound_ids':int(isdm.sum()),
            'DM_mostbound_outside_derived_slice':int((isdm&~inside).sum()),
            'DM_mostbound_at_first_member':int(first_member.sum()),
            'GroupFirstSub_matches_cumulative_GroupNsubs':True,
            'native_DM_ids_unique':True,
            'DM_mass_per_particle_1e10_Msun_per_h_quantiles':np.quantile(mass[sl>0]/sl[sl>0],[0,.5,1]).tolist(),
            'named_offset_datasets':offset_names,'IDs_group_datasets':ids_group_fields,'mass_support_bins':bins})
    toy=[{'same_full_membership_N':n,'expected_shared_64':4096/n,
          'probability_intersection_at_least32':float(hypergeom.sf(31,n,64,64))}
         for n in (64,128,256,512,1024,4096,16384)]
    return {'kind':'exploratory native metadata and particle-identity support audit',
        'synthetic_controls':synthetic(),'realizations':reports,
        'independent_offset_product_verified':False,
        'uniform_independent_order_toy':toy,'toy_is_not_native_particle_order_model':True,
        'tree_or_oxygen_fields_accessed':False,'original_Jaccard_cutoff_changed':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args()
    print(json.dumps(run(a.stage),indent=2))
