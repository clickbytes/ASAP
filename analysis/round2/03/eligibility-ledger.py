"""Prospective metadata eligibility ledger; no isolation claim or outcome score."""
import argparse,contextlib,hashlib,io,json,runpy,sys
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from astropy.io import fits

p=argparse.ArgumentParser();p.add_argument('stage',type=Path);args=p.parse_args()
sys.argv=['spectrum-link.py',str(args.stage)]
capture=io.StringIO()
with contextlib.redirect_stdout(capture):
    data=runpy.run_path(str(Path(__file__).with_name('spectrum-link.py')),run_name='__main__')
assert json.loads(capture.getvalue())==json.loads(Path(__file__).with_name('spectrum-coverage.json').read_text())
registry=json.loads(Path(__file__).with_name('metadata-audit.json').read_text())['external']['files']
for name in ('id.dat','lss.dat','group.dat'):
    assert hashlib.sha256((args.stage/name).read_bytes()).hexdigest()==registry[name]['sha256']
assert hashlib.sha256((args.stage/'collisions.nearest.fits').read_bytes()).hexdigest()== '84d65d671f5776830c5367f50e83ec09186d317c18b5a68d4bce4e59d5d67ab7'
indices=data['indices']; shell=data['m'][:,3].astype(int)
keep=data['position_single']&data['same']&(data['fixed']==0)&~data['nonself_mask']
assert int(keep.sum())==107243
g=data['groups']; n=len(g)
group=np.array([int(r[10]) for r in g]); psat=np.array([float(r[6]) for r in g])
rich=Counter(map(int,group))
positive=np.ones(n,dtype=bool)
for k in ('PLATE','MJD','FIBERID'):positive &= data['selected'][k]>0
with fits.open(args.stage/'collisions.nearest.fits',memmap=True) as hdus:
    fixed=np.asarray(hdus[1].data['FIXED'][data['master']])!=0
lss=np.loadtxt(args.stage/'lss.dat',usecols=[6])
support={}
for row,root in enumerate(group):
    d=support.setdefault(int(root),{'corrected':0,'missing_key':0,'min_fgot':1.,'nonself_member':0})
    d['corrected']+=bool(fixed[row]);d['missing_key']+=not positive[row]
    d['min_fgot']=min(d['min_fgot'],float(lss[row]))
    d['nonself_member']+=int(group[root])!=int(root)
out={}
for s in range(1,5):
    rows=indices[keep&(shell==s)];c=Counter();seen=set()
    for row in rows:
        root=int(group[row]);d=support[root];r=rich[root];seen.add(root)
        c['consistent_rows']+=1
        c['singleton_label_rows' if r==1 else 'multirow_label_rows']+=1
        c['Psat_gt_0p5_rows']+=psat[row]>.5
        c['group_has_FIXED_member_rows']+=d['corrected']>0
        c['group_has_missing_positive_spectrum_key_rows']+=d['missing_key']>0
        c['group_min_fgot_below_one_rows']+=d['min_fgot']<1
        c['group_min_fgot_below_0p9_rows']+=d['min_fgot']<.9
        clean=d['corrected']==0 and d['missing_key']==0
        c['all_group_members_FIXED_zero_and_positive_key_rows']+=clean
        c['clean_singleton_label_rows']+=clean and r==1
        c['clean_multirow_label_rows']+=clean and r>1
        c['clean_group_min_fgot_exactly_one_rows']+=clean and d['min_fgot']==1
        c['clean_group_min_fgot_at_least_0p9_rows']+=clean and d['min_fgot']>=.9
        c['clean_root_Psat_ge_0p5_rows']+=clean and psat[root]>=.5
        c['clean_target_intermediate_Psat_0p1_to_0p9_rows']+=clean and .1<=psat[row]<=.9
        c['clean_target_central_Psat_lt_0p1_rows']+=clean and psat[row]<.1
        c['clean_target_satellite_Psat_gt_0p9_rows']+=clean and psat[row]>.9
    c['distinct_provisional_group_labels']=len(seen)
    c['distinct_singleton_labels']=sum(rich[x]==1 for x in seen)
    c['distinct_multirow_labels']=sum(rich[x]>1 for x in seen)
    out[str(s)]={k:int(v) for k,v in c.items()}
assert all(v['singleton_label_rows']+v['multirow_label_rows']==v['consistent_rows'] for v in out.values())
print(json.dumps({'kind':'exploratory prospective eligibility metadata ledger',
    'richness_definition':'number of rows carrying exact original igrp label in full catalogue',
    'clean_definition':'all full-catalogue members have FIXED=0 and positive plate/MJD/fibre',
    'shells':out,'counts_across_shells_are_not_independent_groups':True,
    'threshold_0p9_is_descriptive_not_frozen_selection':True,
    'singleton_is_not_isolation':True,'outcome_fields_used':[],
    'next_gate':'resolve group schema; masks and neighbour-depth support; freeze prospective common-support protocol'},indent=2))
