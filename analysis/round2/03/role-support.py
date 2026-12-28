"""Outcome-blind retained-role overlap; no P-0131 outcome reader is invoked."""
import argparse,contextlib,hashlib,io,json,runpy,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args()
registry=json.loads((HERE/'metadata-audit.json').read_text())
assert hashlib.sha256((ROOT/'results/sdss-sky/sdss-replay.zip').read_bytes()).hexdigest()==registry['b0']['archive_sha256']
sys.argv=['verify-multiplicity.py',str(a.stage)]
with contextlib.redirect_stdout(io.StringIO()):
    m=runpy.run_path(str(HERE.parent/'02/verify-multiplicity.py'),run_name='__main__')
r=m['r'].copy();clean_nyu=[]
for j in np.flatnonzero(m['v']['keep']):
    row=int(m['indices'][j]);g=int(m['groups'][row]);q=m['support'][g]
    if not(q['corrected'] or q['missing_key']):clean_nyu.append(row)
assert len(clean_nyu)==len(m['rows'])
index_to_nyu=dict(zip(map(int,m['rows'][:,0]),clean_nyu))
r['nyu']=np.array([index_to_nyu[int(i)] for i in r.index])
r['role']=np.where(r.label==0,'singleton',np.where(r.nyu==r.group,'reference','other'))
multi=r[r.role!='singleton'].copy()
group_roles=multi.groupby('group').role.agg(set)
both=set(group_roles.index[group_roles.map(lambda x:x=={'reference','other'})])
cov=['z','lgm_tot_p50','d4000','log2radius']
deltas=[];same_mass=set();same_profile=set();pair_counts=[]
for group in sorted(both):
    members=multi[multi.group==group];ref=members[members.role=='reference'];other=members[members.role=='other']
    assert len(ref)==1
    mbin=int(np.floor(4*ref.lgm_tot_p50.iloc[0]));matching=other[np.floor(4*other.lgm_tot_p50)==mbin]
    if len(matching):same_mass.add(group)
    comparable=other[other.stratum==ref.stratum.iloc[0]]
    if len(comparable):same_profile.add(group)
    deltas.append((other[cov].mean()-ref[cov].iloc[0]).to_numpy())
    pair_counts.append((len(other),len(matching),len(comparable)))
shells={}
for shell in range(1,5):
    frame=multi[multi.shell==shell];groups=set(frame.group)
    local_roles=frame.groupby('group').role.agg(set)
    local_both=set(local_roles.index[local_roles.map(lambda x:x=={'reference','other'})])
    local_mass=0;local_profile=0
    for group in local_both:
        members=frame[frame.group==group];ref=members[members.role=='reference'];other=members[members.role=='other']
        local_mass+=bool(np.any(np.floor(4*other.lgm_tot_p50)==np.floor(4*ref.lgm_tot_p50.iloc[0])))
        local_profile+=bool(np.any(other.stratum==ref.stratum.iloc[0]))
    shells[str(shell)]={'reference_rows':int((frame.role=='reference').sum()),'other_rows':int((frame.role=='other').sum()),
        'groups_both_retained_roles_in_shell':len(local_both),'groups_with_same_massbin_other_in_shell':local_mass,
        'groups_with_same_original_stratum_other_in_shell':local_profile}
delta=np.array(deltas)
out={'kind':'exploratory outcome-blind within-group role support','outcomes_accessed':False,
    'roster_rows':len(r),'retained_multirow_groups':len(group_roles),'groups_both_retained_roles':len(both),
    'groups_reference_only':sum(v=={'reference'} for v in group_roles),
    'groups_other_only':sum(v=={'other'} for v in group_roles),
    'groups_both_and_same_original_quarter_dex_massbin':len(same_mass),
    'groups_both_and_same_original_stratum':len(same_profile),
    'other_rows_in_both_role_groups':sum(x[0] for x in pair_counts),
    'other_rows_same_reference_massbin':sum(x[1] for x in pair_counts),
    'other_rows_same_reference_stratum':sum(x[2] for x in pair_counts),
    'shells':shells,'covariate_order':cov,
    'equal_group_mean_other_minus_reference':delta.mean(axis=0).tolist() if len(delta) else None,
    'group_other_minus_reference_quantiles_0p05_0p5_0p95':np.quantile(delta,[.05,.5,.95],axis=0).tolist() if len(delta) else None,
    'profile_definition':'identical original shell/z/mass/D4000/angular-radius stratum',
    'no_new_scientific_inclusion_rule':True,'catalogue_reference_not_physical_central':True}
print(json.dumps(out,indent=2))
