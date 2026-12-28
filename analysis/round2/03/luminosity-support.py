"""Frozen-metadata role/luminosity overlap; no chemical outcome arrays."""
import argparse,contextlib,hashlib,io,json,runpy,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args()
sys.argv=['role-support.py',str(a.stage)]
with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(HERE/'role-support.py'),run_name='__main__')
r=m['r'].copy();path=a.stage/'group.dat'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='97e61f3efa73eca4a0c9872529f6aba69e05e007aaf8d84628547f9607ce8df7'
lum=np.loadtxt(path,usecols=[4]);assert np.isfinite(lum).all() and (lum>0).all()
r['logL']=np.log10(lum[r.nyu.to_numpy()]);reference=r.role.to_numpy()=='reference';other=r.role.to_numpy()=='other';multi=reference|other
maximum={}
for j,label in enumerate(m['m']['groups']):maximum[int(label)]=max(maximum.get(int(label),-np.inf),float(lum[j]))
bright=np.array([lum[int(j)]==maximum[int(g)] for j,g in zip(r.nyu,r.group)])
assert np.array_equal(bright[multi],reference[multi])
X=np.column_stack((reference,other)).astype(float);C=r[['z','lgm_tot_p50','d4000','log2radius']].to_numpy();L=r.logL.to_numpy()[:,None]
A=np.column_stack((X,C,L))
for _,ix in r.groupby('stratum').indices.items():A[ix]-=A[ix].mean(axis=0)
def residual(target,nuisance):return target-nuisance@np.linalg.lstsq(nuisance,target,rcond=None)[0]
before=residual(A[:,:2],A[:,2:6]);after=residual(A[:,:2],A[:,2:])
g0=before.T@before;g1=after.T@after
from scipy.linalg import eigvalsh
bins=np.floor(4*r.logL).astype(int);r['lum_bin']=bins
support=[]
for (stratum,lb),frame in r.groupby(['stratum','lum_bin']):
    counts=frame.role.value_counts();support.append((int(counts.get('singleton',0)),int(counts.get('reference',0)),int(counts.get('other',0))))
both=[v for v in support if v[1]>0 and v[2]>0]
three=[v for v in support if min(v)>=10]
profiles={role:{'rows':int((r.role==role).sum()),'logL_quantiles_0p05_0p5_0p95':np.quantile(r.loc[r.role==role,'logL'],[.05,.5,.95]).tolist()} for role in r.role.unique()}
# Synthetic deterministic role/rank alias and unrelated luminosity controls.
z=np.tile([0.,1.],10)[:,None];assert np.linalg.norm(residual(z,z))<1e-12
assert np.linalg.matrix_rank(np.column_stack((z,z)))==1
out={'kind':'outcome-blind luminosity role support','rows':len(r),'outcomes_accessed':False,
    'multirow_rows':int(multi.sum()),'reference_equals_full_group_unique_brightest_in_multirow_roster':True,
    'role_profiles':profiles,'residual_indicator_order':['reference','other'],
    'residual_norm2_before_logL':np.diag(g0).tolist(),'residual_norm2_after_logL':np.diag(g1).tolist(),
    'residual_information_fraction_after_logL':(np.diag(g1)/np.diag(g0)).tolist(),
    'joint_information_retention_eigenvalues':eigvalsh(g1,g0).tolist(),
    'retained_stratum_by_quarter_dex_luminosity_cells':len(support),
    'cells_with_reference_and_other':len(both),'rows_by_single_reference_other_in_both_role_cells':np.sum(both,axis=0).tolist(),
    'cells_at_least10_each_three_roles':len(three),'rows_by_single_reference_other_in_ten_per_role_cells':np.sum(three,axis=0).tolist() if three else [0,0,0],
    'luminosity_binning_is_descriptive_not_new_inclusion_rule':True,
    'synthetic_exact_rank_alias_rejected':True,'brightest_indicator_control_within_multirow_roster_aliases_role':True,
    'luminosity_units':'log10 r-band Lgal in solar luminosity/h^2 as documented by vendor'}
print(json.dumps(out,indent=2))
