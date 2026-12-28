"""Independent P-0128 verifier. Metadata only; no outcome reader is implemented yet."""
import argparse,contextlib,io,json,runpy,sys,time
from pathlib import Path
from zipfile import ZipFile
import numpy as np,pandas as pd
from scipy.stats import t

def estimate(frame,weights,omit=None):
    f=frame if omit is None else frame[frame.block!=omit]
    means=f.groupby(['stratum','label']).value.mean().unstack()
    if not set(weights.index).issubset(means.index) or means.reindex(weights.index).isna().any().any():
        raise ValueError('Deletion empties frozen stratum/label; undefined estimator')
    return float((weights*(means[1]-means[0])).sum()/weights.sum())
def verify_synthetic():
    f=pd.DataFrame([{'stratum':s,'label':l,'block':b,'value':float(2*l+s)} for s in range(2) for l in range(2) for b in range(4)])
    w=pd.Series({0:1.,1:3.})
    assert estimate(f,w)==2
    for b in range(4):assert estimate(f,w,b)==2
    f.value=1.;assert estimate(f,w)==0
    try:estimate(f[f.block==0],w,0)
    except ValueError:pass
    else:raise AssertionError('unsupported deletion not rejected')
    return 7
p=argparse.ArgumentParser();p.add_argument('stage',type=Path);p.add_argument('--score',action='store_true');args=p.parse_args();start=time.perf_counter()
checks=verify_synthetic();old=sys.argv;sys.argv=['eligibility-ledger.py',str(args.stage)]
with contextlib.redirect_stdout(io.StringIO()):v=runpy.run_path(str(Path(__file__).parents[1]/'03/eligibility-ledger.py'),run_name='__main__')
sys.argv=old;d=v['data'];indices=v['indices'];groups=v['group'];rich=v['rich'];support=v['support']
# Preserve original B0 order through key lookup, rejecting duplicates explicitly.
with ZipFile(Path(__file__).resolve().parents[3]/'results/sdss-sky/sdss-replay.zip') as z:
    f=pd.read_csv(z.open('galaktyki.csv.gz'),compression='gzip',usecols=['plate','mjd','fiberid','shell','z','lgm_tot_p50','d4000','petror50_r','cell'])
assert not f.duplicated(['plate','mjd','fiberid']).any()
lookup={tuple(map(int,k)):i for i,k in enumerate(f[['plate','mjd','fiberid']].to_numpy())}
sel=d['selected'];selected=[]
for j in np.flatnonzero(v['keep']):
    row=int(indices[j]);g=int(groups[row]);q=support[g]
    if q['corrected'] or q['missing_key']:continue
    key=tuple(int(sel[k][row]) for k in ['PLATE','MJD','FIBERID'])
    selected.append((lookup[key],g,int(rich[g]>1)))
rows=np.array(selected);clean=f.iloc[rows[:,0]].copy();clean['group']=rows[:,1];clean['label']=rows[:,2]
counts=clean.groupby(['shell','label']).size().unstack().to_numpy()
assert np.array_equal(counts,np.array([[34628,6231],[32570,5566],[13084,1866],[4156,416]]))
valid=np.isfinite(clean[['z','lgm_tot_p50','d4000','petror50_r']]).all(axis=1)&(clean.petror50_r>0)
clean=clean[valid].copy();clean['log2radius']=np.log2(clean.petror50_r)
clean['block']=clean.groupby('group').cell.transform('min')
keys=np.column_stack([clean.shell,np.floor(clean.z/.02),np.floor(4*clean.lgm_tot_p50),np.floor(10*clean.d4000),np.floor(2*clean.log2radius)])
clean['stratum']=pd.factorize(pd.MultiIndex.from_arrays(keys.T))[0]
c=clean.groupby(['stratum','label']).size().unstack(fill_value=0);b=clean.groupby(['stratum','label']).block.nunique().unstack(fill_value=0)
keep=c.index[(c.min(axis=1)>=10)&(b.min(axis=1)>=3)]
r=clean[clean.stratum.isin(keep)];weights=(c.loc[keep,0]*c.loc[keep,1]/c.loc[keep].sum(axis=1))
print(json.dumps({'scope':'P-0128 independent metadata-only verifier','outcome_access':False,'synthetic_checks':checks,'pre_covariate_counts':counts.tolist(),'finite_rows':len(clean),'retained_counts_by_shell_label':r.groupby(['shell','label']).size().unstack(fill_value=0).to_dict(),'strata':len(keep),'blocks':int(r.block.nunique()),'weight_sum':float(weights.sum()),'runtime_seconds':time.perf_counter()-start},indent=2))


metadata_supported=((r.label==0).sum()>=1000 and (r.label==1).sum()>=1000 and r.block.nunique()>=20 and sum((r[r.shell==s].groupby('label').size().reindex([0,1],fill_value=0)>=100).all() for s in range(1,5))>=3)
if args.score and not metadata_supported:
    raise SystemExit('Unsupported metadata: counts only; no outcomes opened')
if args.score:
    # Explicit release required before invoking this branch. Align by original
    # row index; mask and frozen weights were constructed without this column.
    with ZipFile(Path(__file__).resolve().parents[3]/'results/sdss-sky/sdss-replay.zip') as archive:
        outcome=pd.read_csv(archive.open('galaktyki.csv.gz'),compression='gzip',usecols=['oxygen']).oxygen
    clean['value']=outcome.loc[clean.index].to_numpy()
    r=clean[clean.stratum.isin(keep)].copy()
    assert np.isfinite(r.value).all()
    # Alternative sum/count route rather than the helper's groupby mean route.
    def alternate(frame):
        sums=frame.groupby(['stratum','label']).value.sum().unstack()
        counts=frame.groupby(['stratum','label']).value.count().unstack()
        differences=sums[1]/counts[1]-sums[0]/counts[0]
        if differences.reindex(weights.index).isna().any():raise ValueError('empty frozen stratum')
        return float(np.dot(weights.to_numpy(),differences.reindex(weights.index).to_numpy())/weights.sum())
    point=alternate(r);assert abs(point-estimate(r,weights))<1e-12
    blocks=sorted(r.block.unique());rep=[]
    for block in blocks:
        reduced=r[r.block!=block]
        value=alternate(reduced)
        assert abs(value-estimate(r,weights,block))<1e-12
        rep.append(value)
    rep=np.asarray(rep);B=len(rep)
    variance=(B-1)/B*float(np.sum((rep-rep.mean())**2))
    half=float(t.ppf(.975,B-1)*np.sqrt(variance))
    shell_estimates={}
    for shell in range(1,5):
        take=r[r.shell==shell];ww=weights.loc[take.stratum.unique()]
        shell_estimates[str(shell)]=estimate(take,ww)
    def raw(frame):return float(frame.loc[frame.label==1,'value'].mean()-frame.loc[frame.label==0,'value'].mean())
    balance={}
    for column in ['z','lgm_tot_p50','d4000','petror50_r','log2radius']:
        tmp=r.copy();tmp['value']=tmp[column]
        balance[column]=estimate(tmp,weights)
    supported=(int((r.label==0).sum())>=1000 and int((r.label==1).sum())>=1000 and B>=20 and sum((r[r.shell==s].groupby('label').size().reindex([0,1],fill_value=0)>=100).all() for s in range(1,5))>=3)
    print(json.dumps({'scope':'released independent P-0128 outcome verification','supported':bool(supported),'standardized_difference_dex':point,'raw_clean_difference_dex':raw(clean),'common_support_unweighted_difference_dex':raw(r),'shell_estimates_dex':shell_estimates,'within_class_balance':balance,'jackknife_variance':variance,'jackknife_interval95_dex':[point-half,point+half],'jackknife_replicate_range_dex':[float(rep.min()),float(rep.max())],'jackknife_blocks':B,'outcome_rows_retained':len(r),'gate_pass':bool(supported and point>=.005 and point-half>0 and sum(v>0 for v in shell_estimates.values())>=3)},indent=2))
